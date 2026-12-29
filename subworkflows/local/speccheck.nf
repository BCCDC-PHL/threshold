//
// Species-specific QC thresholds with speccheck
// (https://github.com/happykhan/speccheck), including the QualiBact
// thresholds (https://qualibact.org) bundled with it.
//
// speccheck doesn't run any tools: it reads QC outputs this pipeline already
// produces - QUAST report.tsv, the sylph profile, fastp JSON (Illumina) and,
// when --checkm2_db / --busco_db are set, the CheckM2 quality report and the
// BUSCO short summary - and checks them
// against criteria for the sample's species and assembly type (`short` for
// Illumina, `long` for Nanopore). Metrics from a tool that didn't run are
// simply not checked (e.g. CheckM2 completeness/contamination without
// --checkm2_db). The mean depth from the alignment QC goes in as a GHRU-style
// depth table; the default criteria have no depth rows, so it is only reported
// until the overrides file (or a --speccheck_criteria file) adds
// `DepthParser.short` / `DepthParser.long` rows. The criteria include BUSCO
// thresholds for every species (Complete and Missing), so with --busco_db they
// count towards the verdict.
//
// Which samples: those with a QUAST report, i.e. isolates with an assembly -
// the thresholds are assembly thresholds, and an isolate whose assembly
// failed shouldn't get a speccheck PASS from read-level checks alone.
//
// Species: the NCBI species name from SPECIES_CHECK (by the tool that decides
// for the sample, see species_id_method.nf), only when it agrees with
// the samplesheet (`match`) or there was nothing to check against
// (`not_checked`). For `mismatch` / `unresolved` / `no_hit` the species is in
// doubt, so the sample is skipped with a warning rather than checked against
// possibly the wrong species' thresholds.
//
// Thresholds: the default criteria, with a project's own rows layered over them
// for that project's samples (--project_speccheck_overrides). The all-samples
// summary therefore mixes samples judged by different criteria; each project's
// merged criteria are published to by_project/<project>/speccheck/.
//
// SPECCHECK_COLLECT runs per sample; SPECCHECK_SUMMARY merges them into
// speccheck's report (report.csv / report.full.csv / report.html), adding a
// QualiBact-compatibility verdict (qualibact_qc).
//

include { SPECCHECK_CRITERIA } from '../../modules/local/speccheck_criteria/main'
include { SPECCHECK_COLLECT } from '../../modules/local/speccheck_collect/main'
include { SPECCHECK_SUMMARY } from '../../modules/local/speccheck_summary/main'
include { samplesheetToList } from 'plugin/nf-schema'
include { checkedOrganism ; parseSpeciesCheck ; speciesCheckConsistent } from './species_check_table'
include { parseProjectCriteria } from './project_criteria'
include { hasProjectCriteria } from './project_criteria'

workflow SPECCHECK {

    take:
    ch_species_check    // tuple(meta, species_check.tsv) - from SPECIES_ID
    ch_quast_report     // tuple(meta, report.tsv) - from ASSEMBLY_ANALYSIS
    ch_checkm2_report   // tuple(meta, quality_report.tsv) - from ASSEMBLY_ANALYSIS (only with --checkm2_db)
    ch_busco_report     // tuple(meta, short_summary.*.txt) - from ASSEMBLY_ANALYSIS (only with --busco_db)
    ch_sylph_profile    // tuple(meta, profile.tsv) - from SPECIES_ID (SPECIES_ID.sylph_pooled: same-group hits as one row)
    ch_fastp_json       // tuple(meta, json) - from READ_QC_AND_DEHOSTING (Illumina only)
    ch_depth            // tuple(meta, depth.tsv) - GHRU-style depth table from ALIGNMENT_QC (isolates with a reference)
    outdir              // val - base output directory

    main:

    def ch_report  = channel.value([])
    def ch_results = channel.empty()

    if (!params.skip_speccheck) {
        // [id, [name: species name or null, verdict: species-check verdict]] -
        // one value per joined channel, so remainder joins pad predictably.
        def ch_organism = ch_species_check.map { meta, tsv ->
            def row = parseSpeciesCheck(tsv.text)
            def organism = checkedOrganism(row)
            def usable = speciesCheckConsistent(row) && organism
            tuple(meta.id, [name: usable ? organism : null, verdict: row.species_verdict])
        }

        // Anchor on the QUAST report (one per assembled isolate) and join
        // everything else by meta.id; remainder: true because the other
        // inputs are optional (no sylph if species ID was skipped, no fastp
        // JSON for Nanopore, no CheckM2 / BUSCO without their databases).
        def ch_candidates = ch_quast_report
            .map { meta, tsv -> tuple(meta.id, meta, tsv) }
            .join(ch_organism, remainder: true)
            .join(ch_sylph_profile.map { meta, f -> tuple(meta.id, f) }, remainder: true)
            .join(ch_fastp_json.map { meta, f -> tuple(meta.id, f) }, remainder: true)
            .join(ch_checkm2_report.map { meta, f -> tuple(meta.id, f) }, remainder: true)
            .join(ch_busco_report.map { meta, f -> tuple(meta.id, f) }, remainder: true)
            .join(ch_depth.map { meta, f -> tuple(meta.id, f) }, remainder: true)
            .filter { entry -> entry[1] != null }   // assembled samples only
            .branch { _id, _meta, _quast, organism, _sylph, _fastp, _checkm2, _busco, _depth ->
                ready:   organism?.name
                skipped: true
            }

        ch_candidates.skipped.subscribe { id, _meta, _quast, organism, _sylph, _fastp, _checkm2, _busco, _depth ->
            log.warn("speccheck: skipping ${id} - species check verdict '${organism?.verdict ?: 'none'}', so its species isn't settled enough to pick thresholds")
        }

        def ch_collect_in = ch_candidates.ready.map { _id, meta, quast, organism, sylph, fastp, checkm2, busco, depth ->
            tuple(meta, [quast, sylph, fastp, checkm2, busco, depth].findAll { f -> f }, organism.name)
        }

        // Our default criteria (assets/speccheck_criteria.csv: speccheck's bundled
        // criteria with assets/speccheck_criteria_overrides.csv layered over
        // them), or the --speccheck_criteria file in their place.
        def ch_base_criteria = channel.value(file(params.speccheck_criteria ?: "${projectDir}/assets/speccheck_criteria.csv", checkIfExists: true))

        // Projects with their own thresholds (--project_speccheck_overrides):
        // one merged criteria file per project - the base criteria with the
        // project's override rows layered over them (see project_criteria.nf).
        def project_overrides = parseProjectCriteria(params.project_speccheck_overrides ? samplesheetToList(params.project_speccheck_overrides, "${projectDir}/assets/schema_project_speccheck_overrides.json") : [])
        def ch_project_criteria = SPECCHECK_CRITERIA(
            channel.fromList(project_overrides.collect { project, path -> tuple(project, file(path, checkIfExists: true)) }),
            ch_base_criteria
        ).criteria

        // Each sample gets its criteria file: its project's merged one, else the
        // base. The project's file joins on the project id (combine by key: many
        // samples to one file).
        def ch_routed = ch_collect_in.branch { meta, _files, _organism ->
            project: hasProjectCriteria(meta, project_overrides)
            base:    true
        }
        def ch_with_project = ch_routed.project
            .map { meta, files, organism -> tuple(meta.project_id.toString(), meta, files, organism) }
            .combine(ch_project_criteria, by: 0)
            .map { _project, meta, files, organism, criteria -> tuple(meta, files, organism, criteria) }
        def ch_with_base = ch_routed.base.combine(ch_base_criteria)
        def ch_collect_routed = ch_with_project.mix(ch_with_base)

        def speccheck_collect_out = SPECCHECK_COLLECT(ch_collect_routed)
        ch_results = speccheck_collect_out.result

        // Every check of every sample, to explain the results. Nothing else in the
        // pipeline uses it.
        speccheck_collect_out.checks
            .map { _meta, tsv -> tsv }
            .collectFile(
                name: 'speccheck_checks.tsv',
                storeDir: "${outdir}/summary/stage_tables",
                sort: { file -> file.name },   // by file name (= sample), not full work-dir path, so row order is stable across runs
                keepHeader: true,   // each file has the header; keep it once
                skip: 1
            )

        // collect() emits nothing if no sample reached speccheck, so the
        // summary doesn't run; ifEmpty([]) gives SAMPLE_SUMMARY its usual
        // "stage produced nothing" placeholder.
        def speccheck_summary_out = SPECCHECK_SUMMARY(
            speccheck_collect_out.result.map { _meta, csv -> csv }.collect().map { csvs -> tuple([id: 'all'], csvs) }
        )
        ch_report = speccheck_summary_out.report.map { _meta, csv -> csv }.ifEmpty([])
    }

    emit:
    report  = ch_report    // path (or []) - speccheck report.csv, for SAMPLE_SUMMARY
    results = ch_results   // tuple(meta, <id>.speccheck.csv) - per-sample results, for the per-group speccheck reports
}
