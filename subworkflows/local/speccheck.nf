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
// depth table; there is no default cutoff for it, so it is only checked if --qc_rules
// has a rule for `alignment_mean_depth_x`. The default rules include BUSCO
// thresholds for every species (Complete and Missing), so with --busco_db they
// count towards the verdict.
//
// Which samples: those with a QUAST report, i.e. isolates with an assembly -
// the thresholds are assembly thresholds, and an isolate whose assembly
// failed shouldn't get a speccheck PASS from read-level checks alone.
//
// Species: the one from SPECIES_CHECK (by the tool that decides
// for the sample, see species_id_method.nf), only when it agrees with
// the samplesheet (`match`, or `mixed`: the right species, but with others) or
// there was nothing to check against (`not_checked`). For `mismatch` / `unresolved` / `no_hit` the species is in
// doubt, so the sample is skipped with a warning rather than checked against
// possibly the wrong species' thresholds.
//
// Thresholds: the published ones for the species (assets/speccheck_criteria.csv), by its
// NCBI taxid, as species get renamed,
// except for metrics that have a QC rule for the sample (assets/qc_rules.csv, and the
// user's own in --qc_rules). summary/stage_tables/speccheck_checks.tsv has the ones that
// were used for each sample.
//
// SPECCHECK_COLLECT runs per sample; SPECCHECK_SUMMARY merges them into
// speccheck's report (report.csv / report.full.csv / report.html).
//

include { SPECCHECK_COLLECT } from '../../modules/local/speccheck_collect/main'
include { SPECCHECK_SUMMARY } from '../../modules/local/speccheck_summary/main'
include { checkedOrganism ; checkedOrganismTaxid ; parseSpeciesCheck ; speciesCheckConsistent } from './species_check_table'
include { qcRulesFiles } from './qc_rules'

workflow SPECCHECK {

    take:
    ch_species_check    // tuple(meta, species_check.tsv) - from SPECIES_ID
    ch_quast_report     // tuple(meta, report.tsv) - from ASSEMBLY_ANALYSIS
    ch_checkm2_report   // tuple(meta, quality_report.tsv) - from ASSEMBLY_ANALYSIS (only with --checkm2_db)
    ch_busco_report     // tuple(meta, short_summary.*.txt) - from ASSEMBLY_ANALYSIS (only with --busco_db)
    ch_sylph_profile    // tuple(meta, profile.tsv) - from SPECIES_ID (SPECIES_ID.sylph_pooled: same-group hits as one row)
    ch_fastp_json       // tuple(meta, json) - from READ_QC_AND_DEHOSTING (Illumina only)
    ch_depth            // tuple(meta, depth.tsv) - GHRU-style depth table from ALIGNMENT_QC (isolates with a reference)
    ch_taxa             // path (or []) - from SPECIES_ID, for taxids that NCBI merged
    outdir              // val - base output directory

    main:

    def ch_report  = channel.value([])
    def ch_results = channel.empty()

    if (!params.skip_speccheck) {
        // [id, [name: species name or null, taxid: its taxid or null, verdict: species-check verdict]] -
        // one value per joined channel, so remainder joins pad predictably.
        def ch_organism = ch_species_check.map { meta, tsv ->
            def row = parseSpeciesCheck(tsv.text)
            def organism = checkedOrganism(row)
            def usable = speciesCheckConsistent(row) && organism
            tuple(meta.id, [name: usable ? organism : null, taxid: checkedOrganismTaxid(row), verdict: row.species_verdict])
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
            tuple(meta, [quast, sylph, fastp, checkm2, busco, depth].findAll { f -> f }, organism.name, organism.taxid ?: '')
        }

        def speccheck_collect_out = SPECCHECK_COLLECT(
            ch_collect_in,
            channel.value(file("${projectDir}/assets/speccheck_criteria.csv", checkIfExists: true)),
            channel.value(qcRulesFiles("${projectDir}/assets/qc_rules.csv", params.qc_rules)),
            ch_taxa
        )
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
