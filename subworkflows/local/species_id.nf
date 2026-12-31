//
// Species identification + check against the samplesheet: sylph (and,
// optionally, kraken2) classify each sample against reference database(s),
// then SPECIES_CHECK compares the result with the sample's expected taxa (its
// own `expected_taxid`, else its project's). What a sample *is* comes from the
// samplesheet; this stage is there to catch sample swaps, contamination and
// mislabelling.
//
// Databases (see project_dbs.nf): --sylph_db / --kraken2_db are the defaults;
// projects listed in --project_sylph_dbs / --project_kraken2_dbs are screened
// ONLY against their own databases ('default' stands for the default one).
//   Species groups (--species_groups, default assets/species_groups.csv): taxa
//            sylph can't tell apart, such as E. coli and Shigella, are pooled
//            by SPECIES_CHECK into one species (see bin/check_species.py).
//   Taxonomy (--taxdump): LOOKUP_TAXA looks up the run's expected taxa and the
//            groups' members in NCBI's taxonomy, once for the whole run.
//   sylph    always runs (it names the genome, which reference selection uses).
//            All of a sample's databases go to one sylph call, so the profile
//            is a single joint one across databases.
//   kraken2  optional: runs only for samples that have a kraken2 database,
//            once per database (it takes one); SPECIES_CHECK evaluates each
//            report against the expected taxa at any rank.
//   bracken  re-estimates species abundances from each kraken2 report, unless
//            --skip_bracken. Illumina only: its k-mer distributions are for reads
//            of one fixed length. Needs distributions in the kraken2 database; a
//            database without them just gets no Bracken results.
//
// Both tools run, and one of them decides the sample's verdict: by default sylph,
// or kraken2 for targeted amplicons (see species_id_method.nf).
//
// Skipped for `amplicon_16s` samples: a whole-genome database recovers
// almost nothing from ~1.5kb of one gene, so any hit would be noise.
//

include { SYLPH_PROFILE } from '../../modules/nf-core/sylph/profile/main'
include { KRAKEN2_KRAKEN2 } from '../../modules/nf-core/kraken2/kraken2/main'
include { BRACKEN } from '../../modules/local/bracken/main'
include { LOOKUP_TAXA } from '../../modules/local/lookup_taxa/main'
include { SPECIES_CHECK } from '../../modules/local/species_check/main'
include { samplesheetToList } from 'plugin/nf-schema'
include { parseProjectDbs } from './project_dbs'
include { resolveProjectDbs } from './project_dbs'
include { brackenDistributions } from './project_dbs'
include { qcRulesFiles } from './qc_rules'
include { parseSpeciesIdMethods } from './species_id_method'
include { resolveSpeciesIdMethod } from './species_id_method'

workflow SPECIES_ID {

    take:
    ch_samplesheet          // tuple(meta, reads) - every sample in the run, for their expected taxa
    ch_clean_reads          // tuple(meta, reads)
    ch_fastp_json           // tuple(meta, json) - fastp report on the clean Illumina reads, for their length
    ch_species_id_manifest  // path (or []) - accession -> organism/taxonomy CSV
    outdir

    main:

    def ch_multiqc_files = channel.empty()
    def ch_species_check = channel.empty()
    def ch_species_check_summary = channel.value([])
    def ch_sylph_profile = channel.empty()
    def ch_sylph_pooled = channel.empty()
    def ch_taxa = channel.value([])

    if (!params.skip_species_id) {
        // Each sample's databases: its project's or the default, per tool. For
        // sylph the startup checks guarantee at least one; for kraken2 there
        // may be none (the sample is then not classified with kraken2).
        def project_sylph_dbs = parseProjectDbs(params.project_sylph_dbs ? samplesheetToList(params.project_sylph_dbs, "${projectDir}/assets/schema_project_sylph_dbs.json") : [])
        def project_kraken2_dbs = parseProjectDbs(params.project_kraken2_dbs ? samplesheetToList(params.project_kraken2_dbs, "${projectDir}/assets/schema_project_kraken2_dbs.json") : [])

        // Which tool decides each sample's verdict: its project's method, or the
        // default for its sample type.
        def project_methods = parseSpeciesIdMethods(params.project_species_id_methods ? samplesheetToList(params.project_species_id_methods, "${projectDir}/assets/schema_project_species_id_methods.json") : [])

        def ch_to_classify = ch_clean_reads.filter { meta, _reads -> meta.sample_type != 'amplicon_16s' }

        // SYLPH_PROFILE takes the reads and the databases as separate inputs,
        // so split each sample into two channels with multiMap - it emits
        // both in lockstep, keeping a sample's reads paired with its own
        // database list. The database names go in meta (sylph's output
        // doesn't say which databases a hit came from) for the species-check
        // output.
        def ch_sylph_in = ch_to_classify
            .map { meta, reads ->
                def dbs = resolveProjectDbs(meta, project_sylph_dbs, params.sylph_db)
                if (!dbs) {
                    error("No sylph database for sample ${meta.id}: set --sylph_db, or list a database for its project in --project_sylph_dbs")
                }
                tuple(meta + [sylph_dbs: dbs.collect { db -> file(db).name }.join(';')], reads, dbs.collect { db -> file(db, checkIfExists: true) })
            }
            .multiMap { meta, reads, dbs ->
                reads:     tuple(meta, reads)
                databases: dbs
            }

        def sylph_profile_out = SYLPH_PROFILE(ch_sylph_in.reads, ch_sylph_in.databases)
        ch_sylph_profile = sylph_profile_out.profile_out
        ch_multiqc_files = ch_multiqc_files.mix(sylph_profile_out.profile_out)

        // kraken2: one run per (sample, database), same lockstep trick. The
        // database name goes in meta - it names the output files (see
        // conf/modules.config) - along with how many databases the sample has,
        // so its reports can be grouped as soon as they're all in.
        def ch_kraken2_in = ch_to_classify
            .flatMap { meta, reads ->
                def dbs = resolveProjectDbs(meta, project_kraken2_dbs, params.kraken2_db)
                dbs.collect { db -> tuple(meta + [kraken2_db: file(db).name, kraken2_n_dbs: dbs.size()], reads, file(db, checkIfExists: true)) }
            }
            .multiMap { meta, reads, db ->
                reads:    tuple(meta, reads)
                database: db
            }

        def kraken2_out = KRAKEN2_KRAKEN2(ch_kraken2_in.reads, ch_kraken2_in.database, false, false)
        ch_multiqc_files = ch_multiqc_files.mix(kraken2_out.report)

        // Each sample's kraken2 reports, grouped by sample ID (groupKey: emit
        // the group as soon as it has all of the sample's databases), joined to
        // its sylph profile. remainder: true - samples without kraken2 reports
        // still get checked.
        def ch_kraken2_by_id = kraken2_out.report
            .map { meta, report -> tuple(groupKey(meta.id, meta.kraken2_n_dbs), report) }
            .groupTuple()
            // sorted by file name: groupTuple order is arrival order, and the
            // order of the reports decides ties for the best database
            .map { key, reports -> tuple(key.getGroupTarget(), reports.sort { report -> report.name }) }

        // bracken: one run per kraken2 report whose database has distributions.
        // How many of the sample's databases do goes along, for the grouping.
        def ch_bracken_by_id = channel.empty()
        if (!params.skip_bracken) {
            def ch_bracken_in = kraken2_out.report
                .filter { meta, _report -> meta.platform == 'illumina' }
                .map { meta, report ->
                    def distributions = resolveProjectDbs(meta, project_kraken2_dbs, params.kraken2_db)
                        .collectEntries { db -> [(file(db).name): brackenDistributions(db)] }
                        .findAll { _name, files -> files }
                    tuple(meta.id, meta + [bracken_n_dbs: distributions.size()], report, distributions[meta.kraken2_db])
                }
                .filter { _id, _meta, _report, distributions -> distributions }
                .combine(ch_fastp_json.map { meta, json -> tuple(meta.id, json) }, by: 0)
                .map { _id, meta, report, distributions, json -> tuple(meta, report, json, distributions) }

            def bracken_out = BRACKEN(ch_bracken_in)
            ch_multiqc_files = ch_multiqc_files.mix(bracken_out.report)
            ch_bracken_by_id = bracken_out.report
                .map { meta, report -> tuple(groupKey(meta.id, meta.bracken_n_dbs), report) }
                .groupTuple()
                .map { key, reports -> tuple(key.getGroupTarget(), reports.sort { report -> report.name }) }
        }

        def ch_check_in = sylph_profile_out.profile_out
            .map { meta, profile -> tuple(meta.id, meta, profile) }
            .join(ch_kraken2_by_id, remainder: true)
            .filter { entry -> entry[1] != null }
            .map { id, meta, profile, reports -> tuple(id, meta, profile, reports ?: []) }
            .join(ch_bracken_by_id, remainder: true)
            .filter { entry -> entry[1] != null }
            .map { _id, meta, profile, kraken2_reports, bracken_reports -> tuple(meta + [species_id_method: resolveSpeciesIdMethod(meta, project_methods)], profile, kraken2_reports, bracken_reports ?: []) }

        def ch_project_taxids = params.project_expected_taxids ? file(params.project_expected_taxids, checkIfExists: true) : []
        // Taxa to pool as one species (E. coli / Shigella): the bundled table, or
        // --species_groups in its place.
        def ch_species_groups = channel.value(file(params.species_groups ?: "${projectDir}/assets/species_groups.csv", checkIfExists: true))
        def ch_qc_rules = channel.value(qcRulesFiles("${projectDir}/assets/qc_rules.csv", params.qc_rules))
        // Everything that the samples may be checked against. From the samplesheet and
        // not from the reads that are ready, so that a mistake stops the run early.
        def project_taxids = params.project_expected_taxids ? samplesheetToList(params.project_expected_taxids, "${projectDir}/assets/schema_project_expected_taxids.json") : []
        def ch_expected_taxids = ch_samplesheet
            .map { meta, _reads -> meta }
            .toList()
            .map { metas ->
                def projects = metas.collect { meta -> meta.project_id?.toString() }
                def taxids = metas.collect { meta -> meta.expected_taxid } + project_taxids.findAll { row -> row[0].toString() in projects }.collect { row -> row[1] }
                taxids.findAll { taxid -> taxid }.collect { taxid -> taxid.toString() }.unique().sort()
            }
        def ch_taxdump = channel.value(tuple(file(params.taxdump).name, ['nodes.dmp', 'names.dmp', 'merged.dmp'].collect { name -> file("${params.taxdump}/${name}", checkIfExists: true) }))
        def lookup_out = LOOKUP_TAXA(ch_taxdump, ch_expected_taxids, ch_species_groups, ch_qc_rules, file("${projectDir}/assets/speccheck_criteria.csv", checkIfExists: true), ch_species_id_manifest)
        ch_taxa = lookup_out.taxa
        def ch_manifest = ch_species_id_manifest ? lookup_out.manifest : []
        def species_check_out = SPECIES_CHECK(ch_check_in, ch_manifest, ch_project_taxids, ch_qc_rules, ch_species_groups, lookup_out.taxa)
        ch_species_check = species_check_out.result
        ch_sylph_pooled = species_check_out.pooled_profile

        // .ifEmpty([]): collectFile emits nothing at all (not even the
        // header) if its input is empty - e.g. every sample is amplicon_16s -
        // so SAMPLE_SUMMARY still gets a usable value.
        ch_species_check_summary = species_check_out.result
            .map { _meta, file -> file }
            .collectFile(
                name: 'species_check_summary.tsv',
                storeDir: "${outdir}/summary/stage_tables",
                sort: { file -> file.name },   // by file name (= sample), not full work-dir path, so row order is stable across runs
                keepHeader: true,   // each file has the header; keep it once
                skip: 1
            )
            .ifEmpty([])
    }

    emit:
    taxa                  = ch_taxa                   // path (or []) - the taxids that the run uses, in NCBI's taxonomy
    species_check         = ch_species_check          // tuple(meta, species_check.tsv) - one per profiled sample
    species_check_summary = ch_species_check_summary  // path (or []) - for SAMPLE_SUMMARY
    multiqc_files         = ch_multiqc_files   // tuple(meta, file) - per-sample MultiQC inputs, with meta for per-group reports
    sylph_profile         = ch_sylph_profile          // tuple(meta, profile.tsv) - empty channel if species ID is skipped
    sylph_pooled          = ch_sylph_pooled           // tuple(meta, <id>.sylph_pooled.tsv) - the profile with same-group hits as one row, for speccheck
}
