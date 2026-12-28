//
// Which tool decides a sample's species verdict (`species_verdict`):
//
//   sylph    its top hit must be in the expected taxa. For reads that cover the
//            whole genome: sylph finds nothing when only a small part of it was
//            sequenced.
//   kraken2  enough of the classified reads must be in the expected taxa (by
//            Bracken's estimates where there are any). For targeted panels.
//   none     no verdict.
//
// The default comes from the sample type; --project_species_id_methods (CSV,
// project_id,species_id_method) sets it for a project. Both tools run whatever
// the method is, and there is no falling back from one to the other: if the
// chosen one finds nothing, that is the result.
//
// Plain functions (no workflow), so they can be unit-tested
// (tests/species_id_method.nf.test) and shared by the startup checks
// (utils_nfcore_threshold_pipeline) and SPECIES_ID.
//

include { resolveProjectDbs } from './project_dbs'

def defaultSpeciesIdMethod(sampleType) {
    return [amplicon_targeted: 'kraken2', amplicon_16s: 'none'][sampleType?.toString()] ?: 'sylph'
}

// project_id -> method, from the rows nf-schema's samplesheetToList returns.
def parseSpeciesIdMethods(List rows) {
    return rows.collectEntries { row -> [(row[0].toString().trim()): row[1].toString().trim()] }
}

// amplicon_16s samples are never classified, so a project's method doesn't
// apply to them.
def resolveSpeciesIdMethod(Map meta, Map projectMethods) {
    def listed = meta.project_id ? projectMethods[meta.project_id.toString()] : null
    return meta.sample_type != 'amplicon_16s' && listed ? listed : defaultSpeciesIdMethod(meta.sample_type)
}

// Checked at startup: [errors: [...], warnings: [...]]. `rows` are the raw CSV
// rows (so repeated projects are visible); the last two arguments are the
// kraken2 databases, as for resolveProjectDbs.
def speciesIdMethodProblems(List metas, List rows, Map projectKraken2Dbs, defaultKraken2Db) {
    def errors = []
    def warnings = []

    rows.groupBy { row -> row[0].toString().trim() }.each { project, listed ->
        def methods = listed.collect { row -> row[1].toString().trim() }.unique()
        if (methods.size() > 1) {
            errors.add("project '${project}' is listed with more than one method in --project_species_id_methods (${methods.join(', ')}); give each project exactly one".toString())
        }
    }

    def methods = parseSpeciesIdMethods(rows)
    def without = metas
        .findAll { meta -> resolveSpeciesIdMethod(meta, methods) == 'kraken2' && !resolveProjectDbs(meta, projectKraken2Dbs, defaultKraken2Db) }
        .collect { meta -> meta.id.toString() }
        .unique()
    if (without) {
        def shown = without.take(5).join(', ') + (without.size() > 5 ? " and ${without.size() - 5} more" : '')
        errors.add("kraken2 decides the species of sample(s) ${shown}, but they have no kraken2 database: set --kraken2_db, list a database for their project in --project_kraken2_dbs, or choose another method for it in --project_species_id_methods (kraken2 is the default for amplicon_targeted samples)".toString())
    }

    def used = metas.collect { meta -> meta.project_id?.toString() }.findAll { p -> p }.unique()
    def unused = methods.keySet().findAll { project -> !(project in used) }
    if (unused) {
        warnings.add("--project_species_id_methods lists project(s) with no samples in this samplesheet: ${unused.join(', ')}".toString())
    }

    return [errors: errors, warnings: warnings]
}
