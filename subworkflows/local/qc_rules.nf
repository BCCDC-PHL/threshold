//
// QC rules (assets/qc_rules.csv, and the user's own in --qc_rules): the cutoffs for
// the species check, assembly QC and sample QC, for all samples or for some of them.
// bin/qc_rules.py chooses the ones for each sample. These functions check the user's
// file at startup, once it fits assets/schema_qc_rules.json.
//
// Plain functions (no workflow), so they can be unit-tested (tests/qc_rules.nf.test).
//

// Both files, the one that takes precedence last.
def qcRulesFiles(String default_rules, own_rules) {
    return [default_rules, own_rules].findAll { path -> path }.collect { path -> file(path, checkIfExists: true) }
}

// Problems with the user's rules: [errors: [...], warnings: [...]]. `rows` are the rows
// as nf-schema's samplesheetToList returns them, and `sample_metas` the samplesheet's
// meta maps.
def qcRulesProblems(List sample_metas, List rows) {
    def columns = ['project_id', 'species_taxid', 'control', 'sample_type', 'platform', 'metric', 'warn_below', 'fail_below', 'warn_above', 'fail_above', 'source']
    def species_check = ['sylph_expected_pct', 'kraken2_expected_pct', 'kraken2_classified_pct']
    // An empty value is [] or null
    def rules = rows.collect { row -> [columns, row].transpose().collectEntries { column, value -> [(column): value == [] ? null : value] } }
    def sample_qc = ['trimmed_bases']
    def errors = []
    rules.eachWithIndex { rule, i ->
        def name = "rule ${i + 1} (${rule.metric})"
        if (rule.metric in species_check) {
            if (rule.species_taxid) {
                errors << "${name} can't be for a species, because it's used to check which one it is".toString()
            }
            if ([rule.warn_below, rule.warn_above, rule.fail_above].any { cutoff -> cutoff != null }) {
                errors << "${name} can only have a fail_below: the least that's needed for the species check".toString()
            }
        }
        // Without this, a project's rule for all of its samples would replace the default
        // for negative controls.
        if (rule.metric in sample_qc) {
            if (rule.control != 'negative') {
                errors << "${name} has to be for negative controls: put negative in its control column".toString()
            }
            if (rule.species_taxid) {
                errors << "${name} can't be for a species: it's checked whatever was found".toString()
            }
        }
        if (rule.warn_below != null && rule.fail_below != null && rule.warn_below < rule.fail_below) {
            errors << "${name} would never warn: its warn_below is lower than its fail_below".toString()
        }
        if (rule.warn_above != null && rule.fail_above != null && rule.warn_above > rule.fail_above) {
            errors << "${name} would never warn: its warn_above is higher than its fail_above".toString()
        }
    }
    rules.withIndex().groupBy { rule, _i -> columns.take(6).collect { column -> rule[column]?.toString() } }.each { _key, same ->
        if (same.size() > 1) {
            errors << "rules ${same.collect { _rule, i -> i + 1 }.join(' and ')} are for the same metric (${same[0][0].metric}) and samples".toString()
        }
    }
    def used = sample_metas.collect { meta -> meta.project_id?.toString() }
    def unused = rules.collect { rule -> rule.project_id?.toString() }.findAll { project -> project && !(project in used) }.unique()
    def warnings = unused ? ["--qc_rules has rules for project(s) with no samples in this samplesheet: ${unused.join(', ')}".toString()] : []
    return [errors: errors, warnings: warnings]
}
