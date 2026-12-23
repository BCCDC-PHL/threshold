//
// The part of the MultiQC config that depends on the run: the kraken2 databases.
// The rest is in assets/multiqc_config.yml.
//
// Functions only (no workflow), so they can be tested on their own.
//

// A single-quoted YAML string.
def yamlQuote(text) {
    return "'" + text.toString().replace("'", "''") + "'"
}

// YAML for a list of kraken2 database names. A report is named
// <sample>.<database>.kraken2.report.txt and either part can contain dots, so
// MultiQC can only find the sample name if it is told the database's. Each
// database gets its own section: in a shared one, a sample screened against two
// databases would keep only one of its results.
def multiqcKraken2Config(List databases) {
    def names = databases.collect { db -> db.toString() }.unique().sort()
    def order = ['  - fastp']
    def clean = []
    names.eachWithIndex { db, i ->
        def anchor = "kraken2_db${i + 1}"
        def escaped = db.replaceAll(/([^A-Za-z0-9_])/, '\\\\$1')
        order.addAll([
            '  - kraken:',
            "      name: ${yamlQuote('Kraken2: ' + db)}",
            "      anchor: ${anchor}",
            '      path_filters:',
            "        - ${yamlQuote('*.' + db.replaceAll(/[\[\]*?]/, '?') + '.kraken2.report.txt')}",
        ])
        clean.addAll([
            '  - type: regex',
            "    pattern: ${yamlQuote('\\.' + escaped + '\\.kraken2\\.report\\.txt$')}",
            "    module: ${anchor}",
        ])
    }
    order.addAll(['  - quast', '  - checkm2', '  - busco', '  - fastqc:', '      generalstats: false'])
    def lines = ['module_order:'] + order + (clean ? ['extra_fn_clean_exts:'] + clean : [])
    return lines.join('\n') + '\n'
}
