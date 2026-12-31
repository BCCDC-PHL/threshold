//
// The part of the MultiQC config that depends on the run: the kraken2 databases
// and BUSCO lineages.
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
// databases would keep only one of its results. Bracken's reports, in the same
// format and named <sample>.<database>.bracken.report.txt, get a section of
// their own ahead of kraken2's (it is left out of a report with no such files).
//
// The species and BUSCO graphs open on percentages. MultiQC has no setting for
// all graphs, only one per graph ID, which has the section or lineage in it. fastp's
// opens on counts, to show how much data each sample has.
def multiqcRunConfig(List databases, List buscoLineages) {
    def names = databases.collect { db -> db.toString() }.unique().sort()
    def order = ['  - fastp']
    def clean = []
    def columns = []
    def graphs = buscoLineages.collect { lineage -> 'busco_plot_' + lineage.toString().replaceAll(/\W+/, '_') }.unique().sort()
    names.eachWithIndex { db, i ->
        def escaped = db.replaceAll(/([^A-Za-z0-9_])/, '\\\\$1')
        [[tool: 'bracken', name: 'Bracken', about: 'Species abundances re-estimated from the kraken2 results: reads that kraken2 could only place at a genus or above are assigned to species. Other is less common species, plus reads that could not be assigned.'], [tool: 'kraken2', name: 'Kraken2', about: null]].each { section ->
            def anchor = "${section.tool}_db${i + 1}"
            order.addAll([
                '  - kraken:',
                "      name: ${yamlQuote(section.name + ': ' + db)}",
                "      anchor: ${anchor}",
            ])
            graphs.add("${anchor}-top-n-plot")
            if (section.tool == 'bracken') {
                order.addAll(['      href: https://ccb.jhu.edu/software/bracken/', '      doi: 10.7717/peerj-cs.104'])
                // the same number as in kraken2's column
                columns.addAll(["  ${yamlQuote(section.name + ': ' + db)}:", '    pct_unclassified: false'])
            }
            if (section.about) {
                order.add("      info: ${yamlQuote(section.about)}")
            }
            order.addAll([
                '      path_filters:',
                "        - ${yamlQuote('*.' + db.replaceAll(/[\[\]*?]/, '?') + '.' + section.tool + '.report.txt')}",
            ])
            clean.addAll([
                '  - type: regex',
                "    pattern: ${yamlQuote('\\.' + escaped + '\\.' + section.tool + '\\.report\\.txt$')}",
                "    module: ${anchor}",
            ])
        }
    }
    order.addAll(['  - quast', '  - checkm2', '  - busco'])
    def lines = ['module_order:'] + order + (clean ? ['extra_fn_clean_exts:'] + clean + ['table_columns_visible:'] + columns : [])
    if (graphs) {
        lines += ['custom_plot_config:'] + graphs.collectMany { id -> ["  ${id}:", '    cpswitch_c_active: false'] }
    }
    return lines.join('\n') + '\n'
}
