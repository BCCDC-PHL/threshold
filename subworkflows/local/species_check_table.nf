//
// Reading SPECIES_CHECK's table: a header line and one row (columns:
// OUTPUT_FIELDS in bin/check_species.py). Everything reads it BY COLUMN NAME, so
// the order of the columns never matters, a new column breaks nobody, and a
// column a consumer doesn't know is ignored.
//
// Functions only (no workflow), so they can be tested on their own.
//

// The table as a map of column name -> value. A row shorter than the header
// leaves its last columns out (absent, not an error); extra columns are kept.
def parseSpeciesCheck(String text) {
    def lines = text.readLines().findAll { line -> line.trim() }
    def row = [:]
    if (lines.size() >= 2) {
        def names = lines[0].split('\t', -1)
        def values = lines[1].split('\t', -1)
        names.eachWithIndex { name, i ->
            if (i < values.size()) {
                row[name.trim()] = values[i]
            }
        }
    }
    return row
}

// One value of the table: null when the column is absent or holds NA/empty.
def speciesCheckValue(Map row, String column) {
    def value = row[column]
    return (value && value != 'NA') ? value : null
}

// Is the sample consistent with what it should be (a match, the right species
// mixed with others, or nothing to check it against), by the method that decides for it? Consumers that go by the
// sample's species only carry on with such samples.
def speciesCheckConsistent(Map row) {
    return row.species_verdict in ['match', 'mixed', 'not_checked']
}

// The same by sylph alone, for using the genome it found: kraken2 names a
// species but not a genome, so that always comes from sylph.
def sylphConsistent(Map row) {
    return row.sylph_verdict in ['match', 'mixed', 'not_checked']
}

// The species name to pick thresholds and BUSCO lineages by: the group's
// canonical species when the top result is in a species group (a Shigella
// flexneri / E. coli pool is judged as E. coli), else the top
// species' own name. null when there isn't one.
def checkedOrganism(Map row) {
    return speciesCheckValue(row, 'species_top_canonical_name') ?: speciesCheckValue(row, 'species_top_name')
}

// Its taxid, which is what thresholds are looked up by. null if it isn't known.
def checkedOrganismTaxid(Map row) {
    return speciesCheckValue(row, 'species_top_canonical_taxid') ?: speciesCheckValue(row, 'species_top_taxid')
}
