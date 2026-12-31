# Test taxonomy

The part of [NCBI's taxonomy](https://ftp.ncbi.nlm.nih.gov/pub/taxonomy/) (April 2026) that the
test data needs, for `--taxdump`: the taxa in the test manifests, a few others, and their ancestors.
The rows are NCBI's own, but only the scientific names are kept. `make_mini_taxdump.py` makes it
from the full download, and lists the taxa.
