#!/usr/bin/env python3
"""Cut the test taxonomy out of NCBI's full one: make_mini_taxdump.py <unpacked taxdump>.
Keeps the taxa that the test data uses, all of their ancestors, and what was merged into them."""

import csv
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
source = sys.argv[1]
wanted = {"562", "620", "624", "83334", "1762", "1764", "43675"}
for manifest in ("species_db", "species_groups"):
    with open(os.path.join(HERE, "..", manifest, "manifest.csv")) as fh:
        for row in csv.DictReader(fh):
            wanted |= {row["taxid"], row["species_taxid"]}


def rows(name):
    with open(os.path.join(source, name), encoding="utf-8") as fh:
        for line in fh:
            yield line, line.rstrip("\t|\n").split("\t|\t")


parents = {fields[0]: fields[1] for _, fields in rows("nodes.dmp")}
keep = {"1"}
for taxid in wanted:
    while taxid not in keep:
        keep.add(taxid)
        taxid = parents[taxid]
for name, column, kept in (("nodes.dmp", 0, lambda f: True), ("names.dmp", 0, lambda f: f[3] == "scientific name"), ("merged.dmp", 1, lambda f: True)):
    with open(os.path.join(HERE, name), "w", encoding="utf-8") as out:
        out.writelines(line for line, fields in rows(name) if fields[column] in keep and kept(fields))
