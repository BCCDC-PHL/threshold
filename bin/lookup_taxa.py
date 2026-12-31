#!/usr/bin/env python3
"""
Look up the taxa that a run needs in NCBI's taxonomy, once, for the species check.

Reads nodes.dmp, names.dmp and merged.dmp from --taxdump, which are in both of NCBI's
downloads (taxdump.tar.gz and new_taxdump.tar.gz). They're too large to read again for
every sample. Writes

  --taxa-out      each expected taxid, each member of a species group, and each species
                  that has QC rules or criteria, by the taxid it was given as (TAXA_FIELDS)
  --manifest-out  the species-ID manifest (accession -> taxid), with every genome's
                  lineage_taxids from this taxonomy, in place of any that it had. A genome
                  whose taxid isn't in the taxonomy keeps what it had.

NCBI sometimes merges a taxid into another. Databases can be of different ages, so
the taxa have all of their taxids: the current one, and those that were merged into it.

Stops with a message if a taxid isn't in the taxonomy (a typing mistake, or newer than
the download), or if the species groups or QC rules files aren't right. The published
criteria are the exception: a species of theirs that isn't in the taxonomy is left out.
"""

import argparse
import csv
import os
import sys
from array import array

from qc_rules import read_rules

NA = "NA"
TAXA_FIELDS = ["taxid", "current_taxid", "name", "rank", "lineage_taxids", "merged_taxids"]
GROUP_FIELDS = ["group_name", "taxid", "taxon_name", "treated_as_taxid_for_qc"]
FILES = ("nodes.dmp", "names.dmp", "merged.dmp")


def dmp_rows(path):
    with open(path, encoding="utf-8") as fh:
        for line in fh:
            yield line.rstrip("\t|\n").split("\t|\t")


class Taxonomy:
    def __init__(self, directory):
        missing = [name for name in FILES if not os.path.isfile(os.path.join(directory, name))]
        if missing:
            sys.exit(f"error: {', '.join(missing)} not found in the --taxdump directory. It should have the unpacked contents of NCBI's taxdump.tar.gz.")
        self.directory = directory
        self.parents = array("l")  # by taxid: 0 where there is no such taxon
        self.ranks = {}  # rank -> a small number, as there are millions of taxa
        self.rank_of = array("b")
        for taxid, parent, rank, *_ in dmp_rows(os.path.join(directory, "nodes.dmp")):
            taxid = int(taxid)
            if taxid >= len(self.parents):
                extra = taxid + 1 - len(self.parents)
                self.parents.extend([0] * extra)
                self.rank_of.extend([0] * extra)
            self.parents[taxid] = int(parent)
            self.rank_of[taxid] = self.ranks.setdefault(rank, len(self.ranks))
        self.merged = {int(old): int(new) for old, new in dmp_rows(os.path.join(directory, "merged.dmp"))}

    def current(self, taxid):
        """The current taxid for one that may have been merged into another. None if it isn't in the taxonomy."""
        taxid = self.merged.get(taxid, taxid)
        return taxid if 0 < taxid < len(self.parents) and self.parents[taxid] else None

    def lineage(self, taxid):
        """A current taxid's ancestors and itself, from the top. Without the root, which everything is in."""
        lineage = []
        while taxid != 1:
            lineage.append(taxid)
            taxid = self.parents[taxid]
        return lineage[::-1]

    def rank(self, taxid):
        return next(rank for rank, number in self.ranks.items() if number == self.rank_of[taxid])

    def names(self, taxids):
        wanted = {str(taxid) for taxid in taxids}
        return {int(row[0]): row[1] for row in dmp_rows(os.path.join(self.directory, "names.dmp")) if row[0] in wanted and row[3] == "scientific name"}


def read_csv(path):
    with open(path, newline="", encoding="utf-8-sig") as fh:
        reader = csv.DictReader(fh)
        return reader.fieldnames or [], [{key: (value or "").strip() for key, value in row.items() if key} for row in reader]


def group_problems(fields, rows):
    if [field for field in GROUP_FIELDS if field not in fields]:
        return [f"the species groups file's columns should be {','.join(GROUP_FIELDS)}"]
    problems, treated_as = [], {}
    for line, row in enumerate(rows, start=2):
        if not row["group_name"] or not row["taxid"].isdigit() or not row["treated_as_taxid_for_qc"].isdigit():
            problems.append(f"line {line} of the species groups file needs a group_name, and a numeric taxid and treated_as_taxid_for_qc")
        elif treated_as.setdefault(row["group_name"], row["treated_as_taxid_for_qc"]) != row["treated_as_taxid_for_qc"]:
            problems.append(f"line {line} of the species groups file has a different treated_as_taxid_for_qc from the rest of its group ({row['group_name']}): it has to be the same for all of them")
    return problems


def write(path, fields, rows, delimiter):
    with open(path, "w", newline="", encoding="utf-8") as fh:
        writer = csv.DictWriter(fh, fields, delimiter=delimiter, lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--taxdump", required=True, help="directory with NCBI's nodes.dmp, names.dmp and merged.dmp")
    ap.add_argument("--expected-taxids", nargs="*", default=[], help="the taxids that the run's samples and their projects expect")
    ap.add_argument("--species-groups", help=f"CSV of {','.join(GROUP_FIELDS)}")
    ap.add_argument("--qc-rules", nargs="*", default=[], help="QC rules files")
    ap.add_argument("--criteria", help="the published criteria for each species")
    ap.add_argument("--manifest", help="species-ID manifest")
    ap.add_argument("--taxa-out", required=True)
    ap.add_argument("--manifest-out")
    args = ap.parse_args()

    wanted = {taxid: "an expected taxid of a sample or its project" for taxid in args.expected_taxids}
    problems = []
    treated_as, groups = set(), {}
    if args.species_groups:
        fields, rows = read_csv(args.species_groups)
        problems += group_problems(fields, rows)
        if not problems:
            for row in rows:
                wanted.setdefault(row["taxid"], f"in the species group {row['group_name']}")
                wanted.setdefault(row["treated_as_taxid_for_qc"], f"treated_as_taxid_for_qc of the species group {row['group_name']}")
                treated_as.add(row["treated_as_taxid_for_qc"])
                groups[row["taxid"]] = row
    for_species = {rule["species_taxid"] for path in args.qc_rules for rule in read_rules(path) if rule["species_taxid"]}
    for taxid in sorted(for_species):
        wanted.setdefault(taxid, "in the QC rules")
    if problems:
        sys.exit("error: " + "\n  ".join(problems))

    taxonomy = Taxonomy(args.taxdump)
    current = {taxid: taxonomy.current(int(taxid)) if taxid.isdigit() else None for taxid in wanted}
    unknown = [f"{taxid} ({why})" for taxid, why in wanted.items() if current[taxid] is None]
    if unknown:
        sys.exit("error: not in the NCBI taxonomy in --taxdump. Check them for mistakes, or use a newer download:\n  " + "\n  ".join(unknown))

    if args.criteria:
        for taxid in {row["species_taxid"] for row in read_csv(args.criteria)[1]} - {"all"}:
            now = taxonomy.current(int(taxid))
            if now:
                current.setdefault(taxid, now)

    merged_into = {}
    for old, new in taxonomy.merged.items():
        merged_into.setdefault(new, []).append(old)
    names = taxonomy.names(current.values())
    # The cutoffs for assembly QC are by species: with any other rank, they would quietly not be used.
    for what, taxids in (("treated_as_taxid_for_qc in the species groups file", treated_as), ("species_taxid in the QC rules", for_species)):
        not_species = [f"{taxid} ({names.get(current[taxid], NA)}) is a {taxonomy.rank(current[taxid])}" for taxid in sorted(taxids) if taxonomy.rank(current[taxid]) != "species"]
        if not_species:
            sys.exit(f"error: {what} has to be a species, but " + ", ".join(not_species))
    # Neither would a rule for a species that is always treated as another one
    members = {current[taxid]: row for taxid, row in groups.items()}
    for taxid in sorted(for_species):
        group = next((members[ancestor] for ancestor in taxonomy.lineage(current[taxid]) if ancestor in members), None)
        if group and current[group["treated_as_taxid_for_qc"]] != current[taxid]:
            problems.append(f"{taxid} ({names.get(current[taxid], NA)}) is in the species group {group['group_name']}, so use {group['treated_as_taxid_for_qc']}")
    if problems:
        sys.exit("error: species_taxid in the QC rules would never be used:\n  " + "\n  ".join(problems))
    write(args.taxa_out, TAXA_FIELDS, [
        {
            "taxid": taxid,
            "current_taxid": now,
            "name": names.get(now, NA),
            "rank": taxonomy.rank(now),
            "lineage_taxids": ";".join(map(str, taxonomy.lineage(now))),
            "merged_taxids": ";".join(map(str, sorted(merged_into.get(now, [])))) or NA,
        }
        for taxid, now in current.items()
    ], "\t")  # fmt: skip

    if args.manifest and args.manifest_out:
        fields, rows = read_csv(args.manifest)
        lineages, unresolved = {}, 0
        for row in rows:
            known = (taxonomy.current(int(row[f])) for f in ("taxid", "species_taxid") if row.get(f, "").isdigit())
            now = next((taxid for taxid in known if taxid), None)
            if now is None:
                unresolved += 1
                continue
            if now not in lineages:
                lineages[now] = ";".join(map(str, taxonomy.lineage(now)))
            row["lineage_taxids"] = lineages[now]
        write(args.manifest_out, fields + ([] if "lineage_taxids" in fields else ["lineage_taxids"]), rows, ",")
        if unresolved:
            print(f"warning: {unresolved} of the manifest's {len(rows)} genomes have a taxid that isn't in the taxonomy", file=sys.stderr)


if __name__ == "__main__":
    main()
