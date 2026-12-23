#!/usr/bin/env python3
"""
Run Bracken on one kraken2 report: re-estimate how many reads belong to each
species, including the reads kraken2 could only place at a genus or above.

Around Bracken itself this
  - picks the k-mer distribution. Bracken needs one computed for the reads'
    length (database<length>mers.kmer_distrib, as bracken-build names them); the
    closest to the sample's mean read length (from fastp's JSON) is used, the
    longer one when two are equally close;
  - puts back the reads Bracken leaves out of its results: the unclassified ones,
    and those it could not assign to a species. Every percentage and fraction
    written is a share of ALL reads;
  - handles a sample with no species above the read threshold, for which Bracken
    itself fails: the results then have no species.

Writes
  <prefix>.bracken.report.txt  kraken2-style report. The unclassified and root
                               lines are kraken2's own counts; reads that could
                               not be assigned to a species are in root's
                               "directly assigned" column.
  <prefix>.bracken.tsv         Bracken's table, most abundant first, after an
                               `unclassified` row. fraction_total_reads is of all
                               reads; distribution_read_length says which
                               distribution was used.
"""

import argparse
import csv
import glob
import json
import os
import re
import subprocess
import sys

COLUMNS = ["name", "taxonomy_id", "taxonomy_lvl", "kraken_assigned_reads", "added_reads", "new_est_reads", "fraction_total_reads"]


def mean_read_length(path):
    """Mean read length of the reads fastp was given, over both mates."""
    with open(path) as fh:
        before = json.load(fh)["summary"]["before_filtering"]
    return before["total_bases"] / before["total_reads"] if before["total_reads"] else 0


def distribution_lengths(directory):
    names = [os.path.basename(p) for p in glob.glob(os.path.join(glob.escape(directory), "*"))]
    found = [re.fullmatch(r"database(\d+)mers\.kmer_distrib", name) for name in names]
    return sorted(int(m.group(1)) for m in found if m)


def closest(lengths, target):
    return min(lengths, key=lambda length: (abs(length - target), -length))


def read_report(path):
    """(unclassified, classified, clade reads of each species) of a kraken2 report."""
    unclassified = classified = 0
    species = []
    with open(path) as fh:
        for line in fh:
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 6:
                continue
            clade, rank, taxid = int(parts[1]), parts[-3], parts[-2]
            if taxid == "0":
                unclassified = clade
            elif taxid == "1":
                classified = clade
            elif rank == "S":
                species.append(clade)
    return unclassified, classified, species


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--report", required=True, help="kraken2 report")
    ap.add_argument("--distributions", required=True, help="directory with the database*mers.kmer_distrib files")
    ap.add_argument("--fastp-json", required=True, help="fastp JSON of the reads that were classified")
    ap.add_argument("--min-reads", type=int, default=10, help="ignore species with fewer reads than this in the kraken2 report (Bracken's -t)")
    ap.add_argument("--prefix", required=True)
    args = ap.parse_args()

    lengths = distribution_lengths(args.distributions)
    if not lengths:
        sys.exit(f"error: no database<length>mers.kmer_distrib file in {args.distributions}")
    read_length = mean_read_length(args.fastp_json)
    length = closest(lengths, read_length)
    print(f"mean read length {read_length:.1f}: using the {length} distribution (available: {', '.join(map(str, lengths))})", file=sys.stderr)

    unclassified, classified, species = read_report(args.report)
    total = unclassified + classified
    rows, taxa = [], []
    if any(reads >= args.min_reads for reads in species):
        raw_table, raw_report = f"{args.prefix}.raw.tsv", f"{args.prefix}.raw.txt"
        # bracken exits 0 when it fails: the missing table is what says so
        subprocess.run(
            ["bracken", "-d", args.distributions, "-i", args.report, "-o", raw_table, "-w", raw_report,
             "-r", str(length), "-l", "S", "-t", str(args.min_reads)],
            check=True, stdout=sys.stderr,
        )  # fmt: skip
        if not os.path.exists(raw_table) or not os.path.exists(raw_report):
            sys.exit("error: bracken wrote no results, see its messages above")
        with open(raw_table) as fh:
            rows = sorted(csv.DictReader(fh, delimiter="\t"), key=lambda r: -int(r["new_est_reads"]))
        with open(raw_report) as fh:
            taxa = [line.rstrip("\n").split("\t") for line in fh]
    else:
        print(f"no species with at least {args.min_reads} reads: nothing to estimate", file=sys.stderr)

    def share(reads):
        return reads / total if total else 0

    with open(f"{args.prefix}.bracken.tsv", "w") as fh:
        writer = csv.DictWriter(fh, COLUMNS + ["distribution_read_length"], delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerow({
            "name": "unclassified", "taxonomy_id": 0, "taxonomy_lvl": "U", "kraken_assigned_reads": unclassified, "added_reads": 0,
            "new_est_reads": unclassified, "fraction_total_reads": f"{share(unclassified):.5f}", "distribution_read_length": length,
        })  # fmt: skip
        for row in rows:
            row["fraction_total_reads"] = f"{share(int(row['new_est_reads'])):.5f}"
            writer.writerow({**row, "distribution_read_length": length})

    assigned = sum(int(row["new_est_reads"]) for row in rows)
    with open(f"{args.prefix}.bracken.report.txt", "w") as fh:
        def line(clade, direct, rank, taxid, name):
            fh.write(f"{100 * share(clade):6.2f}\t{clade}\t{direct}\t{rank}\t{taxid}\t{name}\n")

        line(unclassified, unclassified, "U", "0", "unclassified")
        line(classified, max(0, classified - assigned), "R", "1", "root")
        for _pct, clade, direct, rank, taxid, name in taxa:
            if taxid != "1":
                line(int(clade), int(direct), rank, taxid, name)


if __name__ == "__main__":
    main()
