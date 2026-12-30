#!/usr/bin/env python3
"""
Write the rows of a speccheck criteria file that apply to one assembly type
(`short` or `long`): those for it, and those for `all`.

speccheck ignores the other type's rows when it checks a sample, but not when it
decides which limits a species has of its own: there, a species' row for a metric
turns off the limits for `all` species, whichever type the row is for. The published
N50 cutoffs are only for short reads, so without this a Nanopore assembly of such a
species would have no N50 check at all.
"""

import argparse
import csv
import sys


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--assembly-type", required=True, choices=["short", "long"])
    parser.add_argument("criteria", help="speccheck criteria CSV")
    args = parser.parse_args()

    with open(args.criteria, newline="", encoding="utf-8") as fh:
        reader = csv.DictReader(fh)
        writer = csv.DictWriter(sys.stdout, fieldnames=reader.fieldnames, lineterminator="\n")
        writer.writeheader()
        writer.writerows(row for row in reader if row["assembly_type"] in ("all", args.assembly_type))


if __name__ == "__main__":
    main()
