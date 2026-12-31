#!/usr/bin/env python3
"""
Naive depth of one sample: sequenced bases divided by the size of the target.

Simple on purpose. It does not look at what the reads are or where they map, so
it is always available and easy to explain; it is not a substitute for aligned
depth (see the alignment QC), which is against a reference and per position.

  raw_bases    bases before any trimming or dehosting (fastp / fastplong
               `before_filtering` of the first pass): what was sequenced
  trimmed_bases  bases after trimming, but before dehosting (`after_filtering` of
               the first pass): everything but adapters and poor reads
  clean_bases  bases of the reads that flow downstream, after trimming and
               dehosting (the same field of the final pass)

Target size, best available wins (the one used is reported as naive_target_size_source):
  1. sample    the samplesheet's `genome_size` (for amplicon libraries this is
               the size of the target region)
  2. reference the length of the sample's reference genome FASTA
  3. table     a coarse per-species lookup on the species-ID top hit's taxid
There is deliberately no generic fallback: a depth over a guessed size is worse
than no depth. With no size, the depths are NA.

Also reports fastp's duplication rate (Illumina; NA for long reads), from the
first pass, so it is the rate of the library as sequenced.

Prints a header line and one tab-separated row (OUTPUT_FIELDS).
"""

import argparse
import json
import os
import sys

from resolve_genome_size import reference_length, table_lookup

NA = "NA"

OUTPUT_FIELDS = [
    "sample",
    "platform",
    "raw_bases",
    "trimmed_bases",
    "clean_bases",
    "naive_target_size_bp",
    "naive_target_size_source",
    "naive_raw_depth_x",
    "naive_clean_depth_x",
    "fastp_duplication_pct",
]


def total_bases(path, stage="before_filtering"):
    """Bases before (or after) filtering in a fastp / fastplong JSON report (or None)."""
    if not path or not os.path.exists(path) or os.path.getsize(path) == 0:
        return None
    with open(path) as fh:
        report = json.load(fh)
    try:
        return int(report["summary"][stage]["total_bases"])
    except (KeyError, TypeError, ValueError):
        return None


def duplication_rate(path):
    """fastp's duplication rate as a percentage (None for fastplong, which has none)."""
    if not path or not os.path.exists(path) or os.path.getsize(path) == 0:
        return None
    with open(path) as fh:
        report = json.load(fh)
    try:
        return float(report["duplication"]["rate"]) * 100
    except (KeyError, TypeError, ValueError):
        return None


def target_size(override, reference, taxid, table):
    """(size in bp, source), or (None, None) when nothing says how big the target is."""
    if override:
        return override, "sample"
    if reference:
        length = reference_length(reference)
        if length:
            return length, "reference"
    if table and taxid:
        size = table_lookup(table, taxid)
        if size:
            return size, "table"
    return None, None


def fmt(value, digits=4):
    return NA if value is None else f"{value:.{digits}g}"


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--sample", required=True)
    ap.add_argument("--platform", required=True)
    ap.add_argument("--raw-json", help="fastp / fastplong report of the first (trimming) pass")
    ap.add_argument("--clean-json", help="fastp / fastplong report of the final (trimmed + dehosted) reads")
    ap.add_argument("--override", type=int, default=None, help="target size (bp) from the samplesheet")
    ap.add_argument("--reference", default=None, help="reference genome FASTA (optionally gzipped)")
    ap.add_argument("--taxid", default=None, help="species taxid of the species-ID top hit")
    ap.add_argument("--table", default=None, help="taxid -> approx genome size TSV")
    args = ap.parse_args()

    raw = total_bases(args.raw_json)
    trimmed = total_bases(args.raw_json, "after_filtering")
    clean = total_bases(args.clean_json)
    size, source = target_size(args.override, args.reference, args.taxid, args.table)

    def depth(bases):
        return None if bases is None or not size else bases / size

    print("\t".join(OUTPUT_FIELDS))
    print(
        "\t".join(
            [
                args.sample,
                args.platform,
                NA if raw is None else str(raw),
                NA if trimmed is None else str(trimmed),
                NA if clean is None else str(clean),
                NA if size is None else str(size),
                source or NA,
                fmt(depth(raw)),
                fmt(depth(clean)),
                fmt(duplication_rate(args.raw_json)),
            ]
        )
    )


if __name__ == "__main__":
    sys.exit(main())
