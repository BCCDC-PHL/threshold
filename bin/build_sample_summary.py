#!/usr/bin/env python3
"""
Build one CSV with one row per sample, pulling the main verdict/metric from
each per-stage summary TSV this pipeline already produces. Not a replacement
for those TSVs (which keep every field for each stage) - this is a single
at-a-glance table across stages.

Every stage input is optional: if a stage was skipped (or never reached a
given sample, e.g. assembly only runs for isolates), its columns are "NA" for
that row rather than the row being dropped - `--samples` (the samplesheet's
sample, platform, sample_type, samplesheet_expected_taxid) always determines which rows
exist.
"""

import argparse
import csv
import sys

from qc_rules import SELECTORS, read_rules, rules_for, sample_qc

NA = "NA"

# Each stage's columns in the summary. They have the same names as in that
# stage's own table (summary/stage_tables/), so a column is found by one name
# everywhere; the summary just picks the key ones. docs/output.md says what
# each means.
STAGE_COLUMNS = {
    "dehost": ["dehost_host_pct"],
    "species_check": [
        "expected_taxids",
        "expected_taxa_names",
        "expected_taxids_source",
        "species_id_method",
        "species_verdict",
        "species_top_name",
        "species_top_taxid",
        "species_top_pct",
        "sylph_verdict",
        "sylph_matched_taxid",
        "sylph_top_species_name",
        "species_group",
        "sylph_top_species_taxid",
        "sylph_top_accession",
        "sylph_top_adjusted_ani_pct",
        "sylph_top_taxonomic_abundance_pct",
        "sylph_top_sequence_abundance_pct",
        "sylph_n_hits",
        "sylph_dbs",
        "sylph_classified_pct",
        "sylph_expected_pct",
        "sylph_min_expected_pct",
        "kraken2_verdict",
        "kraken2_expected_pct",
        "kraken2_classified_pct",
        "kraken2_top_taxon",
        "kraken2_top_pct",
        "kraken2_dbs",
        "bracken_expected_pct",
        "bracken_top_species",
        "bracken_top_pct",
        "kraken2_min_expected_pct",
        "kraken2_min_classified_pct",
    ],
    "assembly": [
        "assembler",
        "assembly_n_contigs",
        "assembly_total_length_bp",
        "assembly_n50_bp",
        "assembly_genome_fraction_pct",
        "assembly_checkm2_completeness_pct",
        "assembly_checkm2_contamination_pct",
        "assembly_quast_genomic_features_complete",
        "assembly_quast_genomic_features_partial",
        "assembly_busco_complete_pct",
        "assembly_busco_duplicated_pct",
        "assembly_busco_missing_pct",
        "assembly_busco_lineage",
    ],
    "depth": [
        "raw_bases",
        "trimmed_bases",
        "clean_bases",
        "naive_raw_depth_x",
        "naive_clean_depth_x",
        "naive_target_size_bp",
        "naive_target_size_source",
        "fastp_duplication_pct",
    ],
    "alignment": [
        "alignment_reference",
        "alignment_mean_depth_x",
        "alignment_median_depth_x",
        "alignment_ref_bases_at_1x_frac",
        "alignment_ref_bases_at_10x_frac",
        "alignment_ref_bases_at_30x_frac",
        "alignment_ref_bases_at_50x_frac",
        "alignment_fold_80_penalty",
        "alignment_reads_aligned_frac",
        "alignment_median_insert_size_bp",
    ],
}

HEADER = (
    ["sample", "platform", "sample_type", "samplesheet_expected_taxid", "project_id", "tags", "control"]
    + STAGE_COLUMNS["dehost"]
    + STAGE_COLUMNS["species_check"]
    + ["species_check_concordance"]
    + STAGE_COLUMNS["assembly"]
    + STAGE_COLUMNS["depth"]
    + STAGE_COLUMNS["alignment"]
    + ["speccheck_overall_qc", "speccheck_reasons"]
    + ["sample_qc", "sample_qc_reasons"]
)


# Verdicts that are a real call about the expected taxa; anything else
# (no_hit, unresolved, low_classified, not_checked) means the tool made none.
CALLS = ("match", "mixed", "mismatch")


def concordance(sylph_verdict, kraken2_verdict):
    """How the sylph and kraken2 verdicts relate, for finding the samples where
    the two classifiers disagree (and so which one to trust for which data).

      agree_match     both say the sample is within the expected taxa
      agree_mixed     both say it is mostly, but with too much else
      agree_mismatch  both say it is not
      disagree        their verdicts differ
      sylph_only      only sylph made a call (kraken2: no_hit / low_classified / ...)
      kraken2_only    only kraken2 made a call
      no_call         neither did (including: no expected taxa to check against)
      NA              one of the tools did not run for the sample
    """
    if sylph_verdict in (None, "", NA) or kraken2_verdict in (None, "", NA):
        return NA
    s = sylph_verdict in CALLS
    k = kraken2_verdict in CALLS
    if s and k:
        if sylph_verdict == kraken2_verdict:
            return f"agree_{sylph_verdict}"
        return "disagree"
    if s:
        return "sylph_only"
    if k:
        return "kraken2_only"
    return "no_call"


def load_rows(path):
    if not path:
        return []
    with open(path) as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def index_by_sample(rows):
    return {row["sample"]: row for row in rows}


def load_speccheck(path):
    """speccheck's summary report.csv - comma-separated, keyed by sample_id."""
    if not path:
        return {}
    with open(path) as fh:
        return {row["sample_id"]: row for row in csv.DictReader(fh)}


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--samples", required=True, help="sample, platform, sample_type, samplesheet_expected_taxid, project_id, tags, control - the anchor row list")
    ap.add_argument("--dehost")
    ap.add_argument("--species-check")
    ap.add_argument("--assembly")
    ap.add_argument("--alignment")
    ap.add_argument("--depth", help="naive depth table (one row per sample)")
    ap.add_argument("--speccheck", help="speccheck report.csv (comma-separated, keyed by sample_id)")
    ap.add_argument("--qc-rules", nargs="+", default=[], help="QC rules files, the ones that take precedence last (see qc_rules.py)")
    args = ap.parse_args()

    samples = load_rows(args.samples)
    dehost = index_by_sample(load_rows(args.dehost))
    species_check = index_by_sample(load_rows(args.species_check))
    assembly = index_by_sample(load_rows(args.assembly))
    alignment = index_by_sample(load_rows(args.alignment))
    depth = index_by_sample(load_rows(args.depth))
    speccheck = load_speccheck(args.speccheck)
    qc_rules = [read_rules(path) for path in args.qc_rules]

    writer = csv.DictWriter(sys.stdout, fieldnames=HEADER)
    writer.writeheader()

    for row in samples:
        sample = row["sample"]
        d = dehost.get(sample, {})
        sc = species_check.get(sample, {})
        asm = assembly.get(sample, {})
        aln = alignment.get(sample, {})
        dep = depth.get(sample, {})
        sc_qc = speccheck.get(sample, {})

        out = {
            "sample": sample,
            "platform": row["platform"],
            "sample_type": row["sample_type"],
            "samplesheet_expected_taxid": row["samplesheet_expected_taxid"],
            "project_id": row.get("project_id", NA),
            "tags": row.get("tags", NA),
            "control": row.get("control", NA),
            "species_check_concordance": concordance(sc.get("sylph_verdict", NA), sc.get("kraken2_verdict", NA)),
            "speccheck_overall_qc": sc_qc.get("overall_qc") or NA,
            "speccheck_reasons": sc_qc.get("reason_summary") or NA,
        }
        for stage_rows, columns in (
            (d, STAGE_COLUMNS["dehost"]),
            (sc, STAGE_COLUMNS["species_check"]),
            (asm, STAGE_COLUMNS["assembly"]),
            (dep, STAGE_COLUMNS["depth"]),
            (aln, STAGE_COLUMNS["alignment"]),
        ):
            for column in columns:
                out[column] = stage_rows.get(column, NA)
        # Never classified, so not in the species-check table.
        if row["sample_type"] == "amplicon_16s":
            out["species_id_method"] = "none"
        result = reasons = None
        if out["control"] == "negative":
            result, reasons = sample_qc(out, rules_for({s: out.get(s) for s in SELECTORS}, qc_rules))
        out["sample_qc"], out["sample_qc_reasons"] = result or NA, reasons or NA
        writer.writerow(out)


if __name__ == "__main__":
    main()
