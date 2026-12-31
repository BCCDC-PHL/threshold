#!/usr/bin/env python3
"""
The QC cutoffs for one sample, from the QC rules files.

A rules file has a row for each measurement that has cutoffs, and which samples they
are for. An empty column means any. A species is given by its NCBI taxid:

  project_id,species_taxid,control,sample_type,platform,metric,warn_below,fail_below,warn_above,fail_above,source
  ,,,,,sylph_expected_pct,,70,,,threshold
  ,,,metagenomic,,sylph_expected_pct,,,,,threshold
  tb_genomics,,,,illumina,alignment_mean_depth_x,60,30,,,lab

For each metric, one row is used: the most specific one that fits the sample. A row for
its project comes before any that isn't, then one for its species, then for controls,
then for its sample type, then for its platform. The other rows aren't used at all, so a
row without any cutoffs turns the check off. The files are in order of precedence, lowest
first: a row replaces an earlier file's row for the same samples and metric.

  qc_rules.py species-check   prints the options for check_species.py
  qc_rules.py speccheck       prints the criteria for speccheck: the published ones
                              (--criteria), except for metrics that have a rule

The published criteria are for a species' taxid too (species_taxid). The sample's species
gets them under the name that it has in the results, whatever NCBI or the criteria call it
now. NCBI sometimes merges a taxid into another: --taxa, from lookup_taxa.py, has those.

The published criteria that are for the other assembly type are left out. speccheck
ignores those when it checks a sample, but not when it decides which limits a species has
of its own: there, a species' row for a metric turns off the limits for `all` species,
whichever type the row is for. The published N50 cutoffs are only for short reads, so a
Nanopore assembly of such a species would have no N50 check at all.
"""

import argparse
import csv
import sys

# What a rule can be for, the most important first
SELECTORS = ["project_id", "species_taxid", "control", "sample_type", "platform"]
CUTOFFS = ["warn_below", "fail_below", "warn_above", "fail_above"]
COLUMNS = SELECTORS + ["metric"] + CUTOFFS + ["source"]
DEFAULT_SOURCE = "qc_rules"

# The option of check_species.py for each metric. These only have a fail_below, and
# can't be for a species: it isn't known yet.
SPECIES_CHECK_METRICS = {
    "sylph_expected_pct": "--sylph-min-expected-pct",
    "kraken2_expected_pct": "--kraken2-min-expected-pct",
    "kraken2_classified_pct": "--kraken2-min-classified-pct",
}

# speccheck's name for each metric (tool, field), and what to multiply the cutoffs by
SPECCHECK_METRICS = {
    "sylph_top_sequence_abundance_pct": ("Sylph", "top_sequence_abundance_percent", 1),
    "sylph_n_hits": ("Sylph", "number_of_genomes", 1),
    "fastp_q30_pct": ("Fastp", "after_filtering_q30_rate", 0.01),
    "assembly_total_length_bp": ("Quast", "Total length (>= 0 bp)", 1),
    "assembly_n_contigs": ("Quast", "# contigs (>= 0 bp)", 1),
    "assembly_n50_bp": ("Quast", "N50", 1),
    "assembly_gc_pct": ("Quast", "GC (%)", 1),
    "assembly_ns_per_100kbp": ("Quast", "Ns per 100 kbp", 1),
    "assembly_checkm2_completeness_pct": ("Checkm", "Completeness", 1),
    "assembly_checkm2_contamination_pct": ("Checkm", "Contamination", 1),
    "assembly_checkm2_coding_sequences": ("Checkm", "Total_Coding_Sequences", 1),
    "assembly_busco_complete_pct": ("Busco", "Complete", 1),
    "assembly_busco_duplicated_pct": ("Busco", "Duplicated", 1),
    "assembly_busco_missing_pct": ("Busco", "Missing", 1),
    "alignment_mean_depth_x": ("DepthParser", "Depth", 1),
}

# Checked by build_sample_summary.py, against the summary's own columns. Only for negative
# controls so far.
SAMPLE_QC_METRICS = ["trimmed_bases"]


def read_rules(path):
    with open(path, newline="", encoding="utf-8-sig") as fh:
        reader = csv.DictReader(fh)
        columns = set(reader.fieldnames or [])
        if "species" in columns:
            sys.exit(f"error: {path}: the species column is now species_taxid, for its NCBI taxid instead of its name")
        if "metric" not in columns or columns - set(COLUMNS):
            sys.exit(f"error: {path}: the columns should be {','.join(COLUMNS)}")
        rules = [{column: (row.get(column) or "").strip() for column in COLUMNS} for row in reader]
    for rule in rules:
        if not any(rule["metric"] in metrics for metrics in (SPECIES_CHECK_METRICS, SPECCHECK_METRICS, SAMPLE_QC_METRICS)):
            sys.exit(f"error: {path}: there can't be a rule for '{rule['metric']}'")
        for column in CUTOFFS:
            rule[column] = float(rule[column]) if rule[column] else None
    return rules


def read_current_taxids(path):
    """taxid -> the current one for the same taxon, from lookup_taxa.py's table"""
    current = {}
    if path:
        with open(path, newline="", encoding="utf-8") as fh:
            for row in csv.DictReader(fh, delimiter="\t"):
                for taxid in [row["taxid"], *row["merged_taxids"].split(";")]:
                    current[taxid] = row["current_taxid"]
    return current


def rules_for(sample, files):
    """The rule for each metric that has one, for a sample: a dict of the SELECTORS.
    files: the rules in each file, from read_rules."""
    chosen = {}
    for rules in files:
        for rule in rules:
            if any(rule[s] and rule[s] != sample.get(s) for s in SELECTORS):
                continue
            specificity = [bool(rule[s]) for s in SELECTORS]
            best = chosen.get(rule["metric"])
            if best is None or specificity >= best[0]:
                chosen[rule["metric"]] = (specificity, rule)
    return {metric: rule for metric, (_, rule) in chosen.items()}


def species_check_options(rules):
    options = []
    for metric, option in SPECIES_CHECK_METRICS.items():
        if metric in rules and rules[metric]["fail_below"] is not None:
            options += [option, f"{rules[metric]['fail_below']:.10g}"]
    return options


def sample_qc(measured, rules):
    """(PASS, WARN or FAIL, and why) for a row of the sample summary. (None, None) if
    nothing was checked: there's no rule, or nothing was measured."""
    results = []
    for metric in SAMPLE_QC_METRICS:
        try:
            value = float(measured[metric])
        except (KeyError, TypeError, ValueError):
            continue
        rule = rules.get(metric, {})
        for column in ("fail_below", "fail_above", "warn_below", "warn_above"):
            cutoff = rule.get(column)
            if cutoff is None:
                continue
            severity, side = column.split("_")
            passed = value >= cutoff if side == "below" else value <= cutoff
            sign = {("below", True): ">=", ("below", False): "<", ("above", True): "<=", ("above", False): ">"}[side, passed]
            results.append(("PASS" if passed else severity.upper(), (metric, side), f"{metric} {value:.10g} {sign} {cutoff:.10g}"))
    if not results:
        return None, None
    worst = max((result for result, _, _ in results), key=["PASS", "WARN", "FAIL"].index)
    # For a pass, that leaves the limit for a warning, if there is one: it comes last
    reasons = {limit: why for result, limit, why in results if result == worst}
    return worst, "; ".join(reasons.values())


def speccheck_criteria(published, rules, platform, species, species_taxid):
    """The published criteria for a species and for all of them, with the rules' in place
    of those for the same metrics."""
    assembly_type = "long" if platform == "nanopore" else "short"
    replaced, added = set(), []
    for metric, (tool, field, scale) in SPECCHECK_METRICS.items():
        if metric not in rules:
            continue
        if tool == "DepthParser":
            tool = f"DepthParser.{assembly_type}"
        replaced.add((tool, field))
        for column in CUTOFFS:
            if rules[metric][column] is not None:
                severity, side = column.split("_")
                added.append({
                    "species": "all",
                    "assembly_type": "all",
                    "software": tool,
                    "field": field,
                    "operator": ">=" if side == "below" else "<=",
                    "value": f"{rules[metric][column] * scale:.10g}",
                    "severity": severity,
                    "source": rules[metric]["source"] or DEFAULT_SOURCE,
                    "special_field": "",
                })  # fmt: skip
    published = [row | {"species": species if row["species_taxid"] == species_taxid else "all"} for row in published if row["species_taxid"] in ("all", species_taxid)]
    kept = [row for row in published if row["assembly_type"] in ("all", assembly_type) and (row["software"], row["field"]) not in replaced]
    return kept + added


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    commands = parser.add_subparsers(dest="command", required=True)
    for name in ("species-check", "speccheck"):
        command = commands.add_parser(name)
        command.add_argument("--project-id", default="")
        command.add_argument("--control", default="")
        command.add_argument("--sample-type", default="")
        command.add_argument("--platform", required=True)
        if name == "speccheck":
            command.add_argument("--species", required=True, help="its name, for speccheck")
            command.add_argument("--species-taxid", default="")
            command.add_argument("--taxa", help="lookup_taxa.py's table")
            command.add_argument("--criteria", required=True, help="the published criteria (CSV)")
        command.add_argument("rules", nargs="+", help="rules files, the ones that take precedence last")
    args = parser.parse_args()

    files = [read_rules(path) for path in args.rules]
    sample = {s: getattr(args, s, "") for s in SELECTORS}
    current = read_current_taxids(getattr(args, "taxa", None))
    for row in [sample, *(rule for rules in files for rule in rules)]:
        row["species_taxid"] = current.get(row["species_taxid"], row["species_taxid"])
    rules = rules_for(sample, files)
    if args.command == "species-check":
        print(*species_check_options(rules))
        return
    with open(args.criteria, newline="", encoding="utf-8") as fh:
        reader = csv.DictReader(fh)
        published = [row | {"species_taxid": current.get(row["species_taxid"], row["species_taxid"])} for row in reader]
        fields = [field for field in reader.fieldnames if field != "species_taxid"]
        writer = csv.DictWriter(sys.stdout, fieldnames=fields, extrasaction="ignore", lineterminator="\n")
        writer.writeheader()
        writer.writerows(speccheck_criteria(published, rules, args.platform, args.species, sample["species_taxid"]))


if __name__ == "__main__":
    main()
