#!/usr/bin/env python3
"""
The QC cutoffs for one sample, from the QC rules files.

A rules file has a row for each measurement that has cutoffs, and which samples they
are for. An empty column means any:

  project_id,species,control,sample_type,platform,metric,warn_below,fail_below,warn_above,fail_above,source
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
SELECTORS = ["project_id", "species", "control", "sample_type", "platform"]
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


def read_rules(path):
    with open(path, newline="", encoding="utf-8-sig") as fh:
        reader = csv.DictReader(fh)
        columns = set(reader.fieldnames or [])
        if "metric" not in columns or columns - set(COLUMNS):
            sys.exit(f"error: {path}: the columns should be {','.join(COLUMNS)}")
        rules = [{column: (row.get(column) or "").strip() for column in COLUMNS} for row in reader]
    for rule in rules:
        if rule["metric"] not in SPECIES_CHECK_METRICS and rule["metric"] not in SPECCHECK_METRICS:
            sys.exit(f"error: {path}: there can't be a rule for '{rule['metric']}'")
        for column in CUTOFFS:
            rule[column] = float(rule[column]) if rule[column] else None
    return rules


def rules_for(sample, paths):
    """The rule for each metric that has one, for a sample: a dict of the SELECTORS."""
    chosen = {}
    for path in paths:
        for rule in read_rules(path):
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


def speccheck_criteria(published, rules, platform):
    """The published criteria, with the rules' in place of those for the same metrics."""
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
            command.add_argument("--species", required=True)
            command.add_argument("--criteria", required=True, help="the published criteria (CSV)")
        command.add_argument("rules", nargs="+", help="rules files, the ones that take precedence last")
    args = parser.parse_args()

    rules = rules_for({s: getattr(args, s, "") for s in SELECTORS}, args.rules)
    if args.command == "species-check":
        print(*species_check_options(rules))
        return
    with open(args.criteria, newline="", encoding="utf-8") as fh:
        reader = csv.DictReader(fh)
        writer = csv.DictWriter(sys.stdout, fieldnames=reader.fieldnames, lineterminator="\n")
        writer.writeheader()
        writer.writerows(speccheck_criteria(list(reader), rules, args.platform))


if __name__ == "__main__":
    main()
