#!/usr/bin/env python3
"""List every check that speccheck made on a sample: the value, the cutoffs and the result.

speccheck's own output has the values and each metric's result, but the cutoffs only for
the checks that weren't passed. This adds them, one row per check, for
summary/stage_tables/speccheck_checks.tsv. It runs in speccheck's container, and uses its
code to choose the criteria and compare the values, so that the results can't differ.
It stops with an error if they do.
"""

import argparse
import csv
import logging
import sys

from speccheck.collect import check_criteria, criteria_applies_to_software
from speccheck.criteria import get_criteria_layers
from speccheck.qualibact import METRIC_COLUMNS, evaluate_qualibact_row, load_thresholds

NA = "NA"
COLUMNS = ["sample", "tool", "metric", "value", "operator", "warn_cutoff", "fail_cutoff", "source", "status"]


def read_row(path):
    with open(path, newline="") as fh:
        rows = list(csv.DictReader(fh))
    if len(rows) != 1:
        sys.exit(f"Expected one sample in {path}, found {len(rows)}")
    return rows[0]


def worst(statuses):
    ranks = ["PASS", "WARN", "FAIL"]
    return max(statuses, key=ranks.index, default="PASS")


def add_check(checks, tool, metric, value, operator, source, severity, cutoff, status):
    """Add a criterion to `checks`. The warn and fail cutoffs of the same rule share a row."""
    for check in checks:
        if [check["tool"], check["metric"], check["operator"], check["source"]] == [tool, metric, operator, source] and check[f"{severity}_cutoff"] == NA:
            break
    else:
        check = dict.fromkeys(COLUMNS, NA) | {"tool": tool, "metric": metric, "value": value, "operator": operator, "source": source, "status": status}
        checks.append(check)
    check[f"{severity}_cutoff"] = cutoff
    if status != "NOT_EVALUATED":
        check["status"] = worst([check["status"], status])


def criteria_checks(detailed, criteria_file, organism, assembly_type):
    """The checks against the criteria file, from speccheck's detailed CSV."""
    layers = get_criteria_layers(criteria_file, organism)
    ran = [column.removesuffix(".all_checks_passed") for column in detailed if column.endswith(".all_checks_passed")]
    checks, reasons = [], {"warn": [], "fail": []}
    for criterion in layers["baseline"] + layers["species"]:
        software, field, severity = criterion["software"], criterion["field"], criterion["severity"]
        tool = next((name for name in ran if criteria_applies_to_software(software, name)), None)
        if tool is None or criterion["assembly_type"] not in ("all", assembly_type):
            continue
        value = detailed.get(f"{tool}.{field}") or None
        # As parsed, for check_criteria. Only the depth has a type of reads.
        parsed = {field: value, "Read_type": detailed.get("Depth.Read_type", "")}
        if value is None:
            status = "NOT_EVALUATED"
        elif check_criteria(criterion, parsed):
            status = "PASS"
        else:
            status = severity.upper()
            reasons[severity].append(f"{software}.{field} {criterion['operator']}{criterion['value']} ({criterion['source']})")
        add_check(checks, tool, field, value or NA, criterion["operator"], criterion["source"], severity, criterion["value"], status)

    for severity, column in [("warn", "speccheck_warning_reasons"), ("fail", "speccheck_failure_reasons")]:
        theirs = {reason for reason in detailed[column].split("; ") if reason != "none"}
        if theirs != set(reasons[severity]):
            sys.exit(f"The {severity} results differ from speccheck's: {sorted(theirs ^ set(reasons[severity]))}")
    return checks


def qualibact_checks(concise, organism):
    """The checks of `speccheck summary --qualibact-compat`, which compares the sample with
    QualiBact's cutoffs for its species separately. The overall result is the worse of the two."""
    result = evaluate_qualibact_row(concise, species=organism)
    # speccheck uses those of E. coli for Shigella
    species = "Escherichia coli" if organism.split(" ")[0] == "Shigella" else organism
    checks = []
    for threshold in load_thresholds().get(species, ()):
        value = next((concise[column] for column in METRIC_COLUMNS[threshold.metric] if concise.get(column)), None)
        if value is None:
            continue
        for operator, limits in [(">=", [("warn", threshold.warn_lower), ("fail", threshold.fail_lower)]), ("<=", [("warn", threshold.warn_upper), ("fail", threshold.fail_upper)])]:
            for severity, cutoff in limits:
                if cutoff is not None:
                    met = float(value) >= cutoff if operator == ">=" else float(value) <= cutoff
                    add_check(checks, "QualiBact", threshold.metric, value, operator, "qualibact", severity, f"{cutoff:.12g}", "PASS" if met else severity.upper())

    tier = result["qualibact_compat_tier"]
    if checks and tier != worst(check["status"] for check in checks):
        sys.exit(f"The result of the comparison with QualiBact differs from speccheck's: {tier}")
    return checks


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--sample", required=True)
    parser.add_argument("--organism", required=True, help="as given to `speccheck collect`")
    parser.add_argument("--assembly-type", required=True, choices=["short", "long"])
    parser.add_argument("--criteria", required=True, help="the criteria file given to `speccheck collect`")
    parser.add_argument("concise", help="<sample>.speccheck.csv, which the summary goes by")
    parser.add_argument("detailed", help="detailed.<sample>.speccheck.csv")
    args = parser.parse_args()
    logging.disable(logging.WARNING)  # speccheck warns of every check that isn't met

    checks = criteria_checks(read_row(args.detailed), args.criteria, args.organism, args.assembly_type) + qualibact_checks(read_row(args.concise), args.organism)
    writer = csv.DictWriter(sys.stdout, fieldnames=COLUMNS, delimiter="\t", lineterminator="\n")
    writer.writeheader()
    writer.writerows(check | {"sample": args.sample} for check in checks)


if __name__ == "__main__":
    main()
