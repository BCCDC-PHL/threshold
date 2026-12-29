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


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--sample", required=True)
    parser.add_argument("--organism", required=True, help="as given to `speccheck collect`")
    parser.add_argument("--assembly-type", required=True, choices=["short", "long"])
    parser.add_argument("--criteria", required=True, help="the criteria file given to `speccheck collect`")
    parser.add_argument("detailed", help="detailed.<sample>.speccheck.csv")
    args = parser.parse_args()
    logging.disable(logging.WARNING)  # speccheck warns of every check that isn't met

    checks = criteria_checks(read_row(args.detailed), args.criteria, args.organism, args.assembly_type)
    writer = csv.DictWriter(sys.stdout, fieldnames=COLUMNS, delimiter="\t", lineterminator="\n")
    writer.writeheader()
    writer.writerows(check | {"sample": args.sample} for check in checks)


if __name__ == "__main__":
    main()
