#!/usr/bin/env python3
"""
Build the speccheck criteria file the pipeline uses by default
(assets/speccheck_criteria.csv): speccheck's bundled criteria (QualiBact and
the generic baseline) with our own rows layered over them.

speccheck takes ONE criteria file and has no layering of its own, and a custom
file replaces the bundled one entirely. So thresholds we want to control live
in a small, reviewable overrides file (assets/speccheck_criteria_overrides.csv,
same columns as the criteria file) and this script merges the two.

An override row replaces EVERY base row for the same metric (software, field) that it
covers - the whole set of thresholds, so a stale warn row is never left behind - and
is then added. What it covers:
  - species: a row for a species covers that species. A row for `all` covers every
    species, including those with thresholds of their own, except the ones that
    the overrides have their own row for.
  - assembly type: `short` and `long` cover that type, `all` covers both. If only one
    type of an `all` base row is covered, the row is kept for the other one.
A row with operator `drop` (value ignored) removes those base rows and adds
nothing, i.e. switches the criterion off. A row that matches no base row is
just added (depth rows, for instance, have nothing to replace). A `drop` that
matches nothing is an error: it is almost certainly a typo.

speccheck has its species by name, and NCBI renames them. assets/speccheck_species.csv has
the NCBI taxid and current name of each one, and the output has those, as the pipeline
goes by the taxid. A species without a taxid there is left out: its note says why. One
that isn't there at all is an error, so add it.

Rows with no `source` get `threshold`, so a result can be told apart from the
QualiBact / speccheck-default rows it replaced.

Usage:
  build_speccheck_criteria.py -o assets/speccheck_criteria.csv
  build_speccheck_criteria.py --check      # exit 1 if the committed file is stale

--base defaults to the criteria.csv bundled with the installed speccheck
(`pip install speccheck-qc==<version the pipeline runs>`). Re-run after bumping
speccheck and review the diff: it shows what changed upstream.
"""

import argparse
import csv
import sys
from pathlib import Path

HEADER = ["species", "assembly_type", "software", "field", "operator", "value", "severity", "source", "special_field"]
OUTPUT_HEADER = ["species_taxid", *HEADER]
KEY = ("species", "assembly_type", "software", "field")
DEFAULT_SOURCE = "threshold"
REPO = Path(__file__).resolve().parent.parent
DEFAULT_OUT = REPO / "assets" / "speccheck_criteria.csv"
DEFAULT_SPECIES = REPO / "assets" / "speccheck_species.csv"
DEFAULT_OVERRIDES = REPO / "assets" / "speccheck_criteria_overrides.csv"


def read_rows(path):
    with open(path, encoding="utf-8", newline="") as handle:
        reader = csv.DictReader(handle)
        missing = [col for col in HEADER if col not in (reader.fieldnames or [])]
        if missing:
            sys.exit(f"error: {path} is missing column(s): {', '.join(missing)}")
        return [{col: (row.get(col) or "").strip() for col in HEADER} for row in reader]


def bundled_criteria():
    try:
        from speccheck.config import get_default_criteria_path
    except ImportError:
        sys.exit("error: speccheck is not installed; pass --base or `pip install speccheck-qc`")
    return get_default_criteria_path()


def types(assembly_type):
    return {"short", "long"} if assembly_type == "all" else {assembly_type}


def merge(base, overrides):
    """Return (rows, replaced, dropped, added) - the merged rows plus counts."""
    keys = {tuple(row[col] for col in KEY) for row in overrides}
    matched = set()
    kept = []
    for row in base:
        species, metric = row["species"], (row["software"], row["field"])
        same_metric = [key for key in keys if key[2:] == metric]
        # The overrides' own rows for a species come before theirs for `all`
        covering = [key for key in same_metric if key[0] == species]
        for_all = [key for key in same_metric if key[0] == "all" and species != "all"]
        remaining = types(row["assembly_type"])
        for key in covering + for_all:
            covered = remaining & types(key[1])
            if covered:
                matched.add(key)
                remaining = remaining - covered
        if remaining == types(row["assembly_type"]):
            kept.append(row)
        elif remaining:
            kept.append(dict(row, assembly_type=remaining.pop()))

    additions, dropped = [], 0
    for row in overrides:
        key = tuple(row[col] for col in KEY)
        if row["operator"] == "drop":
            if key not in matched:
                sys.exit("error: 'drop' override matches no base row (typo?): " + ", ".join(key))
            dropped += 1
            continue
        row = dict(row, source=row["source"] or DEFAULT_SOURCE)
        additions.append(row)
    return kept + additions, len(matched), dropped, len(additions)


def read_species(path):
    """speccheck's name for each species -> its row"""
    with open(path, encoding="utf-8", newline="") as handle:
        return {row["speccheck_name"]: row for row in csv.DictReader(handle)}


def add_taxids(rows, species):
    """The rows with species_taxid (`all` for `all`) and NCBI's names, without the species
    that have no taxid."""
    missing = sorted({row["species"] for row in rows} - set(species) - {"all"})
    if missing:
        sys.exit(f"error: add the NCBI taxid of these to {DEFAULT_SPECIES.name}: {', '.join(missing)}")
    known = {"all": {"species_taxid": "all", "taxon_name": "all"}} | species
    return [
        row | {"species_taxid": known[row["species"]]["species_taxid"], "species": known[row["species"]]["taxon_name"]}
        for row in rows
        if known[row["species"]]["species_taxid"]
    ]


def render(rows):
    import io

    out = io.StringIO()
    writer = csv.DictWriter(out, fieldnames=OUTPUT_HEADER, lineterminator="\n")
    writer.writeheader()
    writer.writerows(rows)
    return out.getvalue()


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--base", help="speccheck criteria CSV (default: the installed speccheck's bundled file)")
    ap.add_argument("--overrides", default=str(DEFAULT_OVERRIDES))
    ap.add_argument("--species", default=str(DEFAULT_SPECIES), help="the NCBI taxid of each of speccheck's species")
    ap.add_argument("-o", "--output", default=str(DEFAULT_OUT))
    ap.add_argument("--check", action="store_true", help="don't write; exit 1 if --output differs from the merge")
    args = ap.parse_args()

    base = read_rows(args.base or bundled_criteria())
    overrides = read_rows(args.overrides)
    rows, replaced, dropped, added = merge(base, overrides)
    rows = add_taxids(rows, read_species(args.species))
    text = render(rows)

    print(
        f"{len(base)} base rows, {len(overrides)} override rows: {replaced} metric(s) replaced, "
        f"{dropped} dropped, {added} row(s) added -> {len(rows)} rows",
        file=sys.stderr,
    )
    out = Path(args.output)
    if args.check:
        if not out.exists() or out.read_text(encoding="utf-8") != text:
            sys.exit(f"{out} is out of date: re-run bin/build_speccheck_criteria.py")
        return
    out.write_text(text, encoding="utf-8")


if __name__ == "__main__":
    main()
