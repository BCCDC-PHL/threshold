#!/usr/bin/env python3
"""
Tally how often each species-ID tool (sylph, kraken2) matched the expected
taxa, per platform - to see which tool to trust for which kind of data.

Reads one or more sample_summary.csv files (e.g. from several runs) and counts,
for every group (default: platform), the samples that have something to be
checked against (an expected_taxid of their own or from their project) and, for
each tool, how many came out as match, mixed, mismatch or no call. It also counts the
sylph/kraken2 relationship (species_check_concordance: agree_match,
agree_mixed, agree_mismatch, disagree, sylph_only, kraken2_only, no_call).

The expected taxa are the ground truth here, so the tallies are only as good as
those labels - and a taxid above species rank (a genus, a family) makes `match`
a weaker statement. Samples seen in several files are counted once per file.

Usage:
  tally_species_calls.py run1/summary/sample_summary.csv run2/summary/sample_summary.csv
  tally_species_calls.py --by project_id --sample-type isolate sample_summary.csv
"""

import argparse
import csv
import sys
from collections import Counter, defaultdict

# Each tool's verdict column: the current name first, then the name in summaries
# written before the columns were renamed (#54), so older runs can be tallied
# together with new ones.
TOOLS = {
    "sylph": ["sylph_verdict", "species_check"],
    "kraken2": ["kraken2_verdict", "species_check_kraken2_verdict"],
}
CONCORDANCE = ["agree_match", "agree_mixed", "agree_mismatch", "disagree", "sylph_only", "kraken2_only", "no_call"]
UNLABELLED = ("not_checked", "NA", "")


def load_summary(path):
    """Rows of a sample_summary.csv, each tool's verdict under its current name.
    Exits if a verdict column is missing: read as NA, it would look like a run
    with nothing to score."""
    with open(path, newline="") as fh:
        reader = csv.DictReader(fh)
        header = reader.fieldnames or []
        rows = list(reader)
    for tool, names in TOOLS.items():
        found = next((name for name in names if name in header), None)
        if found is None:
            sys.exit(f"error: {path} has no {tool} verdict column (looked for: {', '.join(names)})")
        for row in rows:
            row[names[0]] = row[found]
    return rows


def labelled(row):
    """A sample can be scored if either tool had expected taxa to check against."""
    return any((row[names[0]] or "NA") not in UNLABELLED for names in TOOLS.values())


def tally(rows, by):
    per_tool = defaultdict(Counter)      # (group, tool) -> verdict counts
    per_conc = defaultdict(Counter)      # group -> concordance counts
    n = Counter()
    for row in rows:
        group = row.get(by) or "NA"
        n[group] += 1
        for tool, names in TOOLS.items():
            per_tool[(group, tool)][row[names[0]] or "NA"] += 1
        per_conc[group][row.get("species_check_concordance", "NA") or "NA"] += 1
    return n, per_tool, per_conc


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("summaries", nargs="+", help="sample_summary.csv file(s)")
    ap.add_argument("--by", default="platform", help="column to group by (default: platform; e.g. project_id)")
    ap.add_argument("--sample-type", default=None, help="only samples of this sample_type (e.g. isolate)")
    args = ap.parse_args()

    rows = []
    for path in args.summaries:
        rows.extend(load_summary(path))
    if args.sample_type:
        rows = [r for r in rows if r.get("sample_type") == args.sample_type]
    scored = [r for r in rows if labelled(r)]
    print(f"# {len(rows)} samples, {len(scored)} with expected taxa to check against", file=sys.stderr)

    n, per_tool, per_conc = tally(scored, args.by)
    out = csv.writer(sys.stdout, delimiter="\t", lineterminator="\n")

    # match_rate is over the samples the tool ran on; not_run (verdict NA)
    # means the tool did not run for the sample (e.g. no kraken2 database).
    out.writerow([args.by, "tool", "n", "match", "mixed", "mismatch", "no_call", "not_run", "match_rate"])
    for group in sorted(n):
        for tool in TOOLS:
            c = per_tool[(group, tool)]
            match, mixed, mismatch, not_run = c["match"], c["mixed"], c["mismatch"], c["NA"]
            no_call = n[group] - match - mixed - mismatch - not_run
            ran = n[group] - not_run
            rate = f"{match / ran:.3f}" if ran else "NA"
            out.writerow([group, tool, n[group], match, mixed, mismatch, no_call, not_run, rate])

    out.writerow([])
    out.writerow([args.by, "n"] + CONCORDANCE + ["NA"])
    for group in sorted(n):
        c = per_conc[group]
        out.writerow([group, n[group]] + [c[k] for k in CONCORDANCE] + [c["NA"]])


if __name__ == "__main__":
    main()
