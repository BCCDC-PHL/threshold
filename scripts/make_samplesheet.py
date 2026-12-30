#!/usr/bin/env python3
"""
Write the pipeline's --input samplesheet for a whole sequencing run, from the
run's output directory.

  make_samplesheet.py RUN_DIR --sample-types sample_types.csv -o samplesheet.csv

--sample-types says what each project sequences (one row per project):
  project_id,sample_type
  cpo_production,isolate
  covid-19_production,amplicon_tiling
  some_other_project,skip
`skip` leaves a project's samples out. Every project on the run must be listed,
unless --default-sample-type gives the type to use for the others. With `unknown`,
nothing is assumed about them. Characters that the pipeline doesn't accept in a
project ID are replaced with '-'.

--project-translations replaces old project IDs (one row per old ID; any other
columns are ignored). --sample-types is then looked up by the translated ID:
  samplesheet_project_id,translated_project_id
  1234,cpo_production

--control-patterns says which samples are controls, by their sample ID:
  project_id,pattern,control,expected_taxid
  cpo_production,NTC-\\d+,negative,
  cpo_production,ATCC.*,positive,562
A project can have several rows. `pattern` is a Python regular expression that has to
match the whole sample ID, as it is on the run's own sample sheet. `expected_taxid` is
optional, and only for positive controls that aren't what the project's samples are
expected to be. Projects are looked up by the translated ID.

What it reads (always the latest demultiplexing, and the SampleSheet used for it):
  NextSeq     Analysis/<N>/Data/fastq             Analysis/<N>/Data/SampleSheet*.csv
  MiSeq i100  Analysis/<N>/Data/BCLConvert/fastq  Analysis/<N>/inputs/SampleSheet*.csv
  nanopore    fastq_pass_combined, else fastq_pass  sample_sheet*.csv
Illumina samples and projects come from Sample_ID and ProjectName in
[Cloud_Data]. A nanopore `alias` is <sample>_<project>, split at the first
underscore.

Every sample is tagged with the run's directory name, and nanopore controls with
their `type` (negative_control, positive_control), which is also used for the
`control` column if no pattern matches. A sample in several FASTQ
files (lanes, nanopore chunks) gets one row per file or pair, which the pipeline
joins. Samples without FASTQ files can't be included and are reported.
"""

import argparse
import collections
import csv
import glob
import os
import re
import sys

SAMPLE_TYPES = ("isolate", "metagenomic", "amplicon_16s", "amplicon_tiling", "amplicon_targeted", "unknown")
SKIP = "skip"
FIELDS = ["sample", "fastq_1", "fastq_2", "platform", "sample_type", "project_id", "tags", "control", "expected_taxid"]
CONTROLS = ("positive", "negative")
ILLUMINA_FASTQ = re.compile(r"(?P<sample>.+)_S\d+(?:_L(?P<lane>\d{3}))?_(?P<read>R[12])_(?P<chunk>\d{3})\.fastq\.gz")

# One sample as the run describes it; fastqs is a list of (read 1, read 2 or ""). control is
# "positive", "negative" or "", and expected_taxid only has a value for some positive controls.
Sample = collections.namedtuple("Sample", "name project fastqs tags control expected_taxid", defaults=("", ""))


def warn(message):
    print(f"warning: {message}", file=sys.stderr)


def fail(message):
    sys.exit(f"error: {message}")


def only_file(directory, pattern, exact=None, ignore=None):
    """The file `exact`, else the only one matching `pattern`, else None."""
    if exact and os.path.isfile(os.path.join(directory, exact)):
        return os.path.join(directory, exact)
    found = [p for p in sorted(glob.glob(os.path.join(glob.escape(directory), pattern))) if not (ignore and re.search(ignore, p))]
    if len(found) > 1:
        fail(f"several files match {pattern} in {directory}: choose one with --samplesheet")
    return found[0] if found else None


# ---------------------------------------------------------------- Illumina


def latest_analysis(run_dir):
    numbers = [int(n) for n in os.listdir(os.path.join(run_dir, "Analysis")) if n.isdigit()]
    if not numbers:
        fail(f"{run_dir}/Analysis has no numbered directory: has the run been demultiplexed?")
    return os.path.join(run_dir, "Analysis", str(max(numbers)))


def read_section(path, section):
    """A [section] of an Illumina SampleSheet as dicts; column names in lower case without spaces or underscores."""
    rows, inside = [], False
    with open(path, encoding="utf-8-sig", newline="") as fh:
        for row in csv.reader(fh):
            row = [value.strip() for value in row]
            if not any(row):
                continue
            if row[0].startswith("["):
                inside = row[0].strip("[]").lower() == section.lower()
            elif inside:
                rows.append(row)
    if not rows:
        return []
    header = [re.sub(r"[\s_]", "", name).lower() for name in rows[0]]
    return [dict(zip(header, row + [""] * (len(header) - len(row)))) for row in rows[1:]]


def fastq_name(sample):
    """The sample ID as it may appear in FASTQ file names, where special characters become '-'."""
    return re.sub("-+", "-", re.sub(r"[_ \\`*{}\[\]()>#!$^]", "-", sample.strip()))


def illumina_samples(run_dir, samplesheet):
    analysis = latest_analysis(run_dir)
    locations = [os.path.join(analysis, "Data", *sub) for sub in (("BCLConvert", "fastq"), ("fastq",))]
    fastq_dir = next((d for d in locations if os.path.isdir(d)), None)
    if not fastq_dir:
        fail(f"no FASTQ directory in the latest analysis (looked for {' and '.join(locations)}): is it still running?")
    if not samplesheet:
        for sub in ("inputs", "Data"):
            samplesheet = samplesheet or only_file(os.path.join(analysis, sub), "SampleSheet*.csv", exact="SampleSheet.csv")
    if not samplesheet:
        fail(f"no SampleSheet in {analysis}/inputs or {analysis}/Data: give one with --samplesheet")

    projects = {}
    for row in read_section(samplesheet, "Cloud_Data"):
        if "sampleid" not in row or "projectname" not in row:
            fail(f"{samplesheet}: [Cloud_Data] needs Sample_ID and ProjectName columns")
        sample, project = row["sampleid"], row["projectname"]
        if sample and projects.setdefault(sample, project) != project:
            fail(f"{samplesheet}: sample {sample} is in two projects ({projects[sample]} and {project})")
    if not projects:
        fail(f"{samplesheet}: no samples in [Cloud_Data]")
    for row in read_section(samplesheet, "BCLConvert_Data"):
        if row.get("sampleid"):  # demultiplexed but in no project: reported with the projects that aren't listed
            projects.setdefault(row["sampleid"], "")

    files = collections.defaultdict(dict)  # name in the file -> {(lane, chunk): {R1: path, R2: path}}
    for directory, _, names in os.walk(fastq_dir):
        for name in names:
            match = ILLUMINA_FASTQ.fullmatch(name)
            if match:
                part = files[match["sample"]].setdefault((directory, match["lane"] or "", match["chunk"]), {})
                part[match["read"]] = os.path.join(directory, name)
    samples, used = [], {"Undetermined"}
    for sample, project in projects.items():
        name = sample if sample in files else fastq_name(sample)
        if name in used:
            fail(f"{samplesheet}: two samples have the same FASTQ files ({name}_S*)")
        parts = [files[name][key] for key in sorted(files.get(name, ()))]
        if parts:
            used.add(name)
        for part in parts:
            if "R1" not in part:
                fail(f"{part['R2']} has no R1 file")
        samples.append(Sample(sample, project, [(p["R1"], p.get("R2", "")) for p in parts], []))
    return samples, samplesheet, fastq_dir, sorted(set(files) - used)


# ---------------------------------------------------------------- nanopore


def nanopore_samples(run_dir, samplesheet):
    if not samplesheet:
        # <date>_<time>_<position>_<flow cell>_<hash> has sample_sheet_<flow cell>_<date>_<time>_<hash>.csv
        parts = os.path.basename(run_dir).split("_")
        exact = f"sample_sheet_{'_'.join([parts[-2], parts[0], parts[1], parts[-1]])}.csv" if len(parts) >= 5 else None
        samplesheet = only_file(run_dir, "sample_sheet*.csv", exact=exact, ignore=r"_part_\d+\.csv$")
    if not samplesheet:
        fail(f"no sample_sheet*.csv in {run_dir}: give one with --samplesheet")
    combined, separate = os.path.join(run_dir, "fastq_pass_combined"), os.path.join(run_dir, "fastq_pass")
    # The combined files are only complete once this marker is written.
    use_combined = os.path.isdir(combined) and os.path.isfile(os.path.join(run_dir, "combine_fastq_complete.json"))
    fastq_dir = combined if use_combined else separate
    if not os.path.isdir(fastq_dir):
        fail(f"no finished fastq_pass_combined and no fastq_pass in {run_dir}")

    with open(samplesheet, encoding="utf-8-sig", newline="") as fh:
        rows = [{(k or "").strip(): (v or "").strip() for k, v in r.items() if isinstance(v, str)} for r in csv.DictReader(fh)]
    if not rows or "alias" not in rows[0]:
        fail(f"{samplesheet}: needs an alias column and at least one sample")
    samples, used = [], {"unclassified", "mixed"}
    for row in rows:
        alias, barcode = row.get("alias", ""), row.get("barcode", "")
        if not alias:
            warn(f"{barcode or 'a row'} has no alias, so it is left out")
            continue
        sample, _, project = alias.partition("_")
        if use_combined:
            names = [f"{sample}_{barcode}_RL.fastq.gz"]
            used.add(names[0])
            paths = [p for p in (os.path.join(combined, n) for n in names) if os.path.isfile(p)]
        else:
            # MinKNOW names the directories by alias if there is one, else by barcode.
            name = next((n for n in (alias, barcode) if n and os.path.isdir(os.path.join(separate, n))), None)
            used.add(name)
            # Without barcodes, the run is one sample and its files are not in a subdirectory.
            directory = os.path.join(separate, name) if name else separate if len(rows) == 1 and not barcode else None
            paths = sorted(glob.glob(os.path.join(glob.escape(directory), "*.fastq.gz"))) if directory else []
        tags = [row["type"]] if row.get("type") in ("negative_control", "positive_control") else []
        control = tags[0].removesuffix("_control") if tags else ""
        samples.append(Sample(sample, project, [(p, "") for p in paths], tags, control))
    left = {n for n in os.listdir(fastq_dir) if n.endswith(".fastq.gz") or os.path.isdir(os.path.join(fastq_dir, n))}
    left = {n for n in left if use_combined or not n.endswith(".fastq.gz")}
    return samples, samplesheet, fastq_dir, sorted(left - used)


# ---------------------------------------------------------------- the pipeline's samplesheet


def clean_project(project):
    """The project ID as the pipeline accepts it: it's used as a directory name. People can type anything on a run's
    sample sheet, so other characters become '-'. If nothing is left, there's no project."""
    project = project.strip()
    cleaned = re.sub(r"[^\w.-]+", "-", project, flags=re.ASCII)
    if cleaned != project:
        cleaned = cleaned.strip("-")
    return cleaned if re.match(r"[^.]", cleaned) else cleaned.lstrip(".-")  # not a hidden directory, or a parent one


def load_sample_types(path):
    types = {}
    with open(path, encoding="utf-8-sig", newline="") as fh:
        reader = csv.DictReader(fh)
        if not {"project_id", "sample_type"} <= set(reader.fieldnames or []):
            fail(f"{path}: needs project_id and sample_type columns")
        for row in reader:
            project, kind = clean_project(row["project_id"] or ""), (row["sample_type"] or "").strip()
            if not project and not kind:
                continue
            if kind not in SAMPLE_TYPES + (SKIP,):
                fail(f"{path}: project '{project}': sample_type must be one of {', '.join(SAMPLE_TYPES + (SKIP,))}, not '{kind}'")
            if types.setdefault(project, kind) != kind:
                fail(f"{path}: project '{project}' has two sample types")
    return types


def load_translations(path):
    translations = {}
    with open(path, encoding="utf-8-sig", newline="") as fh:
        reader = csv.DictReader(fh)
        if not {"samplesheet_project_id", "translated_project_id"} <= set(reader.fieldnames or []):
            fail(f"{path}: needs samplesheet_project_id and translated_project_id columns")
        for row in reader:
            old, new = (row["samplesheet_project_id"] or "").strip(), (row["translated_project_id"] or "").strip()
            if old and new and translations.setdefault(old, new) != new:
                fail(f"{path}: project '{old}' has two translations ({translations[old]} and {new})")
    return translations


def load_control_patterns(path):
    """project ID -> list of (compiled pattern, "positive" or "negative", expected taxid or "")."""
    patterns = collections.defaultdict(list)
    with open(path, encoding="utf-8-sig", newline="") as fh:
        reader = csv.DictReader(fh)
        if not {"project_id", "pattern", "control"} <= set(reader.fieldnames or []):
            fail(f"{path}: needs project_id, pattern and control columns")
        for row in reader:
            where = f"{path}, line {reader.line_num}"
            if None in row:
                fail(f"{where}: too many columns. If the pattern has a comma, put double quotes around it")
            project, pattern, control, taxid = ((row.get(column) or "").strip() for column in ("project_id", "pattern", "control", "expected_taxid"))
            project = clean_project(project)
            if not (project or pattern or control or taxid):
                continue
            if not pattern:
                fail(f"{where}: no pattern")
            if control not in CONTROLS:
                fail(f"{where}: control must be one of {', '.join(CONTROLS)}, not '{control}'")
            if taxid and control == "negative":
                fail(f"{where}: a negative control can't have an expected_taxid")
            if taxid and not re.fullmatch(r"[1-9][0-9]*", taxid):
                fail(f"{where}: expected_taxid must be an NCBI taxid (a positive integer), not '{taxid}'")
            try:
                patterns[project].append((re.compile(pattern), control, taxid))
            except re.error as error:
                fail(f"{where}: '{pattern}' isn't a valid regular expression: {error}")
    return patterns


def find_controls(samples, patterns):
    """Set `control` and `expected_taxid` for the samples that match a pattern of their project."""
    found = []
    for s in samples:
        matches = [(control, taxid, pattern.pattern) for pattern, control, taxid in patterns.get(s.project, ()) if pattern.fullmatch(s.name)]
        controls = {control for control, _, _ in matches}
        taxids = {taxid for _, taxid, _ in matches if taxid}
        if len(controls) > 1 or len(taxids) > 1:
            fail(f"sample {s.name} of project '{s.project}' matches several control patterns that disagree: {', '.join(p for _, _, p in matches)}")
        if matches:
            control = controls.pop()
            if s.control and s.control != control:
                warn(f"{s.name} is a {s.control} control on the run's sample sheet, but a {control} one by its pattern, which is used")
            s = s._replace(control=control, expected_taxid=taxids.pop() if taxids else "")
        found.append(s)
    return found


def distinct_names(samples):
    """The same sample name in several projects (usually controls) is several samples: add the project to it."""
    projects = collections.defaultdict(set)
    for s in samples:
        projects[s.name].add(s.project)
    shared = sorted(name for name, found in projects.items() if len(found) > 1)
    if shared:
        warn(f"in several projects, so named <sample>_<project>: {', '.join(shared)}")
    return [s._replace(name=f"{s.name}_{s.project}") if s.name in shared and s.project else s for s in samples]


def merge_repeats(samples):
    """A sample listed twice (several barcodes) is one sample."""
    merged = {}
    for s in samples:
        if s.name in merged:
            warn(f"{s.name} is listed more than once: its reads will be joined")
            first = merged[s.name]
            if first.control != s.control:
                warn(f"{s.name} isn't always the same kind of control: {first.control or s.control} is used")
            s = first._replace(fastqs=first.fastqs + s.fastqs, control=first.control or s.control, tags=sorted(set(first.tags + s.tags)))
        merged[s.name] = s
    return list(merged.values())


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("run_dir", help="top level of the sequencing run's output directory")
    ap.add_argument("--sample-types", required=True, help="CSV of project_id,sample_type")
    ap.add_argument("--default-sample-type", choices=SAMPLE_TYPES, help="sample type for projects that --sample-types doesn't list (default: stop)")
    ap.add_argument("--project-translations", help="CSV of samplesheet_project_id,translated_project_id: project IDs to replace")
    ap.add_argument("--control-patterns", help="CSV of project_id,pattern,control[,expected_taxid]: which samples are controls")
    ap.add_argument("-o", "--output", help="samplesheet to write (default: stdout)")
    ap.add_argument("--samplesheet", help="the run's SampleSheet, if it isn't found or is the wrong one")
    ap.add_argument("--tags", default="", help="more tags for every sample, separated by colons")
    ap.add_argument("--no-run-tag", action="store_true", help="don't tag the samples with the run's directory name")
    ap.add_argument("--force", action="store_true", help="replace the output file if it exists")
    args = ap.parse_args()

    run_dir = os.path.abspath(args.run_dir)
    if not os.path.isdir(run_dir):
        fail(f"{args.run_dir} is not a directory")
    if args.output and os.path.exists(args.output) and not args.force:
        fail(f"{args.output} exists, and may have been edited: use --force to replace it")
    types = load_sample_types(args.sample_types)
    translations = load_translations(args.project_translations) if args.project_translations else {}
    patterns = load_control_patterns(args.control_patterns) if args.control_patterns else {}
    if os.path.isdir(os.path.join(run_dir, "Analysis")):
        platform, reader = "illumina", illumina_samples
    elif os.path.isdir(os.path.join(run_dir, "fastq_pass")) or os.path.isdir(os.path.join(run_dir, "fastq_pass_combined")):
        platform, reader = "nanopore", nanopore_samples
    else:
        fail(f"{run_dir} doesn't look like a NextSeq, MiSeq i100 (Analysis/) or nanopore (fastq_pass/) run")
    samples, samplesheet, fastq_dir, leftover = reader(run_dir, os.path.abspath(args.samplesheet) if args.samplesheet else None)

    translated = collections.Counter(s.project for s in samples if s.project in translations)
    for project, n in sorted(translated.items()):
        print(f"project {project} -> {translations[project]}: {n} sample(s)", file=sys.stderr)
    samples = [s._replace(project=translations.get(s.project, s.project)) for s in samples]

    for project in sorted({s.project for s in samples}):
        if clean_project(project) != project:
            change = f"changed to '{clean_project(project)}'" if clean_project(project) else "left out"
            warn(f"project '{project}' is {change}: project IDs may only contain letters, numbers, _, - and .")
    samples = [s._replace(project=clean_project(s.project)) for s in samples]

    unlisted = collections.Counter(s.project for s in samples if s.project not in types)
    if unlisted and args.default_sample_type:
        names = ", ".join(f"{project or '(no project)'} ({n})" for project, n in sorted(unlisted.items()))
        warn(f"projects that {args.sample_types} doesn't list, treated as {args.default_sample_type}: {names}")
        types.update(dict.fromkeys(unlisted, args.default_sample_type))
    elif unlisted:
        lines = "\n".join(f"  {project or '(no project)'}: {n} sample(s)" for project, n in sorted(unlisted.items()))
        blank = "\n(for samples without a project, add a row with an empty project_id)" if "" in unlisted else ""
        fail(f"projects on this run that {args.sample_types} doesn't list:\n{lines}\nAdd each with its sample type, or `{SKIP}`.{blank}")
    skipped = collections.Counter(s.project for s in samples if types[s.project] == SKIP)
    # Before distinct_names, which changes the IDs of controls that are in several projects
    samples = find_controls([s for s in samples if types[s.project] != SKIP], patterns)
    unmatched = sorted(project for project in {s.project for s in samples} & set(patterns) if not any(s.control for s in samples if s.project == project))
    samples = merge_repeats(distinct_names(samples))

    run_tags = [t for t in args.tags.split(":") if t] + ([] if args.no_run_tag else [os.path.basename(run_dir)])
    problems = [f"tag '{t}' may only contain letters, numbers, _ and -" for t in run_tags if not re.fullmatch(r"[\w-]+", t, re.ASCII)]
    for s in samples:
        if re.search(r"\s", s.name) or "/" in s.name or not s.name:
            problems.append(f"sample name '{s.name}' may not be empty or contain spaces or slashes")
    if problems:
        fail("the pipeline won't accept this:\n  " + "\n  ".join(problems))

    rows = []
    for s in samples:
        for first, second in s.fastqs:
            values = [s.name, first, second, platform, types[s.project], s.project, ":".join(s.tags + run_tags), s.control, s.expected_taxid]
            rows.append(dict(zip(FIELDS, values)))
    if not rows:
        fail("no samples with FASTQ files to write")
    out = open(args.output, "w", newline="") if args.output else sys.stdout
    writer = csv.DictWriter(out, FIELDS, lineterminator="\n")
    writer.writeheader()
    writer.writerows(rows)
    if args.output:
        out.close()

    print(f"SampleSheet: {samplesheet}\nFASTQ files: {fastq_dir}", file=sys.stderr)
    written = [s for s in samples if s.fastqs]
    for (project, kind), n in sorted(collections.Counter((s.project, types[s.project]) for s in written).items()):
        print(f"  {project or '(no project)'} ({kind}): {n} sample(s)", file=sys.stderr)
    for control in CONTROLS:
        names = [s.name for s in written if s.control == control]
        if names:
            print(f"  {control} controls: {', '.join(names)}", file=sys.stderr)
    for project in unmatched:
        print(f"  {project or '(no project)'}: has control patterns, but none of its samples match", file=sys.stderr)
    for project, n in sorted(skipped.items()):
        print(f"  {project or '(no project)'}: {n} sample(s) skipped", file=sys.stderr)
    print(f"wrote {len(written)} samples ({len(rows)} rows)", file=sys.stderr)
    empty = [s.name for s in samples if not s.fastqs]
    if empty:
        warn(f"{len(empty)} sample(s) have no FASTQ files and are NOT in the samplesheet: {', '.join(empty)}")
    if leftover:
        warn(f"{len(leftover)} with FASTQ files but not on the SampleSheet: {', '.join(leftover[:10])}{', ...' if len(leftover) > 10 else ''}")


if __name__ == "__main__":
    main()
