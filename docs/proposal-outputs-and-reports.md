# Proposal (draft): outputs and reports organised around the QC questions

Status: a draft for discussion. Nothing here is built. It needs input from the
projects that consume the outputs.

## Why

The pipeline is organised by tool and stage (fastp, sylph, QUAST,
riker, speccheck). The people reading it ask three questions that cut across
those stages:

1. Is my sample contaminated?
2. How much data does each sample have, and what is the depth of coverage?
3. Is the sequence good quality?

Quality is usually fine (especially Illumina) and is a sanity check, with a
separate run-level check for bad runs. Contamination and depth are subtle, and
answering them clearly and correctly for every library type is a main goal. The
ingredients exist today; they are not yet presented as answers.

## What "contamination" and "depth" already mean here

These are the subtleties the reports have to be honest about.

**Contamination is several different things, seen by different tools:**

| Kind                                      | Seen by                                         | Blind spot                                                  |
| ----------------------------------------- | ----------------------------------------------- | ----------------------------------------------------------- |
| Another species in the reads              | sylph (and kraken2): species check, speccheck   | only what is in the database; `unknown` share               |
| Wrong species altogether (swap, mislabel) | species check vs `expected_taxid`               | species groups hide swaps within a group (E. coli/Shigella) |
| Host reads                                | dehosting stats (`dehost_percent_host`)         | gone before species ID, so invisible downstream             |
| Contamination in the assembly             | CheckM2 contamination, BUSCO duplication, QUAST | needs an assembly; isolates only                            |
| Another strain of the same species        | nothing at species level                        | not detected today                                          |
| Cross-sample carry-over / index hopping   | nothing                                         | not detected today; negative controls are the way in        |

**Depth is not one number:**

- Alignment depth is against a reference that is usually a species
  representative, not the sample's own strain, so plasmids and accessory genes do
  not map.
- Mean, median, fraction at 1x/10x and evenness say different things.
- Short and long reads need different thresholds.
- It should count reads of the target organism, not reads of a contaminant, so
  depth and contamination are linked.
- Amplicon and metagenomic libraries need different definitions altogether.

## Proposal

### 1. Answer-first summary

Add a small "verdict" block per sample (in `sample_summary.csv`, the MultiQC top
table and the per-project reports), one column group per question, each with a
status (PASS / WARN / FAIL / NA) and the evidence behind it:

- **Contamination:** worst of species check, sylph (top abundance, number of
  genomes), host fraction, and CheckM2 contamination, listing which signals
  fired. Signals that cannot be measured for a library type are `NA`, not PASS.
- **Depth:** the depth and read type, the threshold used and where it came from
  (project override), and the reference it was measured against.
- **Quality:** read quality, assembly sanity, and the run-level check.

This is a presentation layer over what exists. It adds no new tools.

### 2. Depth as a ladder of estimates

Depth is several measurements, each cleaned up further than the last. Report
them side by side and say which one a threshold applies to.

1. **Naïve raw depth:** sequenced bases ÷ target size. Simple, dependable, and
   always available; the number people want first.
2. **Naïve clean depth:** the same after trimming and dehosting.
3. **Target-corrected depth:** clean depth × the target organism's share of the
   reads. This is what the existing QC site does with kraken2/bracken. Sylph with
   `--estimate-unknown` already gives a comparable read share.
4. **Aligned depth:** mean and median from the alignment (riker), against the
   reference.

The abundance estimate works better for some organisms and library types than
others, so which source feeds rung 3 (sylph, kraken2, or none) and which rung a
project's thresholds apply to are per-project settings, like the speccheck
overrides. Customising depth then means choosing between well-defined numbers,
not changing one hidden calculation.

**The denominator needs a stated rule.** For isolates: the samplesheet
`genome_size`, else the reference length, else the assembly length. For
amplicons: a target size (a samplesheet column or a BED of regions). The report
says which was used.

**Breadth and outliers**

- Low end: "percent of the target covered below 10x" is one minus riker's
  fraction at 10x, which we already collect. Report it, and the same for 1x.
- High end: the mean-to-median ratio is a cheap proxy for a few regions (plasmids,
  rRNA operons, multicopy genes) soaking up reads. A fraction of the target above
  N× the median would need the per-base depth histogram; check what riker emits
  before committing to it.

**Duplication**

- Illumina: fastp already reports a duplication rate. Alignment-based duplicate
  marking is more accurate but is an extra step.
- It matters most for low-input libraries and amplicons, where it is the gap
  between raw and unique depth. High duplication on a deep isolate run is often
  expected.
- Long reads: it means something different and is less useful, so treat it as
  Illumina-first.

### 3. Tables parsed by header

Every published table is read and written by header name. Order never matters;
adding a column never breaks a consumer; consumers read only the columns they
need and ignore the rest; producers emit a fixed, documented header. First step:
replace the positional reads of the species-check TSV (`cols[2]`, `cols[6]`,
`cols[24]` in `species_check_table.nf`, `speccheck.nf`, `assembly.nf`, and the
summary builders) with a header-keyed lookup, plus a test that reordering columns
and adding an unknown one changes nothing.

### 4. Output layout for loaders

- A machine-readable manifest at the outdir root: every published file with
  sample, stage, file type and a schema version.
- A long-form `metrics_long.tsv` (`sample, metric, value, status, source`)
  beside the wide `sample_summary.csv`, which suits people but not databases.
- Stable, documented names and column sets for anything a loader depends on,
  with a schema version.
- Keep `by_sample/`, `by_project/` and the like for people; consider a
  `data/` directory for machine-facing tables.

### 5. MultiQC

- **Run level:** `--multiqc_config` with module order, hidden sections and a
  custom-content table of the verdict block first.
- **Default project level:** a shipped config that is a subset of the run one,
  trimmed to what a project lead needs.
- **Custom project level:** `--project_multiqc_configs` (project to config file),
  merged over the default, shaped like `--project_speccheck_overrides`.

## Open questions

- Who consumes the outputs and in what form (dashboard, database, both)?
- Which 5 to 10 numbers do project leads look at first?
- Keep old paths for a release, or break cleanly?
- What should `sample_role` (positive/negative control) do? Negative controls are
  the natural way to calibrate cross-sample contamination.
- Per-project definitions of depth and contamination thresholds, by library type.
- Which rung of the depth ladder does each project's threshold apply to, and
  which abundance source (sylph, kraken2, none) feeds the target-corrected depth?
- Where does an amplicon's target size come from (samplesheet column or BED)?
- Is a high-coverage metric wanted, and in what form?

## Order of work

1. Header-keyed parsing (small, self-contained, no output change).
2. Naïve depth (raw and clean) and duplication rate: cheap, no new tools.
3. Verdict block in `sample_summary.csv`.
4. Target-corrected depth and breadth metrics, with per-project settings.
5. Manifest and long-form table.
6. MultiQC run, default project and custom project configs.
7. Layout changes, once the consumers have been consulted.
