# BCCDC-PHL/threshold: QC rules

Every rule that the pipeline uses to judge a sample, and where to change it. There are two results for each sample: the [species check](#species-check) and [assembly QC](#assembly-qc).

This page describes the default settings. All of the cutoffs can be changed: see [Using your own cutoffs](#using-your-own-cutoffs).

## Species check

Is the sample what it was expected to be? What's expected is the sample's `expected_taxid` in the samplesheet, or else its project's in `--project_expected_taxids`. The result is `species_verdict` in `sample_summary.csv`.

One tool decides for each sample. By default it depends on the sample type:

| Sample type         | Decided by           |
| ------------------- | -------------------- |
| `amplicon_targeted` | kraken2, and Bracken |
| `amplicon_16s`      | Nothing: not checked |
| Any other           | sylph                |

`--project_species_id_methods` changes it for a project. The same rules apply whichever tool it is:

| Rule                                                                                                            | Default | Change it with                                           |
| --------------------------------------------------------------------------------------------------------------- | ------- | -------------------------------------------------------- |
| **match:** at least this percentage of the reads that the tool _identified_ are in the expected taxa            | 70%     | `--sylph_min_expected_pct`, `--kraken2_min_expected_pct` |
| **mixed:** fewer are, but the most abundant species is an expected one                                          |         |                                                          |
| **mismatch:** fewer are, and the most abundant species isn't an expected one                                    |         |                                                          |
| **low_classified:** kraken2 identified less than this percentage of _all_ reads, so it can't say (kraken2 only) | 50%     | `--kraken2_min_classified_pct`                           |

**Metagenomic samples** only need to contain an expected taxon. For sylph, any hit is enough. For kraken2, it needs at least 1% of the identified reads (`--kraken2_min_metagenomic_pct`).

These cutoffs apply to the whole run. A project can't have its own.

The other verdicts mean that there was nothing to judge: `not_checked`, `no_hit` and `unresolved`. See [Usage](usage.md#the-kraken2-verdict) for the details, including when Bracken's estimates are used.

## Assembly QC

Is the assembly good enough for its species? [speccheck](https://github.com/happykhan/speccheck) decides. The result is `speccheck_overall_qc` in `sample_summary.csv`: the worst result of all of the checks, so one FAIL is enough to fail the sample.

It's only done for isolates that have an assembly, and whose species is a `match`, `mixed` or `not_checked`. Otherwise it isn't known which species' cutoffs to use.

### The same for every species

| Check          | Measured by | Warns     | Fails     | Notes                                                                             |
| -------------- | ----------- | --------- | --------- | --------------------------------------------------------------------------------- |
| Species Reads  | sylph       | under 85% | never     | The most abundant species' percentage of _all_ reads, including unidentified ones |
| Q30            | fastp       | under 80% | under 70% | Illumina only, after trimming and removing host reads                             |
| BUSCO Complete | BUSCO       | under 98% | under 95% | Only with `--busco_db`                                                            |
| BUSCO Missing  | BUSCO       | over 2%   | over 5%   | Only with `--busco_db`                                                            |

### Different for each species

There are cutoffs for 317 species. They're in [`assets/speccheck_criteria.csv`](../assets/speccheck_criteria.csv), and its `source` column says where each one is from. Most are from [QualiBact](https://qualibact.org).

| Check            | Measured by | Notes                                                       |
| ---------------- | ----------- | ----------------------------------------------------------- |
| Species          | sylph       | The most abundant species is the one whose cutoffs are used |
| Genomes Found    | sylph       | Exactly 1, for all of these species                         |
| Genome Size      | QUAST       | Too small or too large                                      |
| GC               | QUAST       | Too low or too high                                         |
| Contigs          | QUAST       | Illumina only                                               |
| N50              | QUAST       | Illumina only: see below for Nanopore                       |
| Completeness     | CheckM2     |                                                             |
| Contamination    | CheckM2     |                                                             |
| Coding Sequences | CheckM2     | Too few or too many                                         |
| Ns per 100 kbp   | QUAST       | 77 species                                                  |

CheckM2's checks need `--checkm2_db`. It measures the genome size, GC, contigs and N50 as well, but only QUAST's are checked.

The cutoffs for contigs and N50 are for short reads. For Nanopore, contigs aren't checked, and N50 fails under 2,000 bp, whatever the species.

A species that isn't in the file gets the checks in the first table, and very loose limits that catch an assembly that has clearly gone wrong: its N50, genome size and, for Illumina, the number of contigs. So a PASS means much less for those.

### What isn't checked

- **Depth of coverage.** It's measured, but there's no default cutoff, because what's needed depends on the project.
- **The number of contigs in Nanopore assemblies.** The published cutoffs are for short reads.
- **Anything that wasn't measured**, because its database wasn't given or its step failed. The check is left out, and doesn't count against the sample.

## Species check or Species Reads?

Both look at the share of reads from the right species, for different reasons:

|                    | Species check                            | Species Reads, in assembly QC                               |
| ------------------ | ---------------------------------------- | ----------------------------------------------------------- |
| Tells you          | Whether it's the right species, or mixed | Whether many reads are from something else, or unidentified |
| Which reads count  | Those in any expected taxon              | Those in the most abundant species                          |
| As a percentage of | The reads that were identified           | All reads                                                   |

So a sample can be a match and still get a warning in assembly QC. For example, 66% of its reads are the expected species, 4% are another one, and 30% weren't identified. 66 of the 70% that were identified is 94%, which is a match, but only 66% of all reads are that species.

## Which rules were used

The results record the cutoffs, so they can be explained later:

- `sample_summary.csv` has the species check's, in the columns that contain `_min_`.
- `summary/stage_tables/speccheck_checks.tsv` has every assembly QC check, with its value, cutoffs, source and result.
- `by_project/<project>/speccheck/speccheck_criteria.csv` has all of the criteria for a project that has its own.

## Using your own cutoffs

| To change                    | Use                                                                                             |
| ---------------------------- | ----------------------------------------------------------------------------------------------- |
| The species check            | The parameters above, in your `-params-file`                                                    |
| Assembly QC, for one project | `--project_speccheck_overrides`                                                                 |
| Assembly QC, for everything  | `--speccheck_criteria`, with a complete criteria file of your own                               |
| A depth requirement          | Either of those, with rows for `DepthParser.short` (Illumina) and `DepthParser.long` (Nanopore) |

[speccheck criteria](usage.md#speccheck-criteria) describes the format of these files. Give each row a `source`, to say who decided on the cutoff or where it's from. It's recorded with the result.

In a project's overrides, a row for `all` species replaces the cutoffs that species have of their own for that metric. To treat one species differently, add a row for it as well.
