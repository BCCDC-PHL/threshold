# BCCDC-PHL/threshold: Output

Everything is published under `--outdir`, laid out by what you want to ask:

```
<outdir>/
  summary/             all-samples results: start here
  by_sample/<id>/      everything for one sample, by stage
  by_project/<id>/     per-project reports (and by_tag/, by_sample_type/, by_platform/)
  run_info/            how the run went: Nextflow reports and provenance
  ro-crate-metadata.json   the archival provenance record (RO-Crate), with the
                           pipeline files it copies: README.md, main.nf,
                           nextflow.config, nextflow_schema.json, samplesheet.csv
```

Publishing is an allowlist (`conf/modules.config`): a process publishes only if
it has a rule there, so intermediates such as the alignment BAMs stay in the
work directory. File names inside `by_sample/<id>/` keep the sample id, so they
stay identifiable if you move them.

## `summary/`

- `sample_summary.csv` - one row per sample, with the key results of every
  stage (read QC, dehosting, species check, assembly QC, alignment QC,
  speccheck). The best single file to open first.
- `multiqc/` - the all-samples [MultiQC](http://multiqc.info/) report
  (`multiqc_report.html`, `multiqc_data/`, `multiqc_plots/`). See
  [what the reports show](#multiqc-reports).
- `speccheck/` - speccheck's `report.csv`, `report.full.csv` and `report.html`:
  each assembled isolate against the QC criteria for its species.
- `failed_tasks.tsv` - the tasks that failed and were skipped: process, tag
  (the sample), exit status, attempts, work directory and the end of what it
  printed. Header only when nothing failed. See
  [failures](usage.md#failures-dont-stop-the-run).
- `failed_task_logs/` - what each of those tasks printed, as
  `<process>.<tag>.log`. Only if there are any.
- `stage_tables/` - the per-stage tables behind `sample_summary.csv`, one row
  per sample: `dehost_summary.tsv`, `depth_summary.tsv`, `species_check_summary.tsv`,
  `assembly_summary.tsv` (isolates) and `alignment_summary.tsv` (isolates with
  a reference). A table only exists if its stage produced rows. There's also
  `speccheck_checks.tsv`, with a row for each check that
  [speccheck made](#speccheck-speccheck_checkstsv).

## `by_sample/<id>/`

Only the stages that ran for the sample are present.

| Directory             | Contents                                                                                                                                                                                 |
| --------------------- | ---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------- |
| `reads_qc/fastp/`     | fastp reports (Illumina), HTML and JSON: `<id>.fastp.html` compares the reads before and after trimming, `<id>_final.fastp.html` is on the final reads                                   |
| `reads_qc/fastplong/` | fastplong reports (Nanopore), the same two                                                                                                                                               |
| `dehost/`             | `<id>.dehost.stats.tsv`; the reads themselves only on request (`--publish_dehosted_reads`, or the samplesheet column)                                                                    |
| `depth/`              | `<id>.naive_depth.tsv`: raw and clean bases, target size and where it came from, naive raw and clean depth, duplication rate                                                             |
| `species_id/`         | `<id>.species_check.tsv`, the verdict against the samplesheet (header + one row: read it by column name); `<id>.sylph_pooled.tsv`, the profile speccheck reads                           |
| `species_id/sylph/`   | the sylph profile                                                                                                                                                                        |
| `species_id/kraken2/` | kraken2 reports, one per database, when `--kraken2_db` is set                                                                                                                            |
| `species_id/bracken/` | Bracken results, one pair per kraken2 database that has Bracken files (Illumina): `<id>.<db>.bracken.tsv`, the species table, and `<id>.<db>.bracken.report.txt`, a kraken2-style report |
| `assembly/`           | `<id>.contigs.fa` (and `<id>.contigs.reoriented.fa` for Nanopore when dnaapler succeeded), `<id>.genome_size.txt`                                                                        |
| `assembly/quast/`     | the full QUAST report                                                                                                                                                                    |
| `assembly/checkm2/`   | CheckM2 output, with `--checkm2_db`                                                                                                                                                      |
| `assembly/busco/`     | BUSCO short summaries, with `--busco_db`                                                                                                                                                 |
| `alignment/`          | riker metrics (coverage, alignment, GC bias, insert size for paired Illumina) for isolates with a reference                                                                              |
| `speccheck/`          | `<id>.speccheck.csv`, the sample's speccheck result                                                                                                                                      |

## `by_<field>/<value>/`

For each field in `--multiqc_group_by` (default `project_id`), each value gets a
MultiQC report, a `sample_summary.csv` filtered to its samples, and speccheck's
report over just those samples (`speccheck/`: `report.csv`, `report.full.csv`,
`report.html`, only for groups with at least one speccheck result):

```
by_project/<project_id>/    project_id-<value>_multiqc_report.html, sample_summary.csv, speccheck/
by_tag/<tag>/               likewise; each tag of a sample is its own group
by_sample_type/<type>/      likewise
by_platform/<platform>/     likewise
```

These hold reports only. The sample data stays in `by_sample/`, so nothing is
duplicated; a group's `sample_summary.csv` lists which samples to look at.

### MultiQC reports

The Bracken, kraken2 and BUSCO bar graphs open on percentages; the button above each one switches to counts. fastp's opens on counts, to show which samples have a lot of data and which have little.

Every tool uses the sample ID as the name, so General Statistics has one row per
sample. The figures are:

- **fastp / fastplong:** from the trimming step. The quality, GC and N plots have
  buttons for before and after trimming. The effect of dehosting isn't in the
  report: see `dehost_summary.tsv` and `sample_summary.csv`.
- **Bracken, Kraken2:** one section each per database.
- **QUAST, CheckM2, BUSCO:** assembled isolates.

The final fastp / fastplong pass, on the trimmed and dehosted reads, is published
in `by_sample/<id>/reads_qc/` but isn't in any MultiQC report.

`--multiqc_config` is applied on top of the pipeline's own config
(`assets/multiqc_config.yml`, plus `assets/multiqc_config_run.yml` for the
all-samples report), so it only needs the settings to change.

## `run_info/`

- `pipeline_info/` - Nextflow's execution report, timeline, trace and DAG,
  `params_<timestamp>.json`, `sample_manifest.tsv` (the samples as the pipeline
  read them), and `threshold_software_mqc_versions.yml` (tool versions).
- `provenance/` - [BCCDC-PHL pipeline provenance](https://github.com/BCCDC-PHL/pipeline-provenance-schema):
  one `<sample>_provenance.yml` per sample plus `run_provenance.yml`.

## The RO-Crate (`ro-crate-metadata.json`)

A [Workflow Run RO-Crate](https://www.researchobject.org/workflow-run-crate/)
written by nf-prov: the run, its inputs, parameters, tools and the published
output files, in a standard form meant to outlive the pipeline. It is verbose
on purpose. Day to day, use `run_info/provenance/` (BCCDC-PHL's own format, one
record per sample with the sha256 of each input and output); the crate is the
archival counterpart.

It sits at the outdir root, with copies of the pipeline's `README.md`,
`main.nf`, `nextflow.config`, `nextflow_schema.json` and the samplesheet beside
it, so it is self-contained. nf-prov only records files inside the crate's
directory and copies those files into it, so the crate cannot be tucked into a
subdirectory without losing the outputs: in a comparable run the crate listed 77
files at the root but only 21 from `run_info/`.

## Column dictionary

Every table the pipeline publishes, and what each column means. All of them are
read by column name, never by position, so order is not a contract and a new
column breaks nobody.

- [Naming](#naming)
- [`sample_summary.csv`](#sample_summarycsv)
- [`sample_manifest.tsv`](#sample_manifesttsv)
- [Dehosting](#dehosting-dehost_summarytsv)
- [Species check](#species-check-species_check_summarytsv)
- [Assembly](#assembly-assembly_summarytsv)
- [Naive depth](#naive-depth-depth_summarytsv)
- [Alignment](#alignment-alignment_summarytsv)
- [`failed_tasks.tsv`](#failed_taskstsv)
- [Files in another tool's format](#files-in-another-tools-format)

### Naming

A column name says where it came from, what it is and, where there is one, its
unit:

- **Prefix = source.** `samplesheet_` is what you gave in the samplesheet;
  `sylph_`, `kraken2_`, `bracken_`, `fastp_`, `dehost_`, `assembly_`, `alignment_`, `naive_`
  and `speccheck_` are the tool or stage that produced it. `sample` and
  `platform` open every table.
- **Suffix = unit.** `_pct` is a percentage (0-100), `_frac` a fraction (0-1),
  `_bp` base pairs, `_x` a depth (mean reads covering a base), `_reads` and
  `_bases` counts. No suffix: a name, a taxid, a count of things, or a verdict.
- **Same name everywhere.** A column has the same name in its stage table
  (`summary/stage_tables/`), the per-sample file in `by_sample/` and
  `sample_summary.csv`. The summary only picks the key ones.
- **`NA`** means not measured: the stage was skipped, did not apply to the
  sample, or had nothing to report. It is never a zero in disguise.

### `sample_summary.csv`

`summary/sample_summary.csv` (comma-separated; so are the per-group copies):
one row per sample, key results of every stage. The columns of each stage are
described in that stage's section below, under the same names; this table lists
the ones that belong to the summary alone.

| Column                       | Meaning                                                                                                                                                                                                                                            |
| ---------------------------- | -------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------- |
| `sample`, `platform`         | From the samplesheet: the sample id, and `illumina` or `nanopore`.                                                                                                                                                                                 |
| `sample_type`                | From the samplesheet: `isolate`, `metagenomic`, `amplicon_16s`, `amplicon_tiling`, `amplicon_targeted` or `unknown`.                                                                                                                               |
| `samplesheet_expected_taxid` | The `expected_taxid` the samplesheet gave this sample, or `NA`. Only that: a sample expected to match its project's taxids has `NA` here, and the taxids actually used are in `expected_taxids`.                                                   |
| `project_id`, `tags`         | From the samplesheet, or `NA`. `tags` is colon-separated.                                                                                                                                                                                          |
| `control`                    | From the samplesheet: `positive` or `negative` for a control, else `NA`.                                                                                                                                                                           |
| `species_check_concordance`  | How the sylph and kraken2 verdicts relate: `agree_match`, `agree_mixed`, `agree_mismatch`, `disagree`, `sylph_only`, `kraken2_only`, `no_call`, or `NA` when one of the tools did not run. For finding samples where the two classifiers disagree. |
| `speccheck_overall_qc`       | speccheck's overall result for the sample: `PASS`, `WARN` or `FAIL`.                                                                                                                                                                               |
| `sample_qc`                  | For negative controls: `PASS`, `WARN` or `FAIL`, by how much data is in them (see [QC rules](qc-rules.md#sample-qc)). `NA` for every other sample, or if it wasn't measured.                                                                       |
| `sample_qc_reasons`          | The measurement and the limit that decided it, e.g. `trimmed_bases 7760000 > 1000000`.                                                                                                                                                             |
| `speccheck_reasons`          | Why a sample did not pass, in speccheck's words.                                                                                                                                                                                                   |

Then, in this order: the key columns of [dehosting](#dehosting-dehost_summarytsv),
[species check](#species-check-species_check_summarytsv),
[assembly](#assembly-assembly_summarytsv),
[naive depth](#naive-depth-depth_summarytsv) and
[alignment](#alignment-alignment_summarytsv).

### `sample_manifest.tsv`

`run_info/pipeline_info/sample_manifest.tsv`: the samples as the pipeline read
them. `sample`, `platform`, `sample_type`, `samplesheet_expected_taxid`,
`project_id`, `tags` and `control`, as in the summary above.

### Dehosting: `dehost_summary.tsv`

`summary/stage_tables/dehost_summary.tsv`; per sample
`by_sample/<id>/dehost/<id>.dehost.stats.tsv`. Only when dehosting ran.

| Column                  | Meaning                                                                                                        |
| ----------------------- | -------------------------------------------------------------------------------------------------------------- |
| `dehost_input_reads`    | Reads entering dehosting (after trimming). For paired reads, reads of both mates.                              |
| `dehost_host_reads`     | Reads removed as host. A pair is removed if either mate hits the host.                                         |
| `dehost_retained_reads` | Reads kept and passed on.                                                                                      |
| `dehost_host_pct`       | `dehost_host_reads` as a percentage of `dehost_input_reads`. In the summary this is the only dehosting column. |

### Species check: `species_check_summary.tsv`

`summary/stage_tables/species_check_summary.tsv`; per sample
`by_sample/<id>/species_id/<id>.species_check.tsv`. Compares what sylph (and
kraken2, if run) found with the taxa the sample should be.

**Expectation**

| Column                   | Meaning                                                                                                                                                                              |
| ------------------------ | ------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------ |
| `expected_taxids`        | The NCBI taxids the sample was checked against, `;`-separated: its own `expected_taxid` if the samplesheet gave one, else its project's (`--project_expected_taxids`). `NA` if none. |
| `expected_taxa_names`    | Their names in NCBI's taxonomy (`--taxdump`), in the same order.                                                                                                                     |
| `expected_taxids_source` | Where they came from: `sample`, `project` or `NA`.                                                                                                                                   |

**Result**, from the tool that decides for the sample ([how it's chosen](usage.md#which-tool-decides))

| Column                        | Meaning                                                                                                                                                                         |
| ----------------------------- | ------------------------------------------------------------------------------------------------------------------------------------------------------------------------------- |
| `species_id_method`           | The tool that decides: `sylph`, `kraken2` or `none`.                                                                                                                            |
| `species_verdict`             | That tool's verdict (`sylph_verdict` or `kraken2_verdict`), or `not_checked` for `none`. For isolates, speccheck only runs if it's `match`, `mixed` or `not_checked`.           |
| `species_top_name`            | The most abundant species: sylph's, or for `kraken2`, Bracken's if it ran, else kraken2's. The best one of the pool when in a species group.                                    |
| `species_top_taxid`           | That species' NCBI taxid.                                                                                                                                                       |
| `species_top_pct`             | That species' percentage of **all** reads, whichever the tool. (`kraken2_top_pct` and `bracken_top_pct` are percentages of the classified reads.) For a species group, the sum. |
| `species_top_canonical_name`  | The species speccheck and BUSCO use if it's in a species group, or `NA`.                                                                                                        |
| `species_top_canonical_taxid` | That species' taxid, or `NA`.                                                                                                                                                   |

**sylph**

| Column                              | Meaning                                                                                                                                                                                                                                                                                                                      |
| ----------------------------------- | ---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------- |
| `sylph_verdict`                     | `match`, `mixed` (the top hit is expected, but the expected taxa have too few of the reads), `mismatch`, `unresolved` (the top hit is not in the manifest, so no taxonomy to compare), `no_hit` (sylph reported nothing) or `not_checked` (no expected taxa). See [the species check](usage.md#comparing-sylph-and-kraken2). |
| `sylph_matched_taxid`               | The expected taxid the result matched, or `NA`.                                                                                                                                                                                                                                                                              |
| `sylph_top_species_name`            | Species of the top hit (the pool's best hit when in a species group). `NA` with no hit.                                                                                                                                                                                                                                      |
| `sylph_top_species_taxid`           | Its NCBI species taxid.                                                                                                                                                                                                                                                                                                      |
| `sylph_top_accession`               | Its genome's assembly accession (the database genome it matched).                                                                                                                                                                                                                                                            |
| `sylph_top_adjusted_ani_pct`        | sylph's adjusted ANI of the top hit, in percent.                                                                                                                                                                                                                                                                             |
| `sylph_top_taxonomic_abundance_pct` | sylph's taxonomic abundance of the top hit (share of organisms, normalised for genome size), percent. For a species group, the pool's sum.                                                                                                                                                                                   |
| `sylph_top_sequence_abundance_pct`  | sylph's sequence abundance of the top hit: its share of the reads (of all reads, as the pipeline runs sylph with `--estimate-unknown`), percent. Hits are ranked by this. For a species group, the pool's sum.                                                                                                               |
| `sylph_n_hits`                      | How many genomes sylph reported, before any pooling.                                                                                                                                                                                                                                                                         |
| `sylph_dbs`                         | The sylph databases searched (file names, `;`-separated).                                                                                                                                                                                                                                                                    |
| `sylph_classified_pct`              | Share of all reads sylph assigned to any genome: the sum of the hits' sequence abundance.                                                                                                                                                                                                                                    |
| `sylph_expected_pct`                | Percentage of the reads that sylph assigned to any genome (not of all reads) that are in the expected taxa. The verdict goes by this.                                                                                                                                                                                        |
| `sylph_min_expected_pct`            | The least that it could be for a match ([QC rules](usage.md#qc-rules)). `NA` if there's no minimum: by default for a metagenomic sample, where any expected hit is a match.                                                                                                                                                  |

**kraken2** (`NA` for samples with no kraken2 database)

| Column                       | Meaning                                                                                                                                                                                        |
| ---------------------------- | ---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------- |
| `kraken2_verdict`            | `match`, `mixed`, `mismatch`, `low_classified`, `no_hit` or `not_checked`. With several databases, the best one wins.                                                                          |
| `kraken2_matched_taxid`      | The expected taxid (or member of its species group) the result matched.                                                                                                                        |
| `kraken2_expected_pct`       | Percentage of the _classified_ reads that fall in the expected taxa, as counted by kraken2 itself.                                                                                             |
| `kraken2_classified_pct`     | Percentage of _all_ reads kraken2 classified.                                                                                                                                                  |
| `kraken2_top_taxon`          | The most abundant taxon.                                                                                                                                                                       |
| `kraken2_top_pct`            | That taxon's percentage of the classified reads.                                                                                                                                               |
| `kraken2_dbs`                | The databases used (`;`-separated).                                                                                                                                                            |
| `kraken2_best_db`            | The database whose result decided the verdict.                                                                                                                                                 |
| `kraken2_min_expected_pct`   | The least that `kraken2_expected_pct` (or `bracken_expected_pct`) could be for a match: see [QC rules](usage.md#qc-rules).                                                                     |
| `kraken2_min_classified_pct` | The least that `kraken2_classified_pct` could be for a match, mixed or mismatch to be called ([QC rules](usage.md#qc-rules)). `NA` if there's no minimum: by default for a metagenomic sample. |

**Bracken** (Illumina, for the `kraken2_best_db` database; `NA` if Bracken did not run on it or found too few reads)

| Column                 | Meaning                                                                                                                                                                                                             |
| ---------------------- | ------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------- |
| `bracken_expected_pct` | Like `kraken2_expected_pct`, from Bracken's estimates. `NA` when the expected taxid is below species, where Bracken stops. When it has a value, `kraken2_verdict` is based on it instead of `kraken2_expected_pct`. |
| `bracken_top_species`  | The most abundant species.                                                                                                                                                                                          |
| `bracken_top_pct`      | That species' percentage of the classified reads.                                                                                                                                                                   |

In `<id>.<db>.bracken.tsv`, `fraction_total_reads` is a share of **all** reads, including the unclassified ones, which have a row of their own (Bracken itself leaves them out). The rows can add up to slightly less than 1: the rest are reads that could not be assigned to a species. `distribution_read_length` is the read length Bracken's estimate was made for.

**Species group** (E. coli and _Shigella_ and the like; see [species groups](usage.md#species-groups))

| Column                         | Meaning                                                                             |
| ------------------------------ | ----------------------------------------------------------------------------------- |
| `species_group`                | The group that the top species (`species_top_name`) is in, or `NA`.                 |
| `species_group_canonical_name` | The species that the group is treated as for QC (e.g. _Escherichia coli_), or `NA`. |
| `species_group_n_hits`         | How many sylph hits were pooled (`0` when there is no hit, `1` outside a group).    |

The summary has all of the above except `kraken2_matched_taxid`,
`kraken2_best_db`, `species_top_canonical_name`, `species_top_canonical_taxid`, `species_group_canonical_name` and
`species_group_n_hits`.

### Assembly: `assembly_summary.tsv`

`summary/stage_tables/assembly_summary.tsv`; one row per isolate. A sample whose
assembler produced nothing gets zero contigs and length, and `NA` for the rest.
CheckM2 and BUSCO columns are `NA` unless `--checkm2_db` / `--busco_db` is set.

| Column                                     | Meaning                                                                                |
| ------------------------------------------ | -------------------------------------------------------------------------------------- |
| `assembler`                                | `shovill` (Illumina) or `dragonflye` (Nanopore).                                       |
| `assembly_n_contigs`                       | Contigs (QUAST).                                                                       |
| `assembly_total_length_bp`                 | Total assembly length (QUAST).                                                         |
| `assembly_largest_contig_bp`               | Largest contig (QUAST). Stage table only.                                              |
| `assembly_n50_bp`                          | N50 (QUAST).                                                                           |
| `assembly_genome_fraction_pct`             | Percentage of the reference covered by the assembly (QUAST; `NA` without a reference). |
| `assembly_quast_genomic_features_complete` | Reference genes (from its GFF3) fully recovered (QUAST; `NA` without annotation).      |
| `assembly_quast_genomic_features_partial`  | Reference genes partly recovered.                                                      |
| `assembly_checkm2_completeness_pct`        | CheckM2 completeness.                                                                  |
| `assembly_checkm2_contamination_pct`       | CheckM2 contamination.                                                                 |
| `assembly_busco_complete_pct`              | BUSCO complete (single-copy and duplicated) genes, percent.                            |
| `assembly_busco_duplicated_pct`            | BUSCO duplicated genes, percent.                                                       |
| `assembly_busco_missing_pct`               | BUSCO missing genes, percent.                                                          |
| `assembly_busco_lineage`                   | The BUSCO lineage used.                                                                |

### Naive depth: `depth_summary.tsv`

`summary/stage_tables/depth_summary.tsv`; per sample
`by_sample/<id>/depth/<id>.naive_depth.tsv`. Every sample. Simple on purpose:
sequenced bases over the target's size; see the aligned depth below for depth
against a reference.

| Column                     | Meaning                                                                                                                                                                         |
| -------------------------- | ------------------------------------------------------------------------------------------------------------------------------------------------------------------------------- |
| `raw_bases`                | Bases as sequenced, before trimming and dehosting (fastp / fastplong, first pass).                                                                                              |
| `trimmed_bases`            | Bases after trimming, but before dehosting: host reads count, adapters and poor reads don't.                                                                                    |
| `clean_bases`              | Bases of the reads that go on to every later step, after trimming and dehosting.                                                                                                |
| `naive_target_size_bp`     | The size the bases are divided by. `NA` when nothing says how big the target is.                                                                                                |
| `naive_target_size_source` | Where that size came from: `sample` (the samplesheet's `genome_size`), `reference` (the reference genome's length), `table` (a coarse per-species size) or `NA`. Never guessed. |
| `naive_raw_depth_x`        | `raw_bases` / `naive_target_size_bp`. `NA` without a size.                                                                                                                      |
| `naive_clean_depth_x`      | `clean_bases` / `naive_target_size_bp`.                                                                                                                                         |
| `fastp_duplication_pct`    | fastp's duplication rate of the library as sequenced, percent. Illumina only; `NA` for Nanopore.                                                                                |

### Alignment: `alignment_summary.tsv`

`summary/stage_tables/alignment_summary.tsv`; isolates with a reference. Reads
aligned to the reference (usually a species representative, not the sample's own
strain, so read these as indicators). riker's own files are in
`by_sample/<id>/alignment/`.

| Column                            | Meaning                                                                                                                                                   |
| --------------------------------- | --------------------------------------------------------------------------------------------------------------------------------------------------------- |
| `alignment_reference`             | The reference: its NCBI assembly accession, or a local file's name without its extension.                                                                 |
| `alignment_mean_depth_x`          | Mean depth over the reference. This is the depth speccheck is given.                                                                                      |
| `alignment_median_depth_x`        | Median depth over the reference.                                                                                                                          |
| `alignment_ref_bases_at_1x_frac`  | Fraction of the reference's bases covered at least once.                                                                                                  |
| `alignment_ref_bases_at_10x_frac` | Fraction of the reference's bases covered at least 10 times.                                                                                              |
| `alignment_ref_bases_at_30x_frac` | Fraction of the reference's bases covered at least 30 times.                                                                                              |
| `alignment_ref_bases_at_50x_frac` | Fraction of the reference's bases covered at least 50 times.                                                                                              |
| `alignment_fold_80_penalty`       | How uneven the coverage is: the mean depth divided by the depth that 80% of the reference reaches. 1 is even; 0 means that over 20% isn't covered at all. |
| `alignment_reads_aligned_frac`    | Fraction of reads that aligned.                                                                                                                           |
| `alignment_median_insert_size_bp` | Median insert size. Paired Illumina only.                                                                                                                 |

### `failed_tasks.tsv`

`summary/failed_tasks.tsv`: tasks that failed and were skipped (see
[failures](usage.md#failures-dont-stop-the-run)). Header only when nothing failed.

| Column        | Meaning                                                                                                           |
| ------------- | ----------------------------------------------------------------------------------------------------------------- |
| `process`     | The Nextflow process.                                                                                             |
| `tag`         | What the task was for, usually the sample id.                                                                     |
| `exit_status` | The task's exit code.                                                                                             |
| `attempts`    | How many times it ran.                                                                                            |
| `work_dir`    | The task's work directory, where its `.command.log` and files are.                                                |
| `message`     | The last three lines that it printed, separated by `\|`. `NA` if it printed nothing, as when it was killed.       |
| `log_file`    | Its log in `summary/failed_task_logs/`: the last 100 kB that it printed. Kept when the work directory is deleted. |

### speccheck: `speccheck_checks.tsv`

`summary/stage_tables/speccheck_checks.tsv`; per sample
`by_sample/<id>/speccheck/<id>.speccheck_checks.tsv`. Every check that speccheck
made, including the ones that passed: one row per rule. The overall result
(`speccheck_overall_qc`) is that of the worst one.

| Column                       | Meaning                                                                                                                                  |
| ---------------------------- | ---------------------------------------------------------------------------------------------------------------------------------------- |
| `sample`                     | The sample id.                                                                                                                           |
| `tool`                       | The tool that made the measurement, as speccheck names it (CheckM2 is `Checkm`).                                                         |
| `metric`                     | What was measured, as speccheck names it.                                                                                                |
| `value`                      | The value, or `NA` if the tool's output didn't have it.                                                                                  |
| `operator`                   | What the value must be, compared with the cutoffs: `>=`, `<=`, `=`, `>`, `<`, or `regex` for a pattern to match.                         |
| `warn_cutoff`, `fail_cutoff` | The cutoffs for a warning and for a failure. `NA` if the rule has only the other one.                                                    |
| `source`                     | Where the rule is from, as in the [QC rules](usage.md#qc-rules) or the [published cutoffs](usage.md#published-cutoffs-for-each-species). |
| `status`                     | `PASS`, `WARN`, `FAIL`, or `NOT_EVALUATED` if there's no value.                                                                          |

### Files in another tool's format

These keep the tool's own columns: `<id>.sylph_pooled.tsv` (a sylph profile),
speccheck's `report.csv` / `report.full.csv` and `<id>.speccheck.csv`, the
`<id>.depth.tsv` handed to speccheck (`Sample_id`, `Read_type`, `Depth`), riker's
metrics files, and the QUAST, CheckM2 and BUSCO reports.

## Adding a new process

Give it a `publishDir` in `conf/modules.config` if its results should be kept,
under `by_sample/${meta.id}/<stage>/` for per-sample files. Without a rule
nothing is published. For an all-samples table, write it with `collectFile` to
`summary/stage_tables/`.
