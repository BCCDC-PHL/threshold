# BCCDC-PHL/threshold: Usage

> _Documentation of pipeline parameters is generated automatically from the pipeline schema and can no longer be found in markdown files._

## Introduction

<!-- TODO nf-core: Add documentation about anything specific to running your pipeline. For general topics, please point to (and add to) the main nf-core website. -->

## Samplesheet input

You will need to create a samplesheet with information about the samples you would like to analyse before running the pipeline. Use this parameter to specify its location. It has to be a comma-separated file with a header row, as shown in the examples below.

```bash
--input '[path to samplesheet file]'
```

The pipeline does not try to infer what kind of library each sample is - it takes that from the samplesheet. In deployment, these columns are expected to be filled in by the automation system that launches the pipeline (e.g. from the sequencing project's metadata).

### Columns

| Column                   | Required | Description                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                     |
| ------------------------ | -------- | ------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------- |
| `sample`                 | yes      | Sample name, no spaces. Identical for multiple sequencing runs of the same sample.                                                                                                                                                                                                                                                                                                                                                                                                                                              |
| `fastq_1`                | yes      | Path to the gzipped FastQ file (`.fastq.gz` / `.fq.gz`) - read 1 for paired-end Illumina, or the only file for single-end / Nanopore.                                                                                                                                                                                                                                                                                                                                                                                           |
| `fastq_2`                | no       | Path to the read 2 FastQ file, for paired-end Illumina. Must be empty for Nanopore.                                                                                                                                                                                                                                                                                                                                                                                                                                             |
| `platform`               | yes      | `illumina` or `nanopore`.                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                       |
| `sample_type`            | yes      | `isolate` (pure culture, shotgun - gets assembled), `metagenomic` (shotgun metagenomic), `amplicon_16s` (16S rRNA amplicon - species ID is skipped), `amplicon_tiling` (tiled amplicons across a genome, e.g. ARTIC SARS-CoV-2), `amplicon_targeted` (selected loci, e.g. AMR markers), or `unknown`. The last three currently get the same steps: read QC, dehosting and species ID, with no reference, assembly or alignment QC.                                                                                              |
| `expected_taxid`         | no       | NCBI taxid the sample should be within, at any rank: a strain, species (e.g. `562`, _Escherichia coli_), genus or family (e.g. `543`, Enterobacteriaceae). Names are not accepted. The species-ID result is checked against it (`match` / `mismatch` / `unresolved`); without it, the sample's project taxids are used if `--project_expected_taxids` lists them, otherwise the top hit is just reported (`not_checked`). Needs `--species_id_manifest`. A taxid that isn't in [NCBI's taxonomy](#ncbi-taxonomy) stops the run. |
| `reference`              | no       | Reference genome for an isolate: an NCBI assembly accession (`GCF_...` / `GCA_...`, fetched and cached) or a path to a local FASTA. Without it, the project's `--project_alignment_refs` entry is used, else the species-ID top hit's genome when it agrees with `expected_taxid`.                                                                                                                                                                                                                                              |
| `genome_size`            | no       | Expected genome size in bp, passed to the assembler and the denominator of the naïve depth (for an amplicon library, the size of the target region). Without it, the reference genome's length (or a per-species lookup, or `--default_genome_size` for the assembler only) is used.                                                                                                                                                                                                                                            |
| `busco_lineage`          | no       | BUSCO lineage dataset to use for this sample, e.g. `enterobacteriaceae_odb12.2`. Overrides the lineage that would be looked up from the species. Only used with `--busco_db`.                                                                                                                                                                                                                                                                                                                                                   |
| `project_id`             | no       | Project the sample belongs to (letters, numbers, `_`, `-`, `.`). Samples sharing a `project_id` get their own MultiQC report and `sample_summary.csv` (see [Per-group reports](#per-group-reports)).                                                                                                                                                                                                                                                                                                                            |
| `tags`                   | no       | Free-form labels, colon-separated (e.g. `rerun:validation`), the same format as nf-core/seqinspector. Each tag gets its own report and summary.                                                                                                                                                                                                                                                                                                                                                                                 |
| `control`                | no       | `positive` or `negative` if the sample is a control, else empty. It's reported with the results. A negative control is judged by [how much data is in it](qc-rules.md#sample-qc), and isn't assembled.                                                                                                                                                                                                                                                                                                                          |
| `publish_dehosted_reads` | no       | `true` to publish this sample's final (dehosted) reads to `by_sample/<sample>/dehost/`. Off by default; `--publish_dehosted_reads` turns it on for all samples.                                                                                                                                                                                                                                                                                                                                                                 |

Every column describes the sample, not the run, so all rows for the same `sample` must agree on `platform`, `sample_type`, `expected_taxid`, `reference`, `genome_size`, `busco_lineage`, `project_id`, `tags`, `control` and `publish_dehosted_reads`.

### Multiple runs of the same sample

The `sample` identifiers have to be the same when you have re-sequenced the same sample more than once e.g. to increase sequencing depth. The pipeline will concatenate the raw reads before performing any downstream analysis. Below is an example for the same sample sequenced across 3 lanes:

```csv title="samplesheet.csv"
sample,fastq_1,fastq_2,platform,sample_type,expected_taxid
ISOLATE_1,ISO1_S1_L002_R1_001.fastq.gz,ISO1_S1_L002_R2_001.fastq.gz,illumina,isolate,562
ISOLATE_1,ISO1_S1_L003_R1_001.fastq.gz,ISO1_S1_L003_R2_001.fastq.gz,illumina,isolate,562
ISOLATE_1,ISO1_S1_L004_R1_001.fastq.gz,ISO1_S1_L004_R2_001.fastq.gz,illumina,isolate,562
```

### Full samplesheet

A samplesheet mixing platforms and sample types may look something like the one below.

```csv title="samplesheet.csv"
sample,fastq_1,fastq_2,platform,sample_type,expected_taxid,reference,genome_size
ISOLATE_1,ISO1_R1.fastq.gz,ISO1_R2.fastq.gz,illumina,isolate,562,,
ISOLATE_2,ISO2.fastq.gz,,nanopore,isolate,1280,GCF_002310435.1,
ISOLATE_3,ISO3_R1.fastq.gz,ISO3_R2.fastq.gz,illumina,isolate,573,/refs/kpn_local.fasta,5500000
GUT_1,GUT1_R1.fastq.gz,GUT1_R2.fastq.gz,illumina,metagenomic,,,
STOOL_16S,STOOL_16S.fastq.gz,,nanopore,amplicon_16s,,,
SARS2_1,SARS2_1_R1.fastq.gz,SARS2_1_R2.fastq.gz,illumina,amplicon_tiling,2697049,,
```

An [example samplesheet](../assets/samplesheet.csv) has been provided with the pipeline.

### Samplesheet for a whole sequencing run

`scripts/make_samplesheet.py` writes the samplesheet for a run from its output directory. It finds the SampleSheet and FASTQ files itself, for NextSeq, MiSeq i100 and nanopore (GridION, PromethION) runs:

```bash
python3 scripts/make_samplesheet.py /path/to/220602_VH00123_12_AAAAAAAAA --sample-types sample_types.csv -o samplesheet.csv
```

`--sample-types` is a lookup table you keep, saying what kind of samples each project has. Use `skip` for projects to leave out:

```csv title="sample_types.csv"
project_id,sample_type
cpo_production,isolate
covid-19_production,amplicon_tiling
some_other_project,skip
```

- Every project on the run must be in the table. If any aren't, nothing is written and they are listed. With `--default-sample-type unknown`, their samples (and samples with no project) are included as `unknown` instead, with a warning. The pipeline assumes nothing about what those are: it does the read QC, removes host reads and identifies the species, but doesn't assemble them or expect a species, unless the project has expected taxa.
- `--project-translations` takes a CSV with `samplesheet_project_id` and `translated_project_id` columns (others are ignored), to replace old project IDs. List the translated IDs in `--sample-types`.
- Samples and projects come from `Sample_ID` and `ProjectName` in the Illumina SampleSheet's `[Cloud_Data]` section. For nanopore, the sample sheet's `alias` is `<sample>_<project>`, split at the first underscore, so sample names can't contain one.
- The latest Illumina demultiplexing is used (the highest-numbered `Analysis/<N>`), with its own SampleSheet, not the one at the top of the run directory. Use `--samplesheet` to choose another.
- Nanopore reads come from `fastq_pass_combined` once `combine_fastq_complete.json` exists, otherwise from `fastq_pass`.
- Every sample is tagged with the run's directory name (`--no-run-tag` turns this off), and nanopore samples whose `type` is `negative_control` or `positive_control` are tagged with that.
- A sample name used in several projects, usually a control, becomes `<sample>_<project>`.
- A project ID can have anything in it on the run's sample sheet. Characters that the pipeline doesn't accept, such as spaces, are replaced with `-`, with a warning: `my project` becomes `my-project`. The other files that list projects have to use the new ID, except `--project-translations`, which replaces the original one.
- Samples without FASTQ files can't be in the samplesheet: they are listed as a warning, as are FASTQ files that belong to no sample.
- Columns such as `reference` are not filled in: add them by hand, or set them per project (below). `expected_taxid` is only filled in for positive controls that have one (see below). An existing file is only replaced with `--force`.

### Controls

`make_samplesheet.py --control-patterns` says which samples are controls, by their sample ID. Each project can have several patterns:

```csv title="control_patterns.csv"
project_id,pattern,control,expected_taxid
cpo_production,NTC-\d+,negative,
cpo_production,ATCC.*,positive,562
covid-19_production,"NEG[0-9]{1,2}",negative,
```

- `pattern` is a Python regular expression that has to match the **whole** sample ID: `NTC` doesn't match `NTC-1`. Add `(?i)` at the start to ignore case. Put double quotes around a pattern that has a comma.
- The sample ID is the one on the run's own sample sheet, before the script changes any. The project ID is the translated one, if you use `--project-translations`.
- `expected_taxid` is optional, for positive controls that aren't what the project's samples are expected to be. It needs `--species_id_manifest`, as any `expected_taxid` does. A positive control with no `expected_taxid` is checked against its project's expected taxa.
- A nanopore sample whose `type` is `negative_control` or `positive_control` is a control even if no pattern matches. If a pattern disagrees with it, the pattern is used, with a warning.
- A sample that matches patterns that disagree stops the script. The controls it found are listed, and so are projects that have patterns but no matching samples.

## Expected taxa per project

For projects whose samples can be one of several organisms, `--project_expected_taxids` gives each project a list of acceptable taxa instead of setting `expected_taxid` on every sample:

```csv title="project_expected_taxids.csv"
project_id,expected_taxid
enteric_surveillance,543
covid,2697049
mixed_project,1280
mixed_project,561
```

- A project can be listed several times; a sample **matches** if its species-ID hit is within **any** of its project's taxids.
- Taxids can be at any rank: `543` (Enterobacteriaceae) accepts _E. coli_, _Klebsiella_, _Salmonella_, and so on.
- A sample's own `expected_taxid` in the samplesheet takes precedence over its project's taxids.
- Results record which taxids were used, where they came from (`sample` or `project`) and which one matched: `expected_taxids`, `expected_taxids_source` and `sylph_matched_taxid` in `sample_summary.csv` and the species check table. (`samplesheet_expected_taxid` is only what the samplesheet itself gave, so it is `NA` for a sample whose expectation comes from its project.).
- The file is checked at startup (`project_id`, integer `expected_taxid`), needs `--species_id_manifest`, and projects with no samples in the run are reported as a warning.
- Optional `taxon_name` and `taxon_rank` columns (kraken2-style rank codes: `D`, `K`, `P`, `C`, `O`, `F`, `G`, `S`, `S1`) are accepted and validated, but nothing uses them for matching yet.
- The taxids are looked up in [NCBI's taxonomy](#ncbi-taxonomy), and one that isn't there stops the run. sylph's results are compared by that taxonomy, but kraken2's by the taxonomy of the kraken2 database, which dates from when it was built. A taxid that NCBI has since merged into another matches either way, but one that NCBI introduced later (e.g. SARS-CoV-2's species is now 3418604; older databases have 694009) matches in sylph's and not in kraken2's.

## Reference genome per project

An isolate's reference genome feeds QUAST's reference-based metrics, the assembler's genome-size hint and the alignment QC. For projects with one organism and a stable reference (SARS-CoV-2 with Wuhan-Hu-1, _M. tuberculosis_ with H37Rv), `--project_alignment_refs` names it once per project instead of on every samplesheet row:

```csv title="project_alignment_refs.csv"
project_id,reference
covid,GCF_009858895.2
tb,/refs/H37Rv.fasta
```

- `reference` is an NCBI assembly accession (fetched and cached, as for the samplesheet's `reference` column) or a path to a local FASTA. Relative paths are resolved from the directory you launch the pipeline in.
- One row per project. Priority: the sample's own samplesheet `reference`, then its project's, then the species-ID top hit.
- A project reference applies whatever the species check says. A sample that doesn't belong to the project's organism is still aligned to it (and the species check flags the mismatch), so read its alignment metrics with that in mind.
- Isolates only. Checked at startup: each project has exactly one reference, which is an accession or an existing file; projects with no samples in the run are a warning.

## Species-ID databases (sylph and kraken2)

Two classifiers screen each sample (except `amplicon_16s` ones, which a whole-genome database can't classify):

- **sylph** (`--sylph_db`) always runs: it names the closest genome, which the reference-genome step needs. It runs with `--estimate-unknown`, so its `Sequence_abundance` values are shares of **all** reads and the hits can sum to less than 100% (the remainder is unclassified). `sylph_classified_pct` in the species-check output is that sum.
- **kraken2** (`--kraken2_db`, a database directory) is optional: it runs only for samples that have a kraken2 database. Its report lists every taxon's NCBI taxid with the reads in the taxon's whole branch, so an expected taxid at any rank is a direct lookup, with no manifest needed.

### Which tool decides

One tool decides each sample's species verdict (`species_verdict`). The default depends on the `sample_type`:

| Method    | Verdict                                                                                                   | Default for         |
| --------- | --------------------------------------------------------------------------------------------------------- | ------------------- |
| `sylph`   | sylph's top hit is in the expected taxa                                                                   | everything else     |
| `kraken2` | enough of the classified reads are in the expected taxa (see [the kraken2 verdict](#the-kraken2-verdict)) | `amplicon_targeted` |
| `none`    | none (`not_checked`)                                                                                      | `amplicon_16s`      |

sylph needs reads from across the genome, so it finds nothing in a targeted panel, however deep: with simulated _M. tuberculosis_ reads it needed between 20 and 30% of the genome covered.

To choose the method for a project, list it in `--project_species_id_methods`:

```csv title="project_species_id_methods.csv"
project_id,species_id_method
some_isolate_project,kraken2
```

- Both tools run whichever one decides, and their own results are still reported.
- There is no falling back: if the chosen tool finds nothing, the verdict says so.
- `kraken2` needs a kraken2 database for the sample. This is checked at startup, **including for `amplicon_targeted` samples**, where it's the default.
- For isolates, speccheck and the choice of BUSCO lineage go by the chosen tool's verdict and species. An automatically chosen reference genome always comes from sylph, if its own verdict allows it, because kraken2 doesn't name a genome.
- `amplicon_16s` samples are never classified, whatever their project's method is.

### Databases per project

Both take a per-project CSV, `--project_sylph_dbs` and `--project_kraken2_dbs`, with one row per project and database (a project can be listed several times):

```csv title="project_sylph_dbs.csv"
project_id,sylph_db
virology,/dbs/refseq_viral.syldb
mixed,default
mixed,/dbs/refseq_viral.syldb
```

- A project that is listed is screened **only** against the databases listed for it; every other sample uses the default (`--sylph_db` / `--kraken2_db`). The reserved value `default` stands for the default database, so a project can add to it instead of replacing it (`mixed` above). There's no per-sample database option.
- **sylph:** all of a sample's databases go to **one** `sylph profile` call, which resolves them jointly: one profile whose abundances sum to 100% across databases. Separate runs per database would each call their own top hit 100% and couldn't be combined. Hits are ranked by `Sequence_abundance` (share of reads), not taxonomic abundance, which counts genome copies and so favours tiny genomes (a few viral reads can out-rank a bacterium holding most of the reads).
- **kraken2:** one run per database (kraken2 takes one), with the database name in the output file name (`<sample>.<database>.kraken2.report.txt`). The species check evaluates each report and keeps the best verdict (`match` > `mixed` > `mismatch` > `low_classified` > `no_hit` > `not_checked`), since a viral sample is expected to be unclassified in a bacterial database. The kraken2 values reported come from the database that decided it.
- Checked at startup: every listed database exists (a kraken2 database must contain `hash.k2d`), `default` needs `--sylph_db` / `--kraken2_db`, every sample that gets screened has a sylph database, and one sample's databases don't share a file name. sylph needs a database for every such sample; kraken2 doesn't.
- Relative paths in these CSVs are resolved from the directory you launch the pipeline in.

### The kraken2 verdict

Per report, with the expected taxa from the sample's `expected_taxid` or its project (see above), E = the reads in the expected taxa's branches (an expected taxon inside another is counted once):

E comes from [Bracken](#bracken)'s estimates where it ran on that report, because kraken2's own count for a species leaves out the reads it could only place at the genus or above. kraken2's count is used when there is no Bracken result, or when an expected taxid is below species, where Bracken stops. `bracken_expected_pct` is `NA` in those cases. The share of reads that were classified is always kraken2's.

| verdict          | when                                                                                                                                                             |
| ---------------- | ---------------------------------------------------------------------------------------------------------------------------------------------------------------- |
| `not_checked`    | no expected taxa (the top taxon is still reported)                                                                                                               |
| `no_hit`         | no reads were classified                                                                                                                                         |
| `low_classified` | fewer than the minimum % (`kraken2_classified_pct`, default 50) of **all** reads were classified, so the classified ones say too little to call any of the below |
| `match`          | E is at least the minimum % (`kraken2_expected_pct`, default 70) of the **classified** reads                                                                     |
| `mixed`          | E is less than that, but the most abundant species is an expected one: usually contamination with something else                                                 |
| `mismatch`       | E is less than that, and the most abundant species isn't an expected one                                                                                         |

For `metagenomic` samples a taxon only needs to be present: `match` if E is at least 1% of the classified reads, and `low_classified` isn't applied. [QC rules](#qc-rules) can change all of these. The columns are in `species_check_summary.tsv` and, abbreviated, in `sample_summary.csv` (`kraken2_*`, `sylph_classified_pct`). The kraken2 reports are published to `kraken2/` and included in the MultiQC reports, including the per-project ones.

The sylph and kraken2 verdicts are both reported, not combined. One of them is the sample's own verdict: see [which tool decides](#which-tool-decides).

### Bracken

kraken2 leaves a read that several species share at their genus or above, so closely related species (_Salmonella_ and its relatives, for example) can get a small part of their reads at species level. Bracken estimates which species those reads came from. It runs on every kraken2 report of an Illumina sample, unless you set `--skip_bracken`.

- **Database files:** Bracken needs k-mer distributions in the kraken2 database directory, named `database<read length>mers.kmer_distrib`. The [Index Zone](https://benlangmead.github.io/aws-indexes/k2) databases have them, and `bracken-build` makes them for your own. If a database has none, a warning at startup says so and only kraken2 is used. If yours are kept somewhere else, put copies in the database directory; they must have been made from that same database.
- **Read length:** nothing to set. The distribution closest to the sample's mean read length after trimming and dehosting is used, and is recorded in the results.
- **Nanopore** samples are left out: a distribution is for reads of one fixed length.
- Species with fewer than 10 reads in the kraken2 report are ignored, Bracken's default (`ext.args = '--min-reads <n>'` for `BRACKEN` in a custom config changes it).

The results are in `by_sample/<id>/species_id/bracken/`, in a section of their own in the MultiQC reports, and in the `bracken_*` columns. The kraken2 verdict uses Bracken's estimates (see above).

### Comparing sylph and kraken2

sylph's verdict follows the same rule as kraken2's: `match` if at least 70% (`sylph_expected_pct` in the [QC rules](#qc-rules)) of the reads that it assigned to any genome are in the expected taxa, else `mixed` if the most abundant species is an expected one, else `mismatch`. It also has `unresolved`, when the top hit isn't in `--species_id_manifest`, and has no equivalent of `low_classified`. For `metagenomic` samples any expected hit is a `match`.

A `mixed` sample is treated like a `match` from there on: its assembly is still checked against the thresholds for its species. Without Bracken (always so for Nanopore), kraken2 can also call a pure sample `mixed`, if many of its reads could only be placed at the genus or above.

Both tools run on both read types, whichever one decides. To collect evidence on which to trust for which data, `sample_summary.csv` has a `species_check_concordance` column relating the two verdicts:

| value            | meaning                                                               |
| ---------------- | --------------------------------------------------------------------- |
| `agree_match`    | both say the sample is within the expected taxa                       |
| `agree_mismatch` | both say it is not                                                    |
| `agree_mixed`    | both say it is, but with too much of something else                   |
| `disagree`       | their verdicts differ: the cases worth a look                         |
| `sylph_only`     | only sylph made a call (kraken2: `no_hit`, `low_classified`, ...)     |
| `kraken2_only`   | only kraken2 made a call                                              |
| `no_call`        | neither did, including samples with no expected taxa                  |
| `NA`             | one of the tools didn't run for the sample (e.g. no kraken2 database) |

`bin/tally_species_calls.py` turns one or more `sample_summary.csv` files into per-platform tallies (match, mixed, mismatch, no call and not run for each tool, plus the concordance counts); `--by project_id` groups by project instead and `--sample-type isolate` filters:

```bash
tally_species_calls.py run1/summary/sample_summary.csv run2/summary/sample_summary.csv
```

Only samples with something to check against are counted (their own `expected_taxid`, or their project's). The expected taxa are the ground truth, so the tallies are only as good as those labels, and a taxid above species rank makes `match` a weaker statement. A sample that appears in several files is counted once per file. Summaries from before the columns were renamed (`species_check`, `species_check_kraken2_verdict`) can be mixed with current ones; a file with neither name for a verdict is an error.

**Resources:** each kraken2 task loads its whole database into memory, so its memory request is worked out from the size of the database's `hash.k2d`: that + 10%, plus 8 GB (8 GB more on each retry). A 100 GB database needs about 118 GB per task. If you set `resourceLimits`, the request is capped at that limit, so the limit must be higher than your largest database needs, or the task will use more memory than it asked for. Many samples at once on one node may need `--memory-mapping` (`ext.args` for `KRAKEN2_KRAKEN2` in a custom config), which lets them share the operating system's cache, or a lower concurrency (`maxForks`).

## Species groups

Some taxa are one species as far as the genomes go, so sylph splits the reads
between them: a clean E. coli isolate can come out as 50.8% _Shigella flexneri_
and 49.2% _Escherichia coli_. That is not a mixed sample, but taken literally
it gives a `mismatch` against an expected E. coli, a species check that depends
on which genome edges ahead, two genomes for speccheck (whose Sylph criteria
want exactly one), and thresholds for whichever species happens to win.

`assets/species_groups.csv` lists taxa to treat as one species (replace it with
`--species_groups`):

```csv
group_name,taxid,taxon_name,treated_as_taxid_for_qc
E. coli / Shigella,562,Escherichia coli,562
E. coli / Shigella,620,Shigella,562
```

| Column                    | Meaning                                                                                                                                                                                                                                             |
| ------------------------- | --------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------- |
| `group_name`              | The group's name, as it's shown in the results.                                                                                                                                                                                                     |
| `taxid`                   | An NCBI taxid. It includes everything within it, by [NCBI's taxonomy](#ncbi-taxonomy): 620 is all of _Shigella_.                                                                                                                                    |
| `taxon_name`              | Its name, only for people to read. It isn't used.                                                                                                                                                                                                   |
| `treated_as_taxid_for_qc` | The NCBI taxid of the species whose rules are used for assembly QC and BUSCO, whichever member is found. It has to be a species, as speccheck's thresholds are by species. It's needed in every row, and has to be the same for all of the group's. |

A group affects three things:

1. **Species check.** Its members count as the same species. sylph's hits in the
   same group are **pooled**: their abundances are summed and compete with other
   hits as one species, so a 50.8 / 49.2 split is one 100% pool, while a 5%
   _Salmonella_ in the same sample stays a separate hit. kraken2's and Bracken's
   species are pooled in the same way. A pool **matches** an expected taxid if any
   of its hits does, or if the expected taxid is in the group (expected _E. coli_,
   found _Shigella_: `match`). An expected taxid above the group (a family, say)
   matches as it would without one.
2. **Assembly QC.** speccheck picks its thresholds by species name, and has some for
   _E. coli_ but none for any _Shigella_, which would only get its general ones. The
   whole group gets the thresholds of `treated_as_taxid_for_qc`. speccheck also
   wants exactly one genome, so it's given the sylph profile with each pool as
   **one** genome of that name (`<id>.sylph_pooled.tsv` in `by_sample/<id>/species_id/`).
3. **BUSCO.** The lineage is also picked by species name, so it's the one for
   `treated_as_taxid_for_qc`.

The results still name the species that was found (`species_top_name`,
`sylph_top_species_name`), and give its group in `species_group`. The reference genome
is still the pool's best hit.

Only list taxa you are happy to treat as interchangeable: a group also means a
swap between its members is not caught. That is why the default list is only
E. coli and Shigella. It's tempting to add e.g. _Bacillus anthracis_ to the _B.
cereus_ group, but then a swap between them would pass. Pooling something like
the _Mycobacterium tuberculosis_ complex (taxid 77643, treated as
_Mycobacterium tuberculosis_) is a more reasonable second candidate. Add a group by
adding rows, with the taxids of the species, or of the genus or complex they sit in. A file with only the header turns pooling off.

## BUSCO lineages

BUSCO is opt-in: it runs on each assembly only when `--busco_db` points at a
directory of pre-downloaded BUSCO lineage datasets (the directory that holds
`lineages/`). BUSCO runs with `--offline --opt-out-run-stats`, so it needs no
network access and never changes the datasets. The full prokaryote set is large
(370 lineages), and a public health lab rarely needs it, so
`bin/fetch_busco_lineages.py` fetches a subset: the lineages for the genera in
`assets/busco_public_health_genera.txt` (about 50 lineages, roughly 1.6 GB) plus
the default lineage. It checks each download's md5, skips what is already
there, and can be re-run to top up:

```bash
bin/fetch_busco_lineages.py --out /data/busco_db --dry-run   # list what it would fetch
bin/fetch_busco_lineages.py --out /data/busco_db
bin/fetch_busco_lineages.py --out /data/busco_db --lineage rhodococcus_odb12.2   # add one
bin/fetch_busco_lineages.py --out /data/busco_db --all       # every prokaryote lineage
```

Edit the genus file to suit your lab. It lists genera, not lineages, so it
stays valid when the lineage table is regenerated.

A more specific lineage gives a more sensitive completeness estimate, so the
lineage is chosen per sample, first match wins:

1. the samplesheet's `busco_lineage`;
2. the species-check name, looked up in `assets/busco_lineages.tsv` (a species
   row, then its genus row) - only when the species check agrees with the
   samplesheet or there was nothing to check against;
3. `--busco_default_lineage` (`bacteria_odb12.2`).

With a partial `--busco_db`, a lineage from step 2 that was not downloaded falls
back to the default with a warning, so an unexpected organism still gets a
(less specific) BUSCO result. The default lineage must be in the database, or
the run stops at startup. A `busco_lineage` from the samplesheet is never
replaced: if it is missing, BUSCO fails for that sample.

`assets/busco_lineages.tsv` maps every bacterial and archaeal genus to its
most specific BUSCO lineage. It is generated, not edited: see the docstring of
`bin/make_busco_lineage_table.py` for how to regenerate it when BUSCO or the
NCBI taxonomy changes.

## NCBI taxonomy

The species check needs a copy of NCBI's taxonomy, `--taxdump`, unless it's skipped with
`--skip_species_id`. It's a directory with `nodes.dmp`, `names.dmp` and `merged.dmp`:

```bash
curl -O https://ftp.ncbi.nlm.nih.gov/pub/taxonomy/taxdump.tar.gz
mkdir taxdump && tar -xzf taxdump.tar.gz -C taxdump nodes.dmp names.dmp merged.dmp
```

NCBI's larger `new_taxdump.tar.gz` has the same three files, so an unpacked copy of that
works too.

It's used, once at the start of each run, to look up the expected taxids, the
[species groups](#species-groups) and the genomes in the
[species-ID manifest](#species-id-manifest):

- a taxid includes everything within it, at any rank;
- `expected_taxa_names` has the names of the expected taxa;
- a taxid that NCBI has merged into another is the same as the current one;
- an expected taxid, or one in the groups or QC rules files, that isn't in the taxonomy **stops the
  run**. It's a typing mistake, or newer than your copy.

NCBI updates it often. Keep a copy, with its date in the directory's name, and change
it when you mean to (when you update the sylph database and its manifest, for example),
so that results don't change in between.

## Species-ID manifest

sylph reports hits as reference-genome accessions with no taxonomy, so checking a sample's `expected_taxid` needs `--species_id_manifest`: a CSV mapping each accession in the sylph database to its NCBI taxonomy. The columns used are `accession` (an NCBI assembly accession, `GCF_...` / `GCA_...`), `taxid` and `species_taxid`, plus optionally `species_name` and `organism` for readable output. A hit whose accession isn't in the manifest is reported as `unresolved`, not `mismatch`.

For a database built from GTDB genomes, build the manifest from GTDB's own release metadata, which records each genome's NCBI taxid and species taxid:

```bash
curl -O https://data.gtdb.ecogenomic.org/releases/latest/bac120_metadata.tsv.gz
curl -O https://data.gtdb.ecogenomic.org/releases/latest/ar53_metadata.tsv.gz
python3 scripts/build_species_manifest_from_gtdb.py \
    bac120_metadata.tsv.gz ar53_metadata.tsv.gz \
    --accessions genomes.txt \
    -o species_id_manifest.csv
```

- `--accessions` keeps only the accessions found anywhere in a text file (e.g. `ls <genome dir> > genomes.txt`, the genomes the sylph database was built from), and reports any it couldn't find. Without it the manifest covers every GTDB genome (several hundred thousand rows).
- `--representatives-only` keeps only GTDB species representatives, which is what GTDB-based sylph databases are usually built from.
- Use the GTDB release the database was built from: newer genomes than the release won't be in its metadata.
- `--taxdump new_taxdump/` adds a `lineage_taxids` column - every NCBI ancestor taxid of each genome. It isn't needed for the pipeline, which gets the lineages from its own [`--taxdump`](#ncbi-taxonomy) and only uses this column for a genome whose taxid isn't in there. These scripts need the larger `new_taxdump.tar.gz`:

  ```bash
  curl -O https://ftp.ncbi.nlm.nih.gov/pub/taxonomy/new_taxdump/new_taxdump.tar.gz
  mkdir new_taxdump && tar -xzf new_taxdump.tar.gz -C new_taxdump taxidlineage.dmp merged.dmp
  ```

  To add the column to any existing manifest (e.g. a hand-built one): `python3 scripts/add_lineage_to_manifest.py --taxdump new_taxdump/ manifest.csv -o manifest.lineage.csv`. Retired taxids are mapped to their current ones via `merged.dmp`.

- The NCBI taxonomy is per genome. Uncultured or metagenome-assembled genomes are often filed above species level by NCBI, and GTDB species can span several NCBI species (e.g. _E. coli_ and _Shigella_), so a hit reports the NCBI species of that particular genome.

The viral sylph database is built, with its manifest, by `scripts/build_viral_sylph_db.py`: see [Building the viral sylph database](viral-sylph-db.md).

For other genomes that aren't from GTDB (fungal, anything named by RefSeq/GenBank assembly accession), `scripts/build_species_manifest_from_ncbi.py` builds rows from NCBI's assembly summary files, which list every assembly's taxid, species taxid and organism, and from the taxonomy dump (species names and lineage). One manifest covers every sylph database, since it's keyed by accession, so merge the pieces:

```bash
python3 scripts/build_species_manifest_from_ncbi.py assembly_summary.txt \
    --taxdump new_taxdump/ --accessions fungal_genomes.txt -o fungal_manifest.csv
python3 scripts/merge_species_manifests.py gtdb_manifest.csv viral.manifest.csv fungal_manifest.csv -o species_id_manifest.csv
```

(add `names.dmp` to the `tar -xzf` above; `merge_species_manifests.py` keeps the first file's row when an accession is in several.) kraken2 doesn't use the manifest.

## Running the pipeline

The typical command for running the pipeline is as follows:

```bash
nextflow run BCCDC-PHL/threshold --input ./samplesheet.csv --outdir ./results  -profile docker
```

This will launch the pipeline with the `docker` configuration profile. See below for more information about profiles.

Note that the pipeline will create the following files in your working directory:

```bash
work                # Directory containing the nextflow working files
<OUTDIR>            # Finished results in specified location (defined with --outdir); layout in docs/output.md
.nextflow_log       # Log file from Nextflow
# Other nextflow hidden files, eg. history of pipeline runs and old logs.
```

If you wish to repeatedly use the same parameters for multiple runs, rather than specifying each flag in the command, you can specify these in a params file.

Pipeline settings can be provided in a `yaml` or `json` file via `-params-file <file>`.

> [!WARNING]
> Do not use `-c <file>` to specify parameters as this will result in errors. Custom config files specified with `-c` must only be used for [tuning process resource specifications](https://nf-co.re/docs/running/run-pipelines#configuring-pipelines), other infrastructural tweaks (such as output directories), or module arguments (args).

The above pipeline run specified with a params file in yaml format:

```bash
nextflow run BCCDC-PHL/threshold -profile docker -params-file params.yaml
```

with:

```yaml title="params.yaml"
input: './samplesheet.csv'
outdir: './results/'
<...>
```

You can also generate such `YAML`/`JSON` files via [nf-core/launch](https://nf-co.re/launch).

### Updating the pipeline

When you run the above command, Nextflow automatically pulls the pipeline code from GitHub and stores it as a cached version. When running the pipeline after this, it will always use the cached version if available - even if the pipeline has been updated since. To make sure that you're running the latest version of the pipeline, make sure that you regularly update the cached version of the pipeline:

```bash
nextflow pull BCCDC-PHL/threshold
```

### Reproducibility

It is a good idea to specify the pipeline version when running the pipeline on your data. This ensures that a specific version of the pipeline code and software are used when you run your pipeline. If you keep using the same tag, you'll be running the same version of the pipeline, even if there have been changes to the code since.

First, go to the [BCCDC-PHL/threshold releases page](https://github.com/BCCDC-PHL/threshold/releases) and find the latest pipeline version - numeric only (eg. `1.3.1`). Then specify this when running the pipeline with `-r` (one hyphen) - eg. `-r 1.3.1`. Of course, you can switch to another version by changing the number after the `-r` flag.

This version number will be logged in reports when you run the pipeline, so that you'll know what you used when you look back in the future. For example, at the bottom of the MultiQC reports.

To further assist in reproducibility, you can use share and reuse [parameter files](#running-the-pipeline) to repeat pipeline runs with the same settings without having to write out a command with every single parameter.

> [!TIP]
> If you wish to share such profile (such as upload as supplementary material for academic publications), make sure to NOT include cluster specific paths to files, nor institutional specific profiles.

## Core Nextflow arguments

> [!NOTE]
> These options are part of Nextflow and use a _single_ hyphen (pipeline parameters use a double-hyphen)

### `-profile`

Use this parameter to choose a configuration profile. Profiles can give configuration presets for different compute environments.

Several generic profiles are bundled with the pipeline which instruct the pipeline to use software packaged using different methods (Docker, Singularity, Podman, Shifter, Charliecloud, Apptainer, Conda) - see below.

> [!IMPORTANT]
> We highly recommend the use of Docker or Singularity containers for full pipeline reproducibility, however when this is not possible, Conda is also supported.

Unlike most nf-core pipelines, this one doesn't load the institutional profiles from [nf-core/configs](https://github.com/nf-core/configs), so that starting a run doesn't depend on downloading them. To use one, add `--custom_config_base https://raw.githubusercontent.com/nf-core/configs/master`.

Note that multiple profiles can be loaded, for example: `-profile test,docker` - the order of arguments is important!
They are loaded in sequence, so later profiles can overwrite earlier profiles.

If `-profile` is not specified, the pipeline will run locally and expect all software to be installed and available on the `PATH`. This is _not_ recommended, since it can lead to different results on different machines dependent on the computer environment.

- `test`
  - A profile with a complete configuration for automated testing
  - Includes links to test data so needs no other parameters
- `docker`
  - A generic configuration profile to be used with [Docker](https://docker.com/)
- `singularity`
  - A generic configuration profile to be used with [Singularity](https://sylabs.io/docs/)
- `podman`
  - A generic configuration profile to be used with [Podman](https://podman.io/)
- `shifter`
  - A generic configuration profile to be used with [Shifter](https://nersc.gitlab.io/development/shifter/how-to-use/)
- `charliecloud`
  - A generic configuration profile to be used with [Charliecloud](https://charliecloud.io/)
- `apptainer`
  - A generic configuration profile to be used with [Apptainer](https://apptainer.org/)
- `wave`
  - A generic configuration profile to enable [Wave](https://seqera.io/wave/) containers. Use together with one of the above (requires Nextflow ` 24.03.0-edge` or later).
- `conda`
  - A generic configuration profile to be used with [Conda](https://conda.io/docs/). Please only use Conda as a last resort i.e. when it's not possible to run the pipeline with Docker, Singularity, Podman, Shifter, Charliecloud, or Apptainer.

### `-resume`

Specify this when restarting a pipeline. Nextflow will use cached results from any pipeline steps where the inputs are the same, continuing from where it got to previously. For input to be considered the same, not only the names must be identical but the files' contents as well. For more info about this parameter, see [this blog post](https://www.nextflow.io/blog/2019/demystifying-nextflow-resume.html).

You can also supply a run name to resume a specific run: `-resume [run-name]`. Use the `nextflow log` command to show previous run names.

### `-c`

Specify the path to a specific config file (this is a core Nextflow command). See the [nf-core website documentation](https://nf-co.re/usage/configuration) for more information.

## Custom configuration

### Resource requests

Whilst the default requirements set within the pipeline will hopefully work for most people and with most input data, you may find that you want to customise the compute resources that the pipeline requests. Each step in the pipeline has a default set of requirements for number of CPUs, memory and time. For most of the pipeline steps, if the job exits with any of the error codes specified [here](https://github.com/nf-core/rnaseq/blob/4c27ef5610c87db00c3c5a3eed10b1d161abf575/conf/base.config#L18) it will automatically be resubmitted with higher resources request (2 x original, then 3 x original). If it still fails after the third attempt then the pipeline execution is stopped.

To change the resource requests, please see the [max resources](https://nf-co.re/docs/running/configuration/nextflow-for-your-system#set-max-resources) and [customise process resources](https://nf-co.re/docs/running/configuration/nextflow-for-your-system#customize-process-resources) section of the nf-core website.

### Custom Containers

In some cases, you may wish to change the container or conda environment used by a pipeline steps for a particular tool. By default, nf-core pipelines use containers and software from the [biocontainers](https://biocontainers.pro/) or [bioconda](https://bioconda.github.io/) projects. However, in some cases the pipeline specified version maybe out of date.

To use a different container from the default container or conda environment specified in a pipeline, please see the [updating tool versions](https://nf-co.re/docs/running/configuration/nextflow-for-your-system#update-tool-versions) section of the nf-core website.

### Custom Tool Arguments

A pipeline might not always support every possible argument or option of a particular tool used in pipeline. Fortunately, nf-core pipelines provide some freedom to users to insert additional parameters that the pipeline does not include by default.

To learn how to provide additional arguments to a particular tool of the pipeline, please see the [customising tool arguments](https://nf-co.re/docs/running/configuration/nextflow-for-your-system#modifying-tool-arguments) section of the nf-core website.

See the main [Nextflow documentation](https://www.nextflow.io/docs/latest/config.html) for more information about creating your own configuration files.

If you have any questions or issues please send us a message on [Slack](https://nf-co.re/join/slack) on the [`#configs` channel](https://nfcore.slack.com/channels/configs).

### Per-group reports

Besides the all-samples MultiQC report and `sample_summary.csv` (in `summary/`), the pipeline writes a MultiQC report and a `sample_summary.csv` for each group of samples, in `by_<field>/<value>/`:

```
by_project/
  covid-19/
    project_id-covid-19_multiqc_report.html
    sample_summary.csv
by_tag/
  rerun/
    tags-rerun_multiqc_report.html
    sample_summary.csv
```

The group directories are `by_project`, `by_tag`, `by_sample_type` and `by_platform`. They hold reports only; each sample's data stays in `by_sample/<sample>/`. See [output](output.md) for the whole layout.

`--multiqc_group_by` chooses the samplesheet fields to group by: a comma-separated list of `project_id`, `tags`, `sample_type` and `platform` (default `project_id`). Each of a sample's tags is its own group, so a sample can appear in several. Samples with no value for a field are in no group for it, so samplesheets without `project_id` or `tags` get no `groups/` directory. Set `--multiqc_group_by ''` (or `multiqc_group_by: ""` in a `-params-file`) to turn per-group reports off.

### QC rules

`--qc_rules` sets the cutoffs for the species check, assembly QC and sample QC. [QC rules](qc-rules.md) explains what each check is for, and has the defaults. For example, with made-up numbers:

```csv title="qc_rules.csv"
project_id,species_taxid,control,sample_type,platform,metric,warn_below,fail_below,warn_above,fail_above,source
,,,,,sylph_expected_pct,,75,,,lab
tb_genomics,,,,,sylph_expected_pct,,80,,,lab
tb_genomics,,,,illumina,alignment_mean_depth_x,60,30,,,lab
tb_genomics,,,,nanopore,alignment_mean_depth_x,40,20,,,lab
enterics,,,,,assembly_n_contigs,,,300,500,lab
enterics,28901,,,,assembly_n_contigs,,,200,400,lab
enterics,,,,,assembly_gc_pct,,,,,lab
enterics,,negative,,,trimmed_bases,,,500000,5000000,lab
```

| Column                                                              | Contents                                                                                                                  |
| ------------------------------------------------------------------- | ------------------------------------------------------------------------------------------------------------------------- |
| `project_id`, `species_taxid`, `control`, `sample_type`, `platform` | Which samples the rule is for. Empty means any. `species_taxid` is the NCBI taxid of a species, and only for assembly QC. |
| `metric`                                                            | What is measured (see below)                                                                                              |
| `warn_below`, `fail_below`, `warn_above`, `fail_above`              | The cutoffs. A value that is exactly on one passes.                                                                       |
| `source`                                                            | Who decided on them, or where they are from. It's recorded with the results of assembly QC.                               |

Only `metric` is required. You can leave out columns that you don't use.

**Only one rule is used for each metric:** the most specific one that fits the sample. A rule for its project comes before any that isn't. After that, the order is species, control, sample type, platform. So in the example:

- A `tb_genomics` sample needs 80%, and any other sample 75%.
- An `enterics` sample can have up to 500 contigs, or 400 if it's _Salmonella enterica_ (28901).
- The rules aren't combined. If a rule only has a `fail_below`, there is no warning, even if a less specific rule has one.
- A rule without any cutoffs turns the check off, as for the GC of `enterics` samples.

Your rules are added to the defaults in `assets/qc_rules.csv`, and replace the ones for the same samples and metric. The default for metagenomic samples is more specific than a rule for all samples, so it takes a rule with `metagenomic` to change that. A rule also replaces the published cutoffs of every species that it's for, in `assets/speccheck_criteria.csv`.

**For the species check.** These only have a `fail_below`, which is the least that's needed:

| Metric                   | Percentage of                                                  | If it's lower       |
| ------------------------ | -------------------------------------------------------------- | ------------------- |
| `sylph_expected_pct`     | The reads that sylph identified, that are in the expected taxa | `mixed`, `mismatch` |
| `kraken2_expected_pct`   | The same for kraken2, or Bracken where its estimate is used    | `mixed`, `mismatch` |
| `kraken2_classified_pct` | All reads, that kraken2 identified                             | `low_classified`    |

**For assembly QC**, of isolates:

| Metric                                                                                                           | Measured by                                    |
| ---------------------------------------------------------------------------------------------------------------- | ---------------------------------------------- |
| `sylph_top_sequence_abundance_pct`                                                                               | sylph: the most abundant species, of all reads |
| `sylph_n_hits`                                                                                                   | sylph: the number of genomes found             |
| `fastp_q30_pct`                                                                                                  | fastp: Illumina only                           |
| `assembly_total_length_bp`, `assembly_n_contigs`, `assembly_n50_bp`, `assembly_gc_pct`, `assembly_ns_per_100kbp` | QUAST                                          |
| `assembly_checkm2_completeness_pct`, `assembly_checkm2_contamination_pct`, `assembly_checkm2_coding_sequences`   | CheckM2: needs `--checkm2_db`                  |
| `assembly_busco_complete_pct`, `assembly_busco_duplicated_pct`, `assembly_busco_missing_pct`                     | BUSCO: needs `--busco_db`                      |
| `alignment_mean_depth_x`                                                                                         | The alignment to the sample's reference genome |

There's no default for the depth, so it's only checked if you add a rule.

**For sample QC**, of negative controls. The rule needs `negative` in its `control` column:

| Metric          | Measured by                                                               |
| --------------- | ------------------------------------------------------------------------- |
| `trimmed_bases` | fastp, fastplong: bases after trimming, but before host reads are removed |

The file is checked when the run starts. A mistake, such as an unknown metric or two rules for the same samples, stops the run. So does a `species_taxid` that isn't a species in [NCBI's taxonomy](#ncbi-taxonomy), or that's in a [species group](#species-groups): use the one that the group is treated as. A project that isn't in the samplesheet is only a warning.

`--qc_rules` replaces `--sylph_min_expected_pct`, `--kraken2_min_expected_pct`, `--kraken2_min_classified_pct`, `--kraken2_min_metagenomic_pct`, `--project_speccheck_overrides` and `--speccheck_criteria`. The run stops if any of those are given.

### Published cutoffs for each species

`assets/speccheck_criteria.csv` has the cutoffs that [speccheck](https://github.com/happykhan/speccheck) comes with (mostly QualiBact's), without the ones that are in `assets/qc_rules.csv` or that check the same thing twice. Don't edit it by hand. `assets/speccheck_criteria_overrides.csv` lists what is left out. speccheck has its species by name, so `assets/speccheck_species.csv` has the NCBI taxid of each one, and the pipeline goes by that. Six have no taxid there, and aren't used: they're subspecies, or the same species as another one. If a new version of speccheck has more species, add them there. After a new version of speccheck, make it again and look at what changed:

```bash
pip install speccheck-qc==<version the pipeline runs>   # in a venv
python3 bin/build_speccheck_criteria.py             # rewrites assets/speccheck_criteria.csv
python3 bin/build_speccheck_criteria.py --check     # exit 1 if it is out of date
```

- speccheck fails any sample whose most abundant species has under 99% of the reads. The pipeline counts that as a percentage of **all** reads, including unidentified ones, so a clean isolate can be under it. The default rule is a warning at 85% instead.
- QUAST measures the number of contigs, N50, genome size and GC as well as CheckM2, with the same cutoffs, so CheckM2's are left out.
- speccheck also has a check that sylph's most abundant species has the right name. The [species check](#species-id-databases-sylph-and-kraken2) does that by taxid, so it's left out.
- Each sample is only given the cutoffs for its own type of assembly. speccheck would otherwise ignore the general limits where a species has its own, even if those are only for the other type.

### Failures don't stop the run

One sample's failure must not stop a run of dozens of samples. Per-sample steps
that fail are retried and, if they still fail, **skipped**: that sample has no
result from the step (and from anything that depends on it), and every other
sample carries on. A task killed for a resource reason (out of memory or time)
is retried up to twice with more resources; any other failure is retried once,
in case it was transient. The all-samples steps (`MULTIQC`, `SPECCHECK_SUMMARY`,
`SAMPLE_SUMMARY`) are strict: if one fails, the run stops after the tasks in
flight, because the deliverables would be incomplete.

An assembler that finishes with an **empty** assembly (too few reads) isn't a failure: the sample is set aside with a warning before
assembly QC, and its row in `assembly_summary.tsv` shows zero contigs and zero
length (everything else `NA`).

A skipped task isn't silent. When the run ends the pipeline logs a warning
naming each one and writes `summary/failed_tasks.tsv` (process, tag, exit
status, attempts, work directory, last lines printed; header only if nothing
failed), with their logs in `summary/failed_task_logs/`. The run still
reports success, so check that file after a run with many samples. The
sample's row in `sample_summary.csv` simply has no values for the missing steps.

### Cleaning up the work directory

`--cleanup_workdir` (off by default) deletes the work directory once a run
finishes successfully, so only the published results remain. A run that fails
keeps its work directory, but a run that cleaned up cannot be resumed.

### Published reads

Read files aren't published by default: the output directory gets the QC reports, dehosting stats and analysis results, but not the reads themselves. To publish the final (trimmed, dehosted) reads to `dehost/`, use `--publish_dehosted_reads` for all samples, or set `publish_dehosted_reads` to `true` in the samplesheet for individual samples.

Trimmed reads from before dehosting still contain host reads, so they're never published while dehosting runs. With `--skip_dehosting` the trimmed reads are the final reads, so the same option publishes those instead (to `fastp/` or `fastplong/`).

### Temporary files (`TMPDIR`)

By default each task gets its own `TMPDIR`: a `tmp/` directory inside its work directory (`--task_tmpdir`, on by default; see `conf/task_tmpdir.config`). Nextflow forwards your shell's `TMPDIR` into Apptainer/Singularity containers but only mounts the task's work directory, so a `TMPDIR` anywhere else (e.g. under your home directory) doesn't exist inside the container, and any tool writing temporary files fails. The work directory is always mounted, sits on the same filesystem as the rest of the run, and is cleaned up with it. When the work directory path is long (over 70 characters, typical on a cluster), `TMPDIR` is instead a short symlink, `/tmp/nxf-<task hash>`, pointing at that `tmp/` directory. Unix socket paths are limited to about 107 characters, and tools using Python's `multiprocessing` (e.g. CheckM2) create a socket under `TMPDIR`, failing with `OSError: AF_UNIX path too long` otherwise. Files still land in the work directory; only the symlink is in `/tmp`.

To use your own `TMPDIR` instead, set `task_tmpdir: false` in a `-params-file`, and make sure that path is mounted in the container (e.g. via `apptainer.runOptions = '-B /path/to/tmp'` in a custom config).

## Running in the background

Nextflow handles job submissions and supervises the running jobs. The Nextflow process must run until the pipeline is finished.

The Nextflow `-bg` flag launches Nextflow in the background, detached from your terminal so that the workflow does not stop if you log out of your session. The logs are saved to a file.

Alternatively, you can use `screen` / `tmux` or similar tool to create a detached session which you can log back into at a later time.
Some HPC setups also allow you to run nextflow within a cluster job submitted your job scheduler (from where it submits more jobs).

## Nextflow memory requirements

In some cases, the Nextflow Java virtual machines can start to request a large amount of memory.
We recommend adding the following line to your environment to limit this (typically in `~/.bashrc` or `~./bash_profile`):

```bash
NXF_OPTS='-Xms1g -Xmx4g'
```
