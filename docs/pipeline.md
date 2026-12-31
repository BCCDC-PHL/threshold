# BCCDC-PHL/threshold: Pipeline steps

What each stage of the pipeline does, and the parameters that control it. See
[usage.md](usage.md) for the samplesheet and running the pipeline, and
[testing.md](testing.md) for method rationale, validation status and known
caveats.

1. **Read QC & trimming** — [`fastp`](https://github.com/OpenGene/fastp) (Illumina) /
   [`fastplong`](https://github.com/OpenGene/fastplong) (Nanopore), run on both the
   raw reads and again on the final trimmed/dehosted reads that flow downstream.
2. **Host read removal (dehosting)** — [`minimap2`](https://github.com/lh3/minimap2)
   against a host reference (`--dehost_reference`); toggle with `--skip_dehosting`.
   The dehosted reads are only published on request (`--publish_dehosted_reads`,
   or per sample in the samplesheet); reads from before dehosting never are.
3. **Species ID + check** — [`sylph`](https://github.com/bluenote-1577/sylph)
   against a reference-genome database (`--sylph_db`) and, optionally,
   [`kraken2`](https://github.com/DerrickWood/kraken2) (`--kraken2_db`), with
   [Bracken](https://github.com/jenniferlu717/Bracken) estimating species
   abundances from its results (Illumina; `--skip_bracken` to turn off);
   both classifiers can take different databases per project
   (`--project_sylph_dbs`, `--project_kraken2_dbs`). The results are compared with the samplesheet's
   `expected_taxid`, or the sample's project taxids from
   `--project_expected_taxids` (NCBI taxids, matched at any rank - e.g. a
   family) and reported as `match` / `mixed` / `mismatch` / `no_hit` / `not_checked`
   (kraken2 also `low_classified`), along with the fraction of reads each
   classified, to catch sample swaps, contamination and mislabelling. One of
   the two decides each sample's verdict: sylph, or kraken2 for targeted
   amplicons, unless its project says otherwise
   (`--project_species_id_methods`, see
   [which tool decides](usage.md#which-tool-decides)). Taxa
   that classifiers can't tell apart (E. coli and Shigella) are pooled as one
   species, see [species groups](usage.md#species-groups). Taxids are looked up in
   [NCBI's taxonomy](usage.md#ncbi-taxonomy) (`--taxdump`). Skipped
   for `amplicon_16s` samples; toggle with `--skip_species_id`.
   **Naïve depth** is also reported for every sample: sequenced bases divided by
   the target size, as sequenced (`naive_raw_depth_x`) and after trimming and
   dehosting (`naive_clean_depth_x`), with fastp's duplication rate for Illumina.
   The target size is the samplesheet's `genome_size`, else the reference genome's
   length, else a coarse per-species size; with none of these the depths are `NA`
   (no size is guessed). It is a simple number to quote, not a substitute for the
   aligned depth in alignment QC below.
4. **Reference genome** — for isolates: the samplesheet's `reference` (a local
   FASTA, or an NCBI assembly accession fetched with the
   [NCBI Datasets CLI](https://www.ncbi.nlm.nih.gov/datasets/)), else its
   project's reference from `--project_alignment_refs`, else the
   species-ID top hit when it agrees with `expected_taxid`. Fetched references
   include the GFF3 annotation (when NCBI has one) and NCBI's assembly and
   sequence reports, and are cached by accession across runs (`--reference_genome_cache_dir`); a
   fetch failure degrades gracefully. Toggle fetching with
   `--skip_reference_genome_fetch`.
5. **Draft genome assembly** — for `isolate` samples only, apart from negative
   controls, routed by platform:
   [`Shovill`](https://github.com/tseemann/shovill) (Illumina, paired-end) /
   [`Dragonflye`](https://github.com/rpetit3/dragonflye) (Nanopore). On by
   default; toggle with `--skip_assembly`. An assembler can finish and still
   leave nothing (too few reads). An empty assembly, or one
   with no sequence, is set aside with a warning and gets a row of zero contigs
   and length in `assembly_summary.tsv`; it isn't passed on to assembly QC or
   speccheck.
6. **Assembly QC** — [`QUAST`](https://github.com/ablab/quast) for contiguity
   (reference-based metrics when the sample has a reference), plus
   [`CheckM2`](https://github.com/chklovski/CheckM2) for completeness /
   contamination when a `--checkm2_db` is provided, and
   [`BUSCO`](https://busco.ezlab.org) for single-copy ortholog completeness when
   a `--busco_db` is provided. BUSCO uses the most specific lineage for the
   sample (see [usage](usage.md#busco-lineages)).
7. **Alignment QC** — for `isolate` samples with a reference, the clean reads
   are aligned to it with [`minimap2`](https://github.com/lh3/minimap2) and
   [`riker`](https://github.com/fulcrumgenomics/riker) collects coverage
   (mean / median depth, fraction of the reference at 1x and 10x, evenness),
   the fraction of reads aligned and, for paired Illumina, the median insert
   size. The reference is usually a species representative, not the strain of
   the sample itself, so plasmids and accessory genes will not map: read these
   as indicators, not pass / fail thresholds. The mean depth is also passed to
   speccheck (next step) as a depth table.
   Toggle with `--skip_alignment_qc`.
8. **Species-specific QC thresholds** — [`speccheck`](https://gitlab.com/cgps/tools/speccheck)
   checks each assembled isolate's QUAST, sylph, fastp and (with
   `--checkm2_db`) CheckM2 and (with `--busco_db`) BUSCO results against criteria for its species, including
   the [QualiBact](https://qualibact.org) thresholds, giving a PASS / WARN /
   FAIL with reasons. Runs only when the species check agrees with the
   samplesheet (or there was no expected taxid). Toggle with `--skip_speccheck`;
   the cutoffs are the published ones for the species, except where there's a
   [QC rule](usage.md#qc-rules) (`assets/qc_rules.csv`, and your own in
   `--qc_rules`). The alignment QC's mean depth is only reported, unless you add
   a rule for it.
9. **Reports** — an all-samples [MultiQC](http://multiqc.info/) report and
   `sample_summary.csv`, plus one of each per project and per tag (optional
   `project_id` / `tags` samplesheet columns; `--multiqc_group_by`) in
   `by_<field>/<value>/` (see [output](output.md)).
10. **Provenance** — the pipeline's `nf-bccdc-provenance` plugin writes
    [BCCDC-PHL pipeline provenance](https://github.com/BCCDC-PHL/pipeline-provenance-schema)
    records to `run_info/provenance/`: one `<sample>_provenance.yml` per sample (inputs
    with `sha256`, each process with its tool versions, parameters and
    container, and outputs) plus `run_provenance.yml`. See
    [`plugins/nf-bccdc-provenance/README.md`](plugins/nf-bccdc-provenance/README.md).

Planned but not yet implemented: genome annotation (Bakta/Prokka) of the draft
assemblies, and hybrid (short + long) assembly (which needs an input model that
can pair an Illumina and a Nanopore library for the same isolate).
