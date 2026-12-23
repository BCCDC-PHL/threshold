//
// Read QC + dehosting: everything that runs on every sample before any
// species-ID or assembly touches the reads.
//
// FASTQC/FASTP/FASTPLONG each run twice - once on the raw input reads, and
// again on the final (trimmed + dehosted) reads that flow to every
// downstream analysis - via module aliasing (FASTQC_RAW/FASTQC_FINAL etc.),
// the standard nf-core idiom for invoking the same process twice with
// different roles in one workflow (see e.g. nf-core/rnaseq's
// FASTQC_RAW/FASTQC_TRIM). There's no cleaner alternative to aliasing for
// this - it's the recommended pattern, not a workaround.
//
// The final pass is measurement-only by construction, not by convention:
// FASTQC never modifies reads, so re-running it on the final reads is
// inherently safe. FASTP/FASTPLONG do modify reads by design (that's the
// point of the first pass), so the final pass uses their built-in
// `discard_trimmed_pass: true` (a real, tested, documented nf-core module
// option - "use fastp for the output report only") - no trimmed-reads
// output is ever written, so there is nothing from this pass that could
// accidentally be published or picked up downstream, regardless of what
// fastp/fastplong would otherwise have changed.
//

include { FASTQC as FASTQC_RAW     } from '../../modules/nf-core/fastqc/main'
include { FASTQC as FASTQC_FINAL   } from '../../modules/nf-core/fastqc/main'
include { FASTP as FASTP_TRIM      } from '../../modules/nf-core/fastp/main'
include { FASTP as FASTP_FINAL_QC  } from '../../modules/nf-core/fastp/main'
include { FASTPLONG as FASTPLONG_TRIM     } from '../../modules/nf-core/fastplong/main'
include { FASTPLONG as FASTPLONG_FINAL_QC } from '../../modules/nf-core/fastplong/main'
include { DEHOST                  } from '../../modules/local/dehost/main'

workflow READ_QC_AND_DEHOSTING {

    take:
    ch_samplesheet // channel: samplesheet read in from --input
    outdir

    main:

    // One report per sample and tool for MultiQC: fastp / fastplong from the first
    // pass (it has the figures before and after trimming) and FastQC on the
    // final reads. The other reports are only published.
    def ch_multiqc_files = channel.empty()

    // meta.platform / meta.sample_type come straight from the samplesheet.
    def ch_reads = ch_samplesheet

    //
    // Anchor row list for SAMPLE_SUMMARY - every sample gets a row regardless
    // of which optional stages ran later.
    //
    def ch_sample_manifest = ch_reads
        .map { meta, _reads -> "${meta.id}\t${meta.platform}\t${meta.sample_type}\t${meta.expected_taxid ?: 'NA'}\t${meta.project_id ?: 'NA'}\t${meta.tags ?: 'NA'}" }
        .collectFile(
            name: 'sample_manifest.tsv',
            storeDir: "${outdir}/run_info/pipeline_info",
            sort: true,
            seed: "sample\tplatform\tsample_type\tsamplesheet_expected_taxid\tproject_id\ttags\n",
            newLine: true
        )

    //
    // MODULE: Run FastQC on the raw input reads.
    //
    FASTQC_RAW(ch_reads)

    //
    // Split reads by platform for platform-specific trimming/QC tools.
    //
    def ch_reads_by_platform = ch_reads.branch { meta, _reads ->
        long_reads:  meta.platform == 'nanopore'
        short_reads: meta.platform == 'illumina'
    }

    //
    // MODULE: Run fastp on Illumina paired-end reads
    //
    def fastp_trim_out = FASTP_TRIM(ch_reads_by_platform.short_reads.map { meta, reads -> tuple(meta, reads, []) }, false, false, false)
    ch_multiqc_files = ch_multiqc_files.mix(fastp_trim_out.json)

    //
    // MODULE: Run fastplong on Nanopore single-end reads
    //
    def fastplong_trim_out = FASTPLONG_TRIM(ch_reads_by_platform.long_reads, [], false, false)
    ch_multiqc_files = ch_multiqc_files.mix(fastplong_trim_out.json)

    //
    // Recombine platform-specific trimmed reads into single channels.
    //
    def ch_trimmed   = fastp_trim_out.reads.mix(fastplong_trim_out.reads)

    //
    // MODULE: Dehost - remove host (human) reads by aligning to a host reference
    // and keeping the unmapped reads. This runs early so that every downstream
    // step (and any shared reads) is host-depleted. Toggle with --skip_dehosting.
    //
    def ch_clean_reads    = ch_trimmed
    def ch_dehost_summary = channel.value([])
    if (!params.skip_dehosting) {
        if (!params.dehost_reference) {
            error("Dehosting is enabled but --dehost_reference was not set. Provide a host reference (FASTA or minimap2 .mmi) or run with --skip_dehosting.")
        }
        def ch_host_reference = channel.value(file(params.dehost_reference, checkIfExists: true))
        def dehost_out = DEHOST(ch_trimmed, ch_host_reference, params.dehost_scrub_headers)
        ch_clean_reads = dehost_out.reads

        // .ifEmpty([]): see subworkflows/local/species_id.nf for why -
        // collectFile emits nothing at all if its input is completely empty.
        ch_dehost_summary = dehost_out.stats
            .map { _meta, file -> file }
            .collectFile(
                name: 'dehost_summary.tsv',
                storeDir: "${outdir}/summary/stage_tables",
                sort: { file -> file.name },   // by file name (= sample), not full work-dir path, so row order is stable across runs
                keepHeader: true,   // each file has the header; keep it once
                skip: 1
            )
            .ifEmpty([])
    }

    //
    // Final QC pass on the reads that flow to every downstream analysis -
    // see the measurement-only note above.
    //
    def fastqc_final_out = FASTQC_FINAL(ch_clean_reads)
    ch_multiqc_files = ch_multiqc_files.mix(fastqc_final_out.zip)

    def ch_clean_reads_by_platform = ch_clean_reads.branch { meta, _reads ->
        long_reads:  meta.platform == 'nanopore'
        short_reads: meta.platform == 'illumina'
    }

    def fastp_final_qc_out = FASTP_FINAL_QC(ch_clean_reads_by_platform.short_reads.map { meta, reads -> tuple(meta, reads, []) }, true, false, false)

    def fastplong_final_qc_out = FASTPLONG_FINAL_QC(ch_clean_reads_by_platform.long_reads, [], true, false)

    emit:
    reads          = ch_clean_reads     // tuple(meta, reads) - trimmed + dehosted, ready for downstream analysis
    multiqc_files  = ch_multiqc_files   // tuple(meta, file) - per-sample MultiQC inputs, with meta for per-group reports
    sample_manifest = ch_sample_manifest // path - sample, platform, sample_type, samplesheet_expected_taxid, project_id, tags - anchor row list for SAMPLE_SUMMARY
    dehost_summary  = ch_dehost_summary  // path (or []) - for SAMPLE_SUMMARY
    fastp_json      = fastp_final_qc_out.json // tuple(meta, json) - fastp report on the final (trimmed + dehosted) Illumina reads
    raw_qc_json     = fastp_trim_out.json.mix(fastplong_trim_out.json)             // tuple(meta, json) - fastp / fastplong of the first pass: the bases as sequenced
    final_qc_json   = fastp_final_qc_out.json.mix(fastplong_final_qc_out.json)     // tuple(meta, json) - fastp / fastplong of the final reads, both platforms
}
