//
// Reference genome per isolate sample - used by assembly QC (QUAST genome
// fraction), as the genome-size hint for the assemblers, and by alignment QC
// (minimap2 + riker). Only `isolate` samples get a reference, and nothing is
// resolved or fetched at all when both --skip_assembly and
// --skip_alignment_qc are set.
//
// Source, in priority order:
//   1. the samplesheet's `reference` column - a local FASTA path, used as-is,
//      or an NCBI assembly accession (GCF_/GCA_...), fetched;
//   2. otherwise, the sample's project reference from --project_alignment_refs
//      (same forms; a deliberate choice, so it applies whatever the species
//      check said - see project_refs.nf);
//   3. otherwise, the accession of sylph's top hit, when SPECIES_CHECK found
//      it consistent with the samplesheet (verdict `match`, or `not_checked`
//      when no expected_taxid was given) - never for a `mismatch`.
//
// Fetched genomes (via the NCBI Datasets CLI: FASTA, plus GFF3 annotation
// when NCBI has one, plus metadata reports) are cached by accession in
// --reference_genome_cache_dir (Nextflow storeDir), so each is downloaded
// once across runs. A fetch failure
// degrades gracefully (see conf/modules.config's FETCH_REFERENCE_GENOME
// errorStrategy) - the sample just has no reference. Toggle fetching with
// --skip_reference_genome_fetch; local FASTA paths are used either way.
//

include { FETCH_REFERENCE_GENOME } from '../../modules/local/fetch_reference_genome/main'
include { samplesheetToList      } from 'plugin/nf-schema'
include { parseProjectRefs       } from './project_refs'
include { pickReference          } from './project_refs'
include { isAssemblyAccession    } from './project_refs'
include { parseSpeciesCheck ; speciesCheckValue ; sylphConsistent } from './species_check_table'

// True when a stage that needs a reference is on.
def referenceNeeded() {
    return !(params.skip_assembly && params.skip_alignment_qc)
}

workflow REFERENCE_GENOME {

    take:
    ch_clean_reads     // tuple(meta, reads)
    ch_species_check   // tuple(meta, species_check.tsv) - from SPECIES_ID

    main:

    def project_refs = parseProjectRefs(params.project_alignment_refs ? samplesheetToList(params.project_alignment_refs, "${projectDir}/assets/schema_project_alignment_refs.json") : [])

    def ch_isolates = ch_clean_reads
        .filter { meta, _reads -> meta.sample_type == 'isolate' && referenceNeeded() }
        .map { meta, _reads -> tuple(meta.id, meta) }

    // Observed accession from the species check (sylph's, whichever tool decides
    // the verdict: kraken2 doesn't name a genome), only where it's consistent
    // with the samplesheet - and only if it really is an assembly accession:
    // it comes from a database file name, so it's never treated as a path
    // (only the samplesheet's `reference` column can be a path). Join by
    // meta.id, never on the whole meta map: meta maps captured at different
    // points need not be identical.
    def ch_observed = ch_species_check.map { meta, file ->
        def row = parseSpeciesCheck(file.text)
        def consistent = sylphConsistent(row)
        def accession = speciesCheckValue(row, 'sylph_top_accession')
        if (meta.sample_type == 'isolate' && referenceNeeded() && consistent && accession && !isAssemblyAccession(accession)) {
            log.warn("${meta.id}: species-ID top hit '${accession}' isn't an NCBI assembly accession, so no reference will be fetched for it")
        }
        tuple(meta.id, (consistent && accession && isAssemblyAccession(accession)) ? accession : null)
    }

    def ch_source = ch_isolates
        .join(ch_observed, remainder: true)
        .filter { entry -> entry[1] != null }   // drop species-check rows for non-isolates
        .map { _id, meta, observed -> tuple(meta, pickReference(meta, project_refs, observed)) }
        .branch { _meta, reference ->
            none:      !reference
            accession: isAssemblyAccession(reference)
            fasta:     true
        }

    def ch_local_reference = ch_source.fasta.map { meta, path -> tuple(meta, file(path, checkIfExists: true)) }

    def ch_fetched_reference = channel.empty()
    def ch_fetched_gff       = channel.empty()
    if (!params.skip_reference_genome_fetch && referenceNeeded()) {
        if (!params.reference_genome_cache_dir) {
            error("Reference genome fetch is enabled but --reference_genome_cache_dir was not set. Provide a cache directory or run with --skip_reference_genome_fetch.")
        }
        def fetch_reference_genome_out = FETCH_REFERENCE_GENOME(ch_source.accession.map { _meta, accession -> accession }.unique())

        def ch_reference_by_accession = fetch_reference_genome_out.fasta
            .map { fasta -> tuple(fasta.name.replace('.fasta.gz', ''), fasta) }
        ch_fetched_reference = ch_source.accession
            .map { meta, accession -> tuple(accession, meta) }
            .combine(ch_reference_by_accession, by: 0)
            .map { _accession, meta, fasta -> tuple(meta, fasta) }

        // Same per-accession -> per-sample fan-out for the GFF, which is
        // optional (unannotated assemblies have none), so a sample may have a
        // FASTA but no GFF.
        def ch_gff_by_accession = fetch_reference_genome_out.gff
            .map { gff -> tuple(gff.name.replace('.gff.gz', ''), gff) }
        ch_fetched_gff = ch_source.accession
            .map { meta, accession -> tuple(accession, meta) }
            .combine(ch_gff_by_accession, by: 0)
            .map { _accession, meta, gff -> tuple(meta, gff) }
    }

    emit:
    sample_reference = ch_local_reference.mix(ch_fetched_reference)   // tuple(meta, reference FASTA) - isolates with a reference only
    sample_gff       = ch_fetched_gff                                 // tuple(meta, reference GFF3) - fetched references with NCBI annotation only
}
