process SPECIES_CHECK {
    tag "$meta.id"
    label 'process_single'

    conda "${moduleDir}/environment.yml"
    container "${ workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container ?
        'https://depot.galaxyproject.org/singularity/python:3.12' :
        'quay.io/biocontainers/python:3.12' }"

    input:
    tuple val(meta), path(profile), path(kraken2_reports, stageAs: 'kraken2/*'), path(bracken_reports, stageAs: 'bracken/*')   // kraken2 and Bracken reports (one per kraken2 database); [] when the sample has none
    path  manifest, stageAs: 'manifest.csv?'   // accession,...,taxid,species_taxid,species_name[,lineage_taxids] - required when there are expected taxa
    path  project_taxids, stageAs: 'project_expected_taxids.csv?'   // optional: project_id,expected_taxid (one-to-many)
    path  qc_rules, stageAs: 'qc_rules/?/*'                         // the cutoffs: QC rules files, the ones that take precedence last
    path  species_groups, stageAs: 'species_groups.csv?'           // optional: group_name,taxid,taxon_name,treated_as_taxid_for_qc - taxa to pool as one species (E. coli / Shigella)
    path  taxa, stageAs: 'taxa.tsv?'                               // what the NCBI taxonomy says about the expected taxa and the groups' members (LOOKUP_TAXA)

    output:
    tuple val(meta), path("*.species_check.tsv"), emit: result
    // the sylph profile with each pool of same-group hits as ONE row (identical to the profile when nothing is pooled); what speccheck reads
    tuple val(meta), path("*.sylph_pooled.tsv"), emit: pooled_profile

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    def prefix = task.ext.prefix ?: "${meta.id}"
    def kraken2_args = (kraken2_reports ? (kraken2_reports instanceof List ? kraken2_reports : [kraken2_reports]) : []).collect { report -> "--kraken2-report ${report}" }.join(' ')
    def bracken_args = (bracken_reports ? (bracken_reports instanceof List ? bracken_reports : [bracken_reports]) : []).collect { report -> "--bracken-report ${report}" }.join(' ')
    def manifest_arg = manifest ? "--manifest ${manifest}" : ''
    def expected_arg = meta.expected_taxid ? "--expected-taxid ${meta.expected_taxid}" : ''
    // The script applies the precedence: the sample's own expected_taxid,
    // else its project's taxids from project_expected_taxids.csv.
    def dbs_arg      = meta.sylph_dbs ? "--sylph-dbs '${meta.sylph_dbs}'" : ''
    def groups_arg   = species_groups ? "--species-groups ${species_groups}" : ''
    def taxa_arg     = taxa ? "--taxa ${taxa}" : ''
    def project_arg  = project_taxids && meta.project_id ? "--project-id '${meta.project_id}' --project-expected-taxids ${project_taxids}" : ''
    // The cutoffs are assigned first so that the task fails if there is a problem.
    """
    cutoffs=\$(qc_rules.py species-check --project-id '${meta.project_id ?: ''}' --control '${meta.control ?: ''}' --sample-type '${meta.sample_type ?: ''}' --platform ${meta.platform} ${qc_rules})

    check_species.py \\
        --sample ${meta.id} \\
        --platform ${meta.platform} \\
        --sample-type ${meta.sample_type} \\
        --species-id-method ${meta.species_id_method ?: 'sylph'} \\
        ${expected_arg} \\
        ${project_arg} \\
        ${groups_arg} \\
        ${taxa_arg} \\
        --pooled-profile-out ${prefix}.sylph_pooled.tsv \\
        ${dbs_arg} \\
        ${kraken2_args} \\
        ${bracken_args} \\
        \$cutoffs \\
        ${args} \\
        ${manifest_arg} \\
        ${profile} > ${prefix}.species_check.tsv
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    printf 'sample\\tplatform\\tsylph_verdict\\texpected_taxids\\tsylph_top_accession\\tsylph_top_species_taxid\\tsylph_top_species_name\\tsylph_top_adjusted_ani_pct\\tsylph_top_taxonomic_abundance_pct\\tsylph_n_hits\\texpected_taxids_source\\tsylph_matched_taxid\\tsylph_top_sequence_abundance_pct\\tsylph_dbs\\tsylph_classified_pct\\tkraken2_verdict\\tkraken2_matched_taxid\\tkraken2_expected_pct\\tkraken2_classified_pct\\tkraken2_top_taxon\\tkraken2_top_pct\\tkraken2_dbs\\tkraken2_best_db\\tbracken_expected_pct\\tbracken_top_species\\tbracken_top_pct\\tspecies_group\\tspecies_group_canonical_name\\tspecies_group_n_hits\\tspecies_id_method\\tspecies_verdict\\tspecies_top_name\\tspecies_top_pct\\tspecies_top_canonical_name\\tspecies_top_taxid\\tspecies_top_canonical_taxid\\texpected_taxa_names\\tkraken2_min_expected_pct\\tkraken2_min_classified_pct\\tsylph_expected_pct\\tsylph_min_expected_pct\\n' > ${prefix}.species_check.tsv
    printf '%s\\t%s\\tstub\\tNA\\tNA\\tNA\\tNA\\tNA\\tNA\\t0\\tNA\\tNA\\tNA\\tNA\\tNA\\tNA\\tNA\\tNA\\tNA\\tNA\\tNA\\tNA\\tNA\\tNA\\tNA\\tNA\\tNA\\tNA\\t0\\t%s\\tstub\\tNA\\tNA\\tNA\\tNA\\tNA\\tNA\\tNA\\tNA\\tNA\\tNA\\n' "${meta.id}" "${meta.platform}" "${meta.species_id_method ?: 'sylph'}" >> ${prefix}.species_check.tsv
    cp ${profile} ${prefix}.sylph_pooled.tsv
    """
}
