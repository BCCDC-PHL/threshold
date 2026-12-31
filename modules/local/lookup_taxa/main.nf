process LOOKUP_TAXA {
    tag "$taxdump_name"
    label 'process_single'

    // The species check can't be done without this, and its errors are mistakes in the
    // run's inputs: stop, instead of carrying on without the step (as conf/base.config does).
    errorStrategy 'terminate'

    conda "${moduleDir}/environment.yml"
    container "${ workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container ?
        'https://depot.galaxyproject.org/singularity/python:3.12' :
        'quay.io/biocontainers/python:3.12' }"

    input:
    tuple val(taxdump_name), path(dmp_files, stageAs: 'taxdump/*')   // nodes.dmp, names.dmp and merged.dmp
    val   expected_taxids                                            // the taxids that this run's samples and projects expect
    path  species_groups                                             // group_name,taxid,taxon_name,treated_as_taxid_for_qc
    path  qc_rules, stageAs: 'qc_rules/?/*'                          // QC rules files, for the species that they're for
    path  criteria, stageAs: 'criteria/*'                            // the published criteria for speccheck, likewise
    path  manifest, stageAs: 'manifest.csv?'                         // optional: the species-ID manifest

    output:
    path "taxa.tsv"                                 , emit: taxa
    path "manifest_with_lineages.csv", optional: true, emit: manifest

    when:
    task.ext.when == null || task.ext.when

    script:
    def expected_arg = expected_taxids ? "--expected-taxids ${expected_taxids.join(' ')}" : ''
    def manifest_arg = manifest ? "--manifest ${manifest} --manifest-out manifest_with_lineages.csv" : ''
    """
    lookup_taxa.py \\
        --taxdump taxdump \\
        --species-groups ${species_groups} \\
        --qc-rules ${qc_rules} \\
        --criteria ${criteria} \\
        ${expected_arg} \\
        ${manifest_arg} \\
        --taxa-out taxa.tsv
    """

    stub:
    """
    printf 'taxid\\tcurrent_taxid\\tname\\trank\\tlineage_taxids\\tmerged_taxids\\n' > taxa.tsv
    ${manifest ? "cp ${manifest} manifest_with_lineages.csv" : ''}
    """
}
