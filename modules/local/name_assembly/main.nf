process NAME_ASSEMBLY {
    tag "${meta.id}"
    label 'process_single'

    conda "${moduleDir}/environment.yml"
    container "${ workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container ?
        'https://depot.galaxyproject.org/singularity/python:3.12' :
        'quay.io/biocontainers/python:3.12' }"

    input:
    tuple val(meta), path(assembly, stageAs: 'input/*')

    output:
    tuple val(meta), path("${meta.id}.fa"), emit: assembly

    when:
    task.ext.when == null || task.ext.when

    script:
    // Shovill calls every assembly contigs.fa, and QUAST, CheckM2 and BUSCO name
    // their results after the file, so in a report the samples would overwrite
    // each other.
    """
    cp ${assembly} '${meta.id}.fa'
    """

    stub:
    """
    cp ${assembly} '${meta.id}.fa'
    """
}
