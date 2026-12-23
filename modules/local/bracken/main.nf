// Bracken on one kraken2 report, through bin/run_bracken.py: it picks the k-mer
// distribution for the reads' length, and keeps the reads Bracken leaves out.
process BRACKEN {
    tag "${meta.id}"
    label 'process_low'

    conda "${moduleDir}/environment.yml"
    container "${ workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container ?
        'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/f3/f30aa99d8d4f6ff1104f56dbacac95c1dc0905578fb250c80f145b6e80703bd1/data':
        'community.wave.seqera.io/library/bracken:3.1--22a4e66ce04c5e01' }"

    input:
    tuple val(meta), path(report), path(fastp_json), path(distributions, stageAs: 'distributions/*')   // distributions: the database's database<length>mers.kmer_distrib files

    output:
    tuple val(meta), path("*.bracken.tsv")       , emit: abundances
    tuple val(meta), path("*.bracken.report.txt"), emit: report
    tuple val("${task.process}"), val('bracken'), eval('bracken -v | cut -f2 -d"v"'), topic: versions, emit: versions_bracken

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    run_bracken.py \\
        --report ${report} \\
        --distributions distributions \\
        --fastp-json ${fastp_json} \\
        --prefix ${prefix} \\
        ${args}
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    touch ${prefix}.bracken.tsv ${prefix}.bracken.report.txt
    """
}
