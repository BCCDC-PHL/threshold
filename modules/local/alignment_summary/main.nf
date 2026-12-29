process ALIGNMENT_SUMMARY {
    tag "$meta.id"
    label 'process_single'

    conda "${moduleDir}/environment.yml"
    container "${ workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container ?
        'https://depot.galaxyproject.org/singularity/python:3.12' :
        'quay.io/biocontainers/python:3.12' }"

    input:
    tuple val(meta), val(reference), path(wgs), path(alignment), path(isize)   // reference: its accession or file name. alignment / isize optional (staged as '' when absent)

    output:
    tuple val(meta), path("*.alignment_summary.tsv"), emit: summary
    tuple val(meta), path("*.depth.tsv"),             emit: depth, optional: true   // GHRU-style depth table for speccheck; absent when there is no mean depth

    when:
    task.ext.when == null || task.ext.when

    script:
    def prefix        = task.ext.prefix ?: "${meta.id}"
    def alignment_arg = alignment ? "--alignment ${alignment}" : ''
    def isize_arg     = isize     ? "--isize ${isize}"         : ''
    """
    parse_riker.py \\
        --sample ${meta.id} \\
        --platform ${meta.platform} \\
        --reference '${reference}' \\
        --wgs ${wgs} \\
        ${alignment_arg} \\
        ${isize_arg} \\
        --depth-out ${prefix}.depth.tsv > ${prefix}.alignment_summary.tsv
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    printf 'sample\\tplatform\\talignment_reference\\talignment_mean_depth_x\\talignment_median_depth_x\\talignment_ref_bases_at_1x_frac\\talignment_ref_bases_at_10x_frac\\talignment_ref_bases_at_30x_frac\\talignment_ref_bases_at_50x_frac\\talignment_fold_80_penalty\\talignment_reads_aligned_frac\\talignment_median_insert_size_bp\\n' > ${prefix}.alignment_summary.tsv
    printf '%s\\t%s\\t%s\\tNA\\tNA\\tNA\\tNA\\tNA\\tNA\\tNA\\tNA\\tNA\\n' "${meta.id}" "${meta.platform}" "${reference}" >> ${prefix}.alignment_summary.tsv
    printf 'Sample_id\\tRead_type\\tDepth\\n%s\\tshort\\t0\\n' "${meta.id}" > ${prefix}.depth.tsv
    """
}
