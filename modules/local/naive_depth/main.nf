process NAIVE_DEPTH {
    tag "$meta.id"
    label 'process_single'

    conda "${moduleDir}/environment.yml"
    container "${ workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container ?
        'https://depot.galaxyproject.org/singularity/python:3.12' :
        'quay.io/biocontainers/python:3.12' }"

    input:
    tuple val(meta), path(raw_json), path(clean_json), path(reference), val(taxid)   // reference optional (staged empty when absent); taxid may be 'NA'
    path  table

    output:
    tuple val(meta), path("*.naive_depth.tsv"), emit: depth

    when:
    task.ext.when == null || task.ext.when

    script:
    def prefix        = task.ext.prefix ?: "${meta.id}"
    def raw_arg       = raw_json   ? "--raw-json ${raw_json}"     : ''
    def clean_arg     = clean_json ? "--clean-json ${clean_json}" : ''
    def reference_arg = reference  ? "--reference ${reference}"   : ''
    def override_arg  = meta.genome_size ? "--override ${meta.genome_size}" : ''
    def taxid_arg     = taxid && taxid != 'NA' ? "--taxid ${taxid}" : ''
    def table_arg     = table      ? "--table ${table}"           : ''
    """
    naive_depth.py \\
        --sample ${meta.id} \\
        --platform ${meta.platform} \\
        ${raw_arg} \\
        ${clean_arg} \\
        ${override_arg} \\
        ${reference_arg} \\
        ${taxid_arg} \\
        ${table_arg} > ${prefix}.naive_depth.tsv
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    printf 'sample\\tplatform\\traw_bases\\ttrimmed_bases\\tclean_bases\\tnaive_target_size_bp\\tnaive_target_size_source\\tnaive_raw_depth_x\\tnaive_clean_depth_x\\tfastp_duplication_pct\\n' > ${prefix}.naive_depth.tsv
    printf '%s\\t%s\\tNA\\tNA\\tNA\\tNA\\tNA\\tNA\\tNA\\tNA\\n' "${meta.id}" "${meta.platform}" >> ${prefix}.naive_depth.tsv
    """
}
