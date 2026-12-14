/*
* Communication stage, one scope: the communication report, one self-contained HTML page (bin/communication_report.py).
*/
process communication_report {
    tag "${meta.subset}"
    label 'process_low'
    container "${params.container_dir}/communication.sif"

    input:
    tuple val(meta), path(adata), path(tables, stageAs: 'tables/*')

    output:
    tuple val(meta), path('communication_report*.html'), emit: html

    script:
    """
    communication_report.py --adata=${adata} --tables tables --scope='${meta.scope}' \\
        --version '${workflow.manifest.version}'
    """

    stub:
    """
    touch ${meta.record.replaceFirst('communication', 'communication_report')}.html
    """
}
