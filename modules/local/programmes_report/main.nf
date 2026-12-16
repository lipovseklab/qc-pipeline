/*
* Programmes stage, one scope: the programmes report, one self-contained HTML page (bin/programmes_report.py).
*/
process programmes_report {
    tag "${meta.subset}"
    label 'process_low'
    container "${params.container_dir}/programmes.sif"

    input:
    tuple val(meta), path(adata), path(tables, stageAs: 'tables/*')
    val args            // report settings (utils_pipeline: programmesReportArgs)

    output:
    tuple val(meta), path('programmes_report*.html'), emit: html

    script:
    """
    programmes_report.py --adata=${adata} --tables tables --scope='${meta.scope}' --replicate='${meta.replicate ?: ''}' \\
        --sample='${meta.sample ?: ''}' ${args} \\
        --max-cells ${params.report_max_cells} --version '${workflow.manifest.version}'
    """

    stub:
    """
    touch ${meta.record.replaceFirst('programmes', 'programmes_report')}.html
    """
}
