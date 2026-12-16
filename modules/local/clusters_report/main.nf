/*
* Clusters stage, one scope: the clusters report, one self-contained HTML page (bin/clusters_report.py).
*/
process clusters_report {
    tag "${meta.subset}"
    label 'process_low'
    container "${params.container_dir}/scanpy.sif"

    input:
    tuple val(meta), path(adata), path(tables, stageAs: 'tables/*')

    output:
    tuple val(meta), path('clusters_report*.html'), emit: html

    script:
    """
    clusters_report.py --adata=${adata} --tables tables --scope='${meta.scope}' --replicate='${meta.replicate ?: ''}' \\
        --sample='${meta.sample ?: ''}' --max-cells ${params.report_max_cells} --version '${workflow.manifest.version}'
    """

    stub:
    """
    touch ${meta.record.replaceFirst('clusters', 'clusters_report')}.html
    """
}
