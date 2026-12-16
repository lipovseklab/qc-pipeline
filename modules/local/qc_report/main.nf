/*
* The QC report: one self-contained HTML page with every QC step, from the stage's AnnData (bin/qc_report.py).
*/
process qc_report {
    label 'process_low'
    container "${params.container_dir}/scanpy.sif"

    input:
    tuple val(meta), path(adata)
    val args            // names and display settings (utils_pipeline: reportArgs)

    output:
    path 'qc_report.html', emit: html, optional: true    // none for an AnnData the qc stage did not make

    script:
    """
    qc_report.py --adata=${adata} --batch=${meta.batch} --sample=${meta.sample} ${args} \\
        --max-cells ${params.report_max_cells} --version '${workflow.manifest.version}'
    """

    stub:
    """
    touch qc_report.html
    """
}
