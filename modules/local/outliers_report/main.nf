/*
* The QC report: one self-contained HTML page with every QC step, from the stage's AnnData (bin/qc_report.py).
*/
process outliers_report {
    label 'process_low'
    container "${params.container_dir}/cnmf-analysis.sif"    // plotly and jinja2; a slim report image comes in PR 7

    input:
    tuple val(meta), path(adata)
    val args            // names and display settings (utils_pipeline: reportArgs)

    output:
    path 'qc_report.html', emit: html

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
