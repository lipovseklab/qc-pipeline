/*
* The outlier rule as labels: per QC cluster, on singlets, each rule's result (qc_<rule>: pass, fail, not tested),
* qc_pass, qc_first_fail and the ambient label. No nucleus is removed.
*/
process outliers_flag {
    label 'process_low'
    container "${params.container_dir}/utricle-qc.sif"

    input:
    tuple val(meta), path(adata)
    val args            // the rule's settings (utils_pipeline: outlierArgs)

    output:
    tuple val(meta), path('adata_outliers.h5ad'), emit: adata
    path 'outliers_limits.csv',                   emit: limits

    script:
    """
    outliers_flag.py --adata=${adata} ${args}
    """

    stub:
    """
    touch adata_outliers.h5ad outliers_limits.csv
    """
}
