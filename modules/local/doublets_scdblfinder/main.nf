/*
* scDblFinder, run within each doublet unit (samples = unit), with the expected rate when doublets_rate is set.
*/
process doublets_scdblfinder {
    label 'process_high_memory'
    container "${params.container_dir}/r-clustering.sif"

    input:
    path adata
    val unit

    output:
    path 'doublets_scdblfinder.csv', emit: csv
    path 'version_scdblfinder.txt',  emit: version

    script:
    def rate = params.doublets_rate == null ? 'NA' : params.doublets_rate
    """
    doublets_scdblfinder.R ${adata} ${unit} ${task.cpus} ${params.seed} ${rate}
    """

    stub:
    """
    touch doublets_scdblfinder.csv
    echo stub > version_scdblfinder.txt
    """
}
