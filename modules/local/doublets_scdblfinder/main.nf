/*
* scDblFinder on one doublet unit (one task per unit), with the expected rate when doublets_rate is set. The calls
* are the same as one run over all units (bin/doublets_scdblfinder.R).
*/
process doublets_scdblfinder {
    tag "${stream}"
    label 'process_single'
    container "${params.container_dir}/doublets.sif"

    input:
    tuple val(stream), path(adata)

    output:
    path 'doublets_scdblfinder_*.rds', emit: rds

    script:
    def rate = params.doublets_rate == null ? 'NA' : params.doublets_rate
    """
    doublets_scdblfinder.R unit ${adata} ${params.seed} ${stream} ${rate}
    """

    stub:
    """
    touch doublets_scdblfinder_${String.format('%04d', stream as int)}.rds
    """
}
