/*
* The scDblFinder calls of every unit together, in the nuclei's order (bin/doublets_scdblfinder.R join).
*/
process doublets_scdblfinder_join {
    label 'process_single'
    container "${params.container_dir}/doublets.sif"

    input:
    path rds
    path barcodes

    output:
    path 'doublets_scdblfinder.csv', emit: csv
    path 'version_scdblfinder.txt',  emit: version

    script:
    """
    doublets_scdblfinder.R join ${barcodes} ${rds}
    """

    stub:
    """
    touch doublets_scdblfinder.csv
    echo stub > version_scdblfinder.txt
    """
}
