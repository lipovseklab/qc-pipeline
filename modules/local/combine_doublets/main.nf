#!/usr/bin/env nextflow

/*
 * combine results
 */

 process combine_doublets {

    container "${params.container_dir}/utricle-qc.sif"

    input:
    path adata
    path scdblfinder_csv
    val batch_id

    output:
    path 'adata_doublets.h5ad', emit : adata
    path 'doublets_comparison.png', emit : plot

    script:
    """
    combine_doublets.py --adata ${adata} --scdblfinder-csv ${scdblfinder_csv} --batch ${batch_id}
    """

    stub:
    """
    touch adata_doublets.h5ad
    touch doublets_comparison.png
    """
 }
