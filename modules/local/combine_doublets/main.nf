#!/usr/bin/env nextflow

/*
 * combine results
 */

 process combine_doublets {

    label 'process_low'
    container "${params.container_dir}/utricle-qc.sif"

    input:
    path adata
    path scdblfinder_csv      // [] when scDblFinder did not run
    path vaeda_csv            // [] when vaeda did not run
    val batch_id

    output:
    path 'adata_doublets.h5ad', emit : adata
    path 'doublets_comparison.png', emit : plot

    script:
    def scdbl = scdblfinder_csv ? "--scdblfinder-csv ${scdblfinder_csv}" : ''
    def vaeda = vaeda_csv ? "--vaeda-csv ${vaeda_csv}" : ''
    """
    combine_doublets.py --adata ${adata} ${scdbl} ${vaeda} --batch ${batch_id}
    """

    stub:
    """
    touch adata_doublets.h5ad
    touch doublets_comparison.png
    """
 }
