#!/usr/bin/env nextflow

/*
 * Doublets: the all-gene raw counts with the HVGs marked, for scDblFinder
 */

 process prep_doublets {

    container "${params.container_dir}/utricle-qc.sif"

    input:
    path adata

    output:
    path "adata_scDblFinder_in.h5ad", emit : scDblFinder

    script:
    """
    prep_doublets.py --adata ${adata}
    """

    stub:
    """
    touch adata_scDblFinder_in.h5ad
    """
 }
