#!/usr/bin/env nextflow

/*
 * Doublets: inputs for scDblFinder (all genes, HVGs marked) and vaeda (HVGs only)
 */

 process prep_doublets {

    label 'process_low'
    container "${params.container_dir}/utricle-qc.sif"

    input:
    path adata

    output:
    path "adata_scDblFinder_in.h5ad", emit : scDblFinder
    path "adata_vaeda_in.h5ad", emit : vaeda

    script:
    """
    prep_doublets.py --adata ${adata}
    """

    stub:
    """
    touch adata_scDblFinder_in.h5ad
    touch adata_vaeda_in.h5ad
    """
 }
