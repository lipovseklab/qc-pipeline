/*
* Slim inputs for the doublet callers: scDblFinder (all genes, HVGs marked, counts) and vaeda (HVGs only).
*/
process qc_doublet_inputs {
    label 'process_low'
    container "${params.container_dir}/utricle-qc.sif"

    input:
    tuple val(meta), path(adata)
    val unit

    output:
    path 'adata_scDblFinder_in.h5ad', emit: scdblfinder
    path 'adata_vaeda_in.h5ad',       emit: vaeda

    script:
    """
    prep_doublets.py --adata=${adata} --unit=${unit} --hvg-column highly_variable_qc
    """

    stub:
    """
    touch adata_scDblFinder_in.h5ad adata_vaeda_in.h5ad
    """
}
