/*
* Slim inputs for the doublet callers: scDblFinder (all genes, HVGs marked, counts) and vaeda (HVGs only).
*/
process doublets_inputs {
    label 'process_low'
    container "${params.container_dir}/scanpy.sif"

    input:
    tuple val(meta), path(adata)
    val unit

    output:
    path 'scDblFinder_in_*.h5ad',     emit: scdblfinder   // one file per unit
    path 'barcodes.txt',              emit: barcodes
    path 'adata_vaeda_in.h5ad',       emit: vaeda

    script:
    """
    doublets_inputs.py --adata=${adata} --unit=${unit} --hvg-column highly_variable_qc
    """

    stub:
    """
    touch scDblFinder_in_0001.h5ad scDblFinder_in_0002.h5ad barcodes.txt adata_vaeda_in.h5ad
    """
}
