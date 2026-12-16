/*
* The doublet calls joined to the AnnData by barcode; `doublet` = either method calls it. Writes the doublets stage's
* AnnData.
*/
process doublets_combine {
    label 'process_low'
    container "${params.container_dir}/scanpy.sif"

    input:
    tuple val(meta), path(adata)
    path scdblfinder_csv      // [] when scDblFinder did not run
    path vaeda_csv            // [] when vaeda did not run
    path versions
    val unit

    output:
    tuple val(meta), path('adata_doublets.h5ad'), emit: adata

    script:
    def scdbl = scdblfinder_csv ? "--scdblfinder-csv=${scdblfinder_csv}" : ''
    def vaeda = vaeda_csv ? "--vaeda-csv=${vaeda_csv}" : ''
    def rate  = params.doublets_rate == null ? '' : "--rate ${params.doublets_rate}"
    """
    doublets_combine.py --adata=${adata} ${scdbl} ${vaeda} --unit=${unit} ${rate} --versions ${versions.join(' ')}
    """

    stub:
    """
    touch adata_doublets.h5ad
    """
}
