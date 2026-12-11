/*
* The doublet calls joined to the QC AnnData by barcode; `doublet` = either method calls it. Writes the qc stage's
* AnnData.
*/
process qc_doublets {
    label 'process_low'
    container "${params.container_dir}/utricle-qc.sif"

    input:
    tuple val(meta), path(adata)
    path scdblfinder_csv      // [] when scDblFinder did not run
    path vaeda_csv            // [] when vaeda did not run
    path versions
    val unit

    output:
    tuple val(meta), path('adata_qc.h5ad'), emit: adata

    script:
    def scdbl = scdblfinder_csv ? "--scdblfinder-csv=${scdblfinder_csv}" : ''
    def vaeda = vaeda_csv ? "--vaeda-csv=${vaeda_csv}" : ''
    def rate  = params.qc_doublet_rate == null ? '' : "--rate ${params.qc_doublet_rate}"
    """
    combine_doublets.py --adata=${adata} ${scdbl} ${vaeda} --unit=${unit} ${rate} --versions ${versions.join(' ')}
    """

    stub:
    """
    touch adata_qc.h5ad
    """
}
