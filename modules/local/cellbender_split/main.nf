/*
* One batch of the input AnnData, X only (the raw counts the contract check tested), for CellBender.
*/
process cellbender_split {
    tag "${batch}"
    label 'process_high'    // loads the whole count matrix
    container "${params.container_dir}/scanpy.sif"

    input:
    tuple val(meta), path(adata)
    each batch

    output:
    tuple val(batch), path("adata_split_${batch}.h5ad"), emit: split

    script:
    """
    cellbender_split.py --adata=${adata} --batch=${batch} --batch-col=${meta.batch}
    """

    stub:
    """
    touch adata_split_${batch}.h5ad
    """
}
