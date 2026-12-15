/*
* The batches of the input AnnData (one per line), read from obs only: CellBender runs once per batch.
*/
process cellbender_batches {
    label 'process_single'
    container "${params.container_dir}/scanpy.sif"

    input:
    tuple val(meta), path(adata)

    output:
    stdout

    script:
    """
    cellbender_batches.py --adata=${adata} --batch-col=${meta.batch}
    """

    stub:
    """
    printf 'stub_batch_1\\nstub_batch_2\\n'
    """
}
