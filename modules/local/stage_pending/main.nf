/*
* Stand-in for a stage that is not built yet (programmes, communication: v2 build steps 5-6). Used only in
* stub runs, so the order of the stages can be tested end to end; a real run stops before it starts
* (utils_pipeline: stagesToRun).
*/

process stage_pending {
    tag "${stage}"
    label 'process_single'
    container "${params.container_dir}/qc.sif"

    input:
    tuple val(meta), path(adata)
    val stage

    output:
    tuple val(meta), path("adata_${stage}${meta.scope ? '_' + meta.scope : ''}.h5ad"), emit: adata

    script:
    """
    echo "The ${stage} stage is not built yet" >&2
    exit 1
    """

    stub:
    """
    touch adata_${stage}${meta.scope ? '_' + meta.scope : ''}.h5ad
    """
}
