/*
* Clusters stage: the cluster DGEs, step 2 of 3. Contrasts <first> to <last> of one scope, from the shared fit
* (bin/clusters_edger.R dge_chunk), in parallel over the task's cores. `chunks` is the scope's number of chunks, so
* clusters_dge_combine starts as soon as the scope's chunks are done.
*/
process clusters_dge_chunk {
    tag "${meta.subset} ${first}-${last}"
    label 'process_medium'
    container "${params.container_dir}/clusters.sif"

    input:
    tuple val(meta), path(fit), val(first), val(last), val(chunks)

    output:
    tuple val(meta), val(chunks), path('dge_chunk_*.rds'), emit: chunk

    script:
    """
    export NXF_TASK_CPUS=${task.cpus} OPENBLAS_NUM_THREADS=1
    clusters_edger.R dge_chunk ${params.clusters_lfc} ${params.clusters_fdr} ${params.clusters_min_replicates} \\
        ${params.clusters_min_nuclei} ${first} ${last}
    """

    stub:
    """
    touch dge_chunk_${String.format('%08d', first as int)}.rds
    """
}
