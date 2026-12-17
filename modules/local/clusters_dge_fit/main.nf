/*
* Clusters stage: the cluster DGEs, step 1 of 3. The shared edgeR fit of the final clusters on the medoid split's half
* B, and the table of pairs (bin/clusters_edger.R dge_fit). JOBS: the number of contrasts (every pair, then each
* cluster against the rest), which clusters_dge_chunk runs in chunks of clusters_dge_chunk_size.
*/
process clusters_dge_fit {
    tag "${meta.subset}"
    label 'process_medium'
    container "${params.container_dir}/clusters.sif"

    input:
    tuple val(meta), path(counts), path(samples), path(genes)
    path gmt            // GO BP gene sets for camera; [] for none

    output:
    tuple val(meta), path('dge_fit.rds'), env('JOBS'), emit: fit

    script:
    def gene_sets = gmt ? gmt : ''
    """
    export NXF_TASK_CPUS=${task.cpus} OPENBLAS_NUM_THREADS=1
    clusters_edger.R dge_fit ${params.clusters_lfc} ${params.clusters_fdr} ${params.clusters_min_replicates} \\
        ${params.clusters_min_nuclei} ${params.clusters_max_nuclei} ${params.seed} '${gene_sets}'
    JOBS=\$(cat jobs.txt)
    """

    stub:
    """
    touch dge_fit.rds
    JOBS=5
    """
}
