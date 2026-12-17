/*
* Clusters stage: the cluster DGEs, step 3 of 3. The chunks of one scope together: every pair, each cluster against
* the rest, unique markers, mean log CPM, and camera GO when a GMT file is given (bin/clusters_edger.R dge_combine).
* The same files as one task would write.
*/
process clusters_dge_combine {
    tag "${meta.subset}"
    label 'process_medium'
    container "${params.container_dir}/clusters.sif"

    input:
    tuple val(meta), path(fit), path(chunks)

    output:
    tuple val(meta), path('dge_pairs.csv.gz'), path('dge_markers.csv.gz'), path('camera_go.csv.gz'),
          path('pair_summary.csv'), path('logcpm.csv'), path('fit_info.txt'), emit: dge

    script:
    """
    export NXF_TASK_CPUS=${task.cpus} OPENBLAS_NUM_THREADS=1
    clusters_edger.R dge_combine ${params.clusters_lfc} ${params.clusters_fdr} ${params.clusters_min_replicates} \\
        ${params.clusters_min_nuclei}
    """

    stub:
    """
    touch dge_pairs.csv.gz dge_markers.csv.gz camera_go.csv.gz pair_summary.csv logcpm.csv fit_info.txt
    """
}
