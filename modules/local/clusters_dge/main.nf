/*
* Clusters stage: DGEs between the final clusters on the medoid split's half B: every pair, each cluster against the
* rest, unique markers, mean log CPM, and camera GO when a GMT file is given (bin/clusters_edger.R dge).
*/
process clusters_dge {
    tag "${meta.subset}"
    label 'process_medium'
    container "${params.container_dir}/clusters.sif"

    input:
    tuple val(meta), path(counts), path(samples), path(genes)
    path gmt            // GO BP gene sets for camera; [] for none

    output:
    tuple val(meta), path('dge_pairs.csv.gz'), path('dge_markers.csv.gz'), path('camera_go.csv.gz'),
          path('pair_summary.csv'), path('logcpm.csv'), path('fit_info.txt'), emit: dge

    script:
    def gene_sets = gmt ? gmt : ''
    """
    export NXF_TASK_CPUS=${task.cpus} OPENBLAS_NUM_THREADS=1
    clusters_edger.R dge ${params.clusters_lfc} ${params.clusters_fdr} ${params.clusters_min_replicates} \\
        ${params.clusters_min_nuclei} ${params.clusters_max_nuclei} ${params.seed} '${gene_sets}'
    """

    stub:
    """
    touch dge_pairs.csv.gz dge_markers.csv.gz camera_go.csv.gz pair_summary.csv logcpm.csv fit_info.txt
    """
}
