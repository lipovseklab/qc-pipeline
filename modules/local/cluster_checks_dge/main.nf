/*
 * Cluster checks: DGEs between the final clusters on the medoid split's half B (every pair, unique markers, mean
 * log CPM, camera GO BP when a GMT file is given; bin/countsplit_edger.R dge).
 */

process cluster_checks_dge {
    container "${params.container_dir}/r-clustering.sif"
    tag "${meta.tag}"
    publishDir { "${params.outdir}/cnmf/${meta.tag}/cluster_checks" }, mode: 'copy'

    input:
    tuple val(meta), path(pseudobulk), path(nuclei)
    path gmt            // GO BP gene sets for camera; [] for none

    output:
    path '{pairs.csv,pairwise_de.csv.gz,unique_markers.csv,logcpm.csv,fit_info.txt}'
    path 'camera.csv.gz', optional: true

    script:
    def gene_sets = gmt ? gmt : ''
    """
    export NXF_TASK_CPUS=${task.cpus} OPENBLAS_NUM_THREADS=1
    countsplit_edger.R dge ${meta.countsplit_lfc} ${meta.countsplit_fdr} ${meta.countsplit_min_replicates} \\
        ${meta.countsplit_min_nuclei} "${gene_sets}"
    """

    stub:
    """
    touch pairs.csv pairwise_de.csv.gz unique_markers.csv logcpm.csv fit_info.txt camera.csv.gz
    """
}
