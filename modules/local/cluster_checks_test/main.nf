/*
 * Cluster checks, one count split: the edgeR test of the neighbouring pairs on half B, for each candidate start
 * resolution (bin/countsplit_edger.R pairs).
 */

process cluster_checks_test {
    container "${params.container_dir}/r-clustering.sif"
    tag "${meta.tag} split ${seed}"

    input:
    tuple val(meta), val(seed), path(split, stageAs: 'in/*')

    output:
    tuple val(meta), val(seed), path("split_${seed}"), emit: split

    script:
    """
    cp -rL ${split} split_${seed} && cd split_${seed}
    export NXF_TASK_CPUS=${task.cpus} OPENBLAS_NUM_THREADS=1
    countsplit_edger.R pairs ${meta.countsplit_lfc} ${meta.countsplit_fdr} ${meta.countsplit_min_replicates} ${meta.countsplit_min_nuclei}
    rm -f pb_B_*.csv.gz
    """

    stub:
    """
    mkdir split_${seed}
    touch split_${seed}/clusters_A.csv.gz split_${seed}/edger2_pairs_topo_clusters_ms_res0.6.csv
    """
}
