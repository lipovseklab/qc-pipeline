/*
 * Cluster checks, one count split (one seed): split the counts, TopOMetry on half A, and for each candidate start
 * resolution the half-B pseudobulk (cluster x replicate) and the neighbouring cluster pairs (bin/countsplit.py split).
 */

process cluster_checks_split {
    container "${params.container_dir}/utricle-qc.sif"
    tag "${meta.tag} split ${seed}"

    input:
    tuple val(meta), val(seed), path(counts), path(adata)

    output:
    tuple val(meta), val(seed), path("split_${seed}"), emit: split

    script:
    """
    export MPLCONFIGDIR=\$PWD/.matplotlib NUMBA_CACHE_DIR=\$PWD/.numba
    mkdir split_${seed} && cd split_${seed}
    countsplit.py split \\
        --counts ../${counts} --adata ../${adata} \\
        --replicate ${meta.replicate} --theta_groups ${meta.countsplit_theta_groups} \\
        --start ${meta.countsplit_start} --max_start ${meta.countsplit_max_start} \\
        --min_share ${meta.countsplit_min_share} --seed ${seed} --cpus ${task.cpus}
    """

    stub:
    """
    mkdir split_${seed}
    touch split_${seed}/clusters_A.csv.gz split_${seed}/pairs_topo_clusters_ms_res0.6.csv split_${seed}/pb_B_topo_clusters_ms_res0.6.csv.gz split_${seed}/nuclei_topo_clusters_ms_res0.6.csv
    """
}
