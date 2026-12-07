/*
 * Cluster checks, all splits of one subset: the start resolution, the merge and reproducibility rules, the final
 * clustering and its evidence tables, and the half-B pseudobulk of the final clusters (bin/countsplit.py combine).
 */

process cluster_checks_combine {
    container "${params.container_dir}/utricle-qc.sif"
    tag "${meta.tag}"
    publishDir { "${params.outdir}/cnmf/${meta.tag}/cluster_checks" }, mode: 'copy',
        pattern: '{clusters_countsplit.csv,clusters.csv,lineage.csv,merges.csv,merges_per_split.csv,start_resolution.csv,ari.csv,meta.json}'

    input:
    tuple val(meta), path(splits, stageAs: 'splits/*'), path(counts), path(adata)

    output:
    tuple val(meta), path('pb_B_clusters_countsplit.csv.gz'), path('nuclei_per_sample.csv'), emit: pseudobulk
    tuple val(meta), path('clusters_countsplit.csv'), emit: labels
    path '{clusters.csv,lineage.csv,merges.csv,merges_per_split.csv,start_resolution.csv,ari.csv,meta.json}'

    script:
    """
    countsplit.py combine \\
        --splits ${splits} --counts ${counts} --adata ${adata} \\
        --replicate ${meta.replicate} --theta_groups ${meta.countsplit_theta_groups} \\
        --start ${meta.countsplit_start} --max_start ${meta.countsplit_max_start} --min_share ${meta.countsplit_min_share} \\
        --min_jaccard ${meta.countsplit_min_jaccard} --min_found ${meta.countsplit_min_found} \\
        --lfc ${meta.countsplit_lfc} --fdr ${meta.countsplit_fdr} --min_replicates ${meta.countsplit_min_replicates} \\
        --describe ${meta.cluster_color}
    """

    stub:
    """
    touch pb_B_clusters_countsplit.csv.gz nuclei_per_sample.csv clusters_countsplit.csv clusters.csv lineage.csv \\
        merges.csv merges_per_split.csv start_resolution.csv ari.csv meta.json
    """
}
