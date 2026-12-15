/*
* Clusters stage, all splits of one scope: the start resolution, the merge and reproducibility rules, the final
* clusters, their lineage and support, and the medoid split's half-B counts of the final clusters for the DGEs
* (bin/clusters.py combine).
*/
process clusters_combine {
    tag "${meta.subset}"
    label 'process_low'
    container "${params.container_dir}/scanpy.sif"

    input:
    tuple val(meta), path(adata), path(splits, stageAs: 'splits/*'), path(tests, stageAs: 'tests/*')
    val args            // rule settings (utils_pipeline: clustersCombineArgs)

    output:
    tuple val(meta), path('clusters.csv'), path('detected.csv.gz'), path('combine.json'), emit: clusters
    tuple val(meta), path('dge_counts.mtx.gz'), path('dge_samples.csv'), path('genes.txt'), emit: dge_input
    tuple val(meta), path('{merge_tests.csv.gz,splits.csv.gz,splits_summary.csv,ari.csv,clusters_summary.csv,lineage.csv}'), emit: tables
    tuple val(meta), env('MEDOID'), emit: medoid

    script:
    """
    clusters.py combine --adata=${adata} --scope='${meta.scope}' --subset-name=${meta.subset} ${args} \\
        --splits ${splits} --tests ${tests} --seed ${params.seed}
    MEDOID=\$(python3 -c "import json; print(json.load(open('combine.json'))['medoid split'])")
    """

    stub:
    """
    touch clusters.csv detected.csv.gz combine.json dge_counts.mtx.gz dge_samples.csv genes.txt
    touch merge_tests.csv.gz splits.csv.gz splits_summary.csv ari.csv clusters_summary.csv lineage.csv
    MEDOID=${params.seed}
    """
}
