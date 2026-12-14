/*
* Clusters stage, one count split: the edgeR test of each neighbouring pair on half B, at each start resolution
* (bin/clusters_edger.R pairs). Writes tests_<seed>/<res>_edger.csv.
*/
process clusters_test {
    tag "${meta.subset} split ${seed}"
    label 'process_medium'
    container "${params.container_dir}/clusters.sif"

    input:
    tuple val(meta), val(seed), path(split, stageAs: 'in/*')

    output:
    tuple val(meta), val(seed), path("tests_${seed}"), emit: tests

    script:
    """
    mkdir tests_${seed} && cd tests_${seed}
    ln -s ../${split}/*_counts.mtx.gz ../${split}/*_samples.csv ../${split}/*_pairs.csv ../${split}/genes.txt .
    export NXF_TASK_CPUS=${task.cpus} OPENBLAS_NUM_THREADS=1
    clusters_edger.R pairs ${params.clusters_lfc} ${params.clusters_fdr} ${params.clusters_min_replicates} \\
        ${params.clusters_min_nuclei}
    find . -type l -delete
    """

    stub:
    """
    mkdir tests_${seed}
    """
}
