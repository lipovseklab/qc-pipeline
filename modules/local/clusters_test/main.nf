/*
* Clusters stage, one count split at one start resolution: the edgeR test of each neighbouring pair on half B
* (bin/clusters_edger.R pairs). Writes tests_<seed>_<res>/<res>_edger.csv.
*/
process clusters_test {
    tag "${meta.subset} split ${seed} ${res}"
    label 'process_medium'
    container "${params.container_dir}/clusters.sif"

    input:
    tuple val(meta), val(seed), path(split, stageAs: 'in/*'), val(res)

    output:
    tuple val(meta), val(seed), path("tests_${seed}_${res}"), emit: tests

    script:
    """
    mkdir tests_${seed}_${res} && cd tests_${seed}_${res}
    ln -s ../${split}/${res}_counts.mtx.gz ../${split}/${res}_samples.csv ../${split}/${res}_pairs.csv ../${split}/genes.txt .
    export NXF_TASK_CPUS=${task.cpus} OPENBLAS_NUM_THREADS=1
    clusters_edger.R pairs ${params.clusters_lfc} ${params.clusters_fdr} ${params.clusters_min_replicates} \\
        ${params.clusters_min_nuclei}
    find . -type l -delete
    """

    stub:
    """
    mkdir tests_${seed}_${res}
    """
}
