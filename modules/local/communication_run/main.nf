/*
* Communication stage: LIANA+ rank_aggregate on one replicate of one scope (bin/communication.py run).
*/
process communication_run {
    tag "${meta.subset} ${replicate}"
    label 'process_medium'
    container "${params.container_dir}/communication.sif"

    input:
    tuple val(meta), path(scope), val(replicate), val(name)   // name: prepare's file-safe, unique name of the replicate
    path resource, stageAs: 'resource/*'
    val args            // utils_pipeline: communicationRunArgs

    output:
    tuple val(meta), path("liana_*.csv.gz"), emit: liana

    script:
    """
    communication.py run --adata=${scope} --replicate='${replicate.toString().replace("'", "'\\''")}' \\
        --resource=${resource} ${args} --n-jobs ${task.cpus} --out liana_${name}.csv.gz
    """

    stub:
    """
    touch liana_${name}.csv.gz
    """
}
