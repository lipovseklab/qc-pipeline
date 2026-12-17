/*
* Clusters stage, one start resolution of one scope, after its tests in every split: whether at least half the splits
* merge a pair (bin/clusters.py gate). If so, it is the start resolution and no later resolution is tested.
*/
process clusters_gate {
    tag "${subset} ${res}"
    label 'process_single'
    container "${params.container_dir}/scanpy.sif"

    input:
    tuple val(subset), val(res), val(resolution), path(tests, stageAs: 'tests/*')

    output:
    tuple val(subset), env('FOUND'), emit: found

    script:
    """
    FOUND=\$(clusters.py gate --resolution ${resolution} --tests ${tests})
    """

    stub:
    """
    FOUND=false
    """
}
