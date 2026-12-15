/*
* Clusters stage, one count split (one seed) of one scope: half A clustered with TopOMetry on the scope's basis at each
* start resolution; the neighbouring pairs and the half-B counts of their test (bin/clusters.py split).
*/
process clusters_split {
    tag "${meta.subset} split ${seed}"
    label 'process_high'
    container "${params.container_dir}/scanpy.sif"

    input:
    tuple val(meta), path(adata), val(seed)
    val args            // split settings (utils_pipeline: clustersSplitArgs)

    output:
    tuple val(meta), val(seed), path("split_${seed}"), emit: split
    tuple val(meta), val(seed), path("topograph_${meta.subset}_split${seed}.pkl"), emit: topograph, optional: true

    script:
    """
    clusters.py split --adata=${adata} --scope='${meta.scope}' ${args} --split-seed ${seed} \\
        --seed ${params.seed} --cpus ${task.cpus}
    # out of the folder, so the tests and combine do not stage it, and with the scope and seed in its name
    # (none for the PCA basis: it has no TopOGraph)
    if [ -f split_${seed}/topograph.pkl ]; then mv split_${seed}/topograph.pkl topograph_${meta.subset}_split${seed}.pkl; fi
    """

    stub:
    """
    mkdir split_${seed}
    touch split_${seed}/clusters_A.csv.gz topograph_${meta.subset}_split${seed}.pkl
    """
}
