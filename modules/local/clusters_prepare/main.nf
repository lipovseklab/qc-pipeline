/*
* Clusters stage, one scope: its nuclei (qc_pass, then the subset) and genes (bin/clusters.py prepare), then TopOMetry
* on the full counts (bin/topometry.py): the scope's basis, graph and map, and its TopOGraph; then the dispersion groups
* of the count split (bin/clusters.py groups: Leiden on that graph, or the clusters_dispersion_groups column). The
* clusters come from the count splits.
*/
process clusters_prepare {
    tag "${meta.subset}"
    label 'process_high'
    container "${params.container_dir}/scanpy.sif"

    input:
    tuple val(meta), path(adata, stageAs: 'input/*')
    val prepare_args    // nuclei and genes settings (utils_pipeline: clustersPrepareArgs)
    val args            // TopOMetry settings (utils_pipeline: clustersTopometryArgs)
    val groups_args     // dispersion groups settings (utils_pipeline: clustersGroupsArgs)

    output:
    tuple val(meta), path("scope_${meta.subset}.h5ad"), emit: adata
    tuple val(meta), path("topograph_${meta.subset}.pkl"), emit: topograph

    script:
    def where = groovy.json.JsonOutput.toJson(meta.where ?: [:])
    """
    clusters.py prepare --adata=${adata} --scope='${meta.scope}' --where='${where}' ${prepare_args} \\
        --out prepared.h5ad
    topometry.py --adata=prepared.h5ad --scope='${meta.scope}' --uns-key=${meta.record} --resolutions='' ${args} \\
        --n-jobs ${task.cpus} --seed ${params.seed} --save-topograph topograph_${meta.subset}.pkl \\
        --out topometry.h5ad
    clusters.py groups --adata=topometry.h5ad --scope='${meta.scope}' ${groups_args} --seed ${params.seed} \\
        --out scope_${meta.subset}.h5ad
    rm prepared.h5ad topometry.h5ad
    """

    stub:
    """
    touch scope_${meta.subset}.h5ad topograph_${meta.subset}.pkl
    """
}
