/*
* Clusters stage, one scope: its nuclei (qc_pass, then the subset) and genes (bin/clusters.py prepare), then TopOMetry
* on the full counts (bin/topometry.py): the scope's basis, graph and map, and its TopOGraph. No Leiden here: the
* clusters come from the count splits.
*/
process clusters_prepare {
    tag "${meta.subset}"
    label 'process_high'
    container "${params.container_dir}/qc.sif"

    input:
    tuple val(meta), path(adata, stageAs: 'input/*')
    val args            // TopOMetry settings (utils_pipeline: clustersTopometryArgs)

    output:
    tuple val(meta), path("scope_${meta.subset}.h5ad"), emit: adata
    tuple val(meta), path("topograph_${meta.subset}.pkl"), emit: topograph

    script:
    def where = groovy.json.JsonOutput.toJson(meta.where ?: [:])
    """
    clusters.py prepare --adata=${adata} --scope='${meta.scope}' --where='${where}' \\
        --min-cells ${params.clusters_min_cells} --out prepared.h5ad
    topometry.py --adata=prepared.h5ad --scope='${meta.scope}' --uns-key=${meta.record} --resolutions='' ${args} \\
        --n-jobs ${task.cpus} --seed ${params.seed} --save-topograph topograph_${meta.subset}.pkl \\
        --out scope_${meta.subset}.h5ad
    rm prepared.h5ad
    """

    stub:
    """
    touch scope_${meta.subset}.h5ad topograph_${meta.subset}.pkl
    """
}
