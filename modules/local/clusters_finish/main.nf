/*
* Clusters stage, one scope: the stage's AnnData (log-normalised X, raw counts in layers['counts'], clusters, support,
* colours and record), the long tables with a subset column, and the Excel workbook (bin/clusters.py finish).
*/
process clusters_finish {
    tag "${meta.subset}"
    label 'process_low'
    container "${params.container_dir}/scanpy.sif"

    input:
    // staged in in/: the outputs below have the same names as some inputs
    tuple val(meta), path(adata, stageAs: 'in/*'), path(clusters, stageAs: 'in/*'), path(detected, stageAs: 'in/*'),
          path(combine, stageAs: 'in/*'), path(dge_pairs, stageAs: 'in/*'), path(markers, stageAs: 'in/*'),
          path(camera, stageAs: 'in/*'), path(pairs, stageAs: 'in/*'), path(logcpm, stageAs: 'in/*'),
          path(fit_info, stageAs: 'in/*')
    val settings        // the stage settings as JSON, for the record (utils_pipeline: clustersSettings)

    output:
    tuple val(meta), path("adata_${meta.record}.h5ad"), emit: adata
    tuple val(meta), path('*.csv.gz'), path("${meta.record}.xlsx"), emit: tables

    script:
    """
    clusters.py finish --adata=${adata} --scope='${meta.scope}' --subset-name=${meta.subset} \\
        --clusters ${clusters} --detected ${detected} --combine ${combine} --dge-pairs ${dge_pairs} \\
        --markers ${markers} --camera ${camera} --pair-summary ${pairs} --logcpm ${logcpm} --fit-info ${fit_info} \\
        --settings '${settings}' --out adata_${meta.record}.h5ad
    """

    stub:
    """
    touch adata_${meta.record}.h5ad ${meta.record}.xlsx
    touch dge_pairs.csv.gz dge_markers.csv.gz camera_go.csv.gz pair_summary.csv.gz cluster_logcpm.csv.gz
    """
}
