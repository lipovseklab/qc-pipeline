/*
* Communication stage, one scope: every replicate's LIANA+ results together (edges, resource labels, caveats, ranks,
* agreement), the AnnData with the record, the long tables and the Excel workbook (bin/communication.py finish).
*/
process communication_finish {
    tag "${meta.subset}"
    label 'process_medium'
    container "${params.container_dir}/communication.sif"

    input:
    tuple val(meta), path(scope), path(group_sizes), path(runs, stageAs: 'runs/*'), val(args)
    path resource, stageAs: 'resource/*'
    path adjacency, stageAs: 'adjacency/*'          // [] without an adjacency table
    val settings        // utils_pipeline: communicationSettings (args, in the tuple: communicationFinishArgs)

    output:
    tuple val(meta), path("adata_${meta.record}.h5ad"), emit: adata
    tuple val(meta), path('*.csv.gz'), path("${meta.record}.xlsx"), emit: tables

    script:
    def adj = adjacency ? "--adjacency=${adjacency}" : ''
    """
    communication.py finish --adata=${scope} --runs runs --group-sizes=${group_sizes} --resource=${resource} ${adj} \\
        ${args} --settings '${settings}' --out adata_${meta.record}.h5ad
    """

    stub:
    """
    touch adata_${meta.record}.h5ad ${meta.record}.xlsx
    for t in interactions pairings replicates groups; do touch \$t.csv.gz; done
    """
}
