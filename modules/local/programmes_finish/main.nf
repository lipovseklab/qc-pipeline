/*
* Programmes stage, one scope: the stage's AnnData (usage, marker and programme scores, gene scores, the record), the
* long tables with a subset column, and the Excel workbook with one tab per GEP (bin/programmes.py finish).
*/
process programmes_finish {
    tag "${meta.subset}"
    label 'process_medium'
    container "${params.container_dir}/programmes.sif"

    input:
    tuple val(meta), path(adata, stageAs: 'in/*'), path(consensus, stageAs: 'in/consensus')
    path resources, stageAs: 'resources/*'      // gene sets: GO GMT, PROGENy, CollecTRI (those the species file names)
    val args            // analysis settings and the resources by role (utils_pipeline: programmesFinishArgs)
    val settings        // the stage settings as JSON, for the record (utils_pipeline: programmesSettings)

    output:
    tuple val(meta), path("adata_${meta.record}.h5ad"), emit: adata
    tuple val(meta), path('*.csv.gz'), path("${meta.record}.xlsx"), emit: tables

    script:
    """
    programmes.py finish --adata=${adata} --consensus in/consensus --scope='${meta.scope}' --subset-name=${meta.subset} \\
        --replicate='${meta.replicate ?: ''}' ${args} --seed ${params.seed} --settings '${settings}' \\
        --out adata_${meta.record}.h5ad
    """

    stub:
    """
    touch adata_${meta.record}.h5ad ${meta.record}.xlsx
    for t in geps gene_scores programme_genes usage_summary enrichment k_rule_steps k_rule_geps; do touch \$t.csv.gz; done
    """
}
