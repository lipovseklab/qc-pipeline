/*
* QC metrics from the species gene sets (pct_mito, pct_rrna, ...), then the minimal filter (nuclei with too few genes,
* genes in too few nuclei). The nuclei and reads before and after go into uns['qc']['steps'].
*/
process qc_filter {
    label 'process_low'
    container "${params.container_dir}/scanpy.sif"

    input:
    tuple val(meta), path(adata)
    path species
    path gtf            // [] when not given
    val args            // --metrics, --gene-symbols (utils_pipeline: q() quoted)

    output:
    tuple val(meta), path('adata_qc_filter.h5ad'), emit: adata

    script:
    """
    qc_filter.py --adata=${adata} --batch=${meta.batch} --species=${species} ${gtf ? "--genes-gtf=${gtf}" : ''} \\
        ${args} --min-genes ${params.qc_min_genes} --min-cells ${params.qc_min_cells_per_gene}
    """

    stub:
    """
    touch adata_qc_filter.h5ad
    """
}
