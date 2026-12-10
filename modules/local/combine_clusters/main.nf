#!/usr/bin/env nextflow

process combine_clusters {

    label 'process_low'
    container "${params.container_dir}/utricle-qc.sif"

    input:
    path adata
    path celltype_csv         // simple_cell_types_*.csv, or [] without a celltype_csv
    val descriptor            // qc or postqc: the suffix of earlier labels replaced by new ones

    output:
    path 'cluster_comparison_on_embedding.png', emit : plot
    path "adata_clusters.h5ad", emit : adata
    tuple path('cluster_table.csv'), path('clustree_series.txt'), emit : clustree_input

    script:
    def ctype = celltype_csv ? "--celltype-csv ${celltype_csv}" : ''
    """
    combine_clusters.py --adata ${adata} ${ctype} --descriptor ${descriptor}
    """

    stub:
    """
    printf 'cell,topo_clusters_ms_res0.2\nc1,0\n' > cluster_table.csv
    printf 'topo_ms\ttopo_clusters_ms_res\tTopometry - multiscale latent space\n' > clustree_series.txt
    touch cluster_comparison_on_embedding.png
    touch adata_clusters.h5ad
    """
 }
