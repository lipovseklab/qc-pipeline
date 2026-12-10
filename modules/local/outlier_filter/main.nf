#!/usr/bin/env nextflow

process outlier_filter {

    label 'process_low'
    container "${params.container_dir}/utricle-qc.sif"

    input:
    path adata
    val clusters
    val doublets
    val descriptor
    val mito_max
    val mito_mad_floor

    output:
    path "plt_mads*${descriptor}.png", emit : madplots
    path "outliers_${descriptor}.csv", emit : csv
    path "adata_final_filter_${descriptor}.h5ad", emit : adata
    path "outliers_${descriptor}.log", emit : log

    script:
    """
    outlier_filter.py --adata ${adata} --clusters ${clusters} --doublets ${doublets} --descriptor ${descriptor} --mito_max ${mito_max} --mito_mad_floor ${mito_mad_floor}
    """

    stub:
    """
    touch plt_mads_stub_${descriptor}.png
    touch outliers_${descriptor}.csv
    touch adata_final_filter_${descriptor}.h5ad
    touch outliers_${descriptor}.log
    """
}
