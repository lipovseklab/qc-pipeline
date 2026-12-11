#!/usr/bin/env nextflow

process plt_proportion {

    label 'process_single'
    container "${params.container_dir}/utricle-qc.sif"

    input:
    path adata
    val batch
    val descriptor

    output:
    path "plt_proportion_*${descriptor}.png"

    script:
    """
    plt_proportion.py --adata ${adata} --batch ${batch} --descriptor ${descriptor}
    """

    stub:
    """
    touch plt_proportion_stub_${descriptor}.png
    """
}
