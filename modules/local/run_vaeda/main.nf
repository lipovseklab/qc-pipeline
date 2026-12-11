#!/usr/bin/env nextflow

process run_vaeda {

    label 'process_high'
    container "${params.container_dir}/vaeda.sif"

    input:
    path adata
    val batch

    output:
    path 'doublets_vaeda.csv', emit : csv

    script:
    """
    run_vaeda.py --adata ${adata} --batch ${batch}
    """

    stub:
    """
    touch doublets_vaeda.csv
    """
 }
