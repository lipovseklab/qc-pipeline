#!/usr/bin/env nextflow

process report_stats {

    label 'process_high'    // loads the whole count matrix
    container "${params.container_dir}/utricle-qc.sif"

    input:
    path adata
    val descriptor
    val batch

    output:
    path "report_stats_${descriptor}.csv",       emit: stats
    path "report_stats_${descriptor}_batch.csv", emit: batch_stats, optional: true

    script:
    def batch_arg = batch ? "--batch ${batch}" : ''
    """
    report_stats.py --adata ${adata} --descriptor ${descriptor} ${batch_arg}
    """

    stub:
    """
    touch report_stats_${descriptor}.csv
    touch report_stats_${descriptor}_batch.csv
    """
}
