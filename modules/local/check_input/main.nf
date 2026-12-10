/*
 * Check the input AnnData before anything else runs (bin/check_input.py): barcodes, gene names, the obs columns the
 * step needs, raw counts and mitochondrial genes. Every problem is listed at once; the run stops if there is one.
 * The AnnData is passed on unchanged, so the steps that read it wait for this check. The report is published only
 * when the check passes (Nextflow does not publish a failed task's outputs); on failure the problems are in the error.
 */

process check_input {
    label 'process_single'
    container "${params.container_dir}/utricle-qc.sif"
    publishDir "${params.outdir}/pipeline_info", mode: 'copy', pattern: 'input_check_*.txt'

    input:
    path adata
    val step
    val columns     // obs columns the step needs
    val counts      // x | raw | raw_or_layer: where the step reads counts
    val mito        // true: needs mt- genes

    output:
    path adata, includeInputs: true, emit: adata
    path "input_check_${step}.txt", emit: report

    script:
    """
    check_input.py --adata ${adata} --step ${step} --columns '${columns.join(',')}' --counts ${counts} \\
        ${mito ? '--mito' : ''} --out input_check_${step}.txt
    """

    stub:
    """
    echo "check: stub" > input_check_${step}.txt
    """
}
