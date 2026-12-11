/*
* Check the AnnData a run starts from against the first stage's contract (bin/check_contract.py, bin/core/contracts.py):
* the obs columns, embeddings and counts the stage needs, and the species gene sets. Every problem is listed at once and
* the run stops if there is one. The AnnData is passed on unchanged, so the first stage waits for this check.
*/

process check_contract {
    tag "${stage}"
    label 'process_single'
    container "${params.container_dir}/utricle-qc.sif"
    publishDir "${params.outdir}/pipeline_info", mode: 'copy', pattern: 'contract_check_*.txt'

    input:
    tuple val(meta), path(adata)
    val stage
    val args            // the names to check (utils_pipeline: contractArgs), already shell-quoted
    path species        // the species file (assets/species/<name>.yaml, or the user's own)
    path gtf            // optional GTF ([] when not given)

    output:
    tuple val(meta), path(adata, includeInputs: true), emit: adata
    path "contract_check_${stage}.txt",                emit: report

    script:
    """
    check_contract.py --adata='${adata}' ${args} --species=${species} ${gtf ? "--genes-gtf=${gtf}" : ''} \\
        --out contract_check_${stage}.txt
    """

    stub:
    """
    echo "check: stub (${stage})" > contract_check_${stage}.txt
    """
}
