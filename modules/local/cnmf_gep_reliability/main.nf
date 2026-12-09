/*
 * GEP reliability (step consensus, after consensus): one row per GEP of selected_k, numbered as cNMF numbers them,
 * for the report's programme tab (bin/k_rule.py reliability -> gep_checks/reliability.csv, meta.json).
 */

process cnmf_gep_reliability {
    label 'cnmf_consensus'
    container "${params.container_dir}/cnmf_env.sif"
    tag "${meta.tag}"
    publishDir { "${params.outdir}/cnmf/${meta.tag}" }, pattern: 'gep_checks', mode: 'copy'

    input:
    val meta

    output:
    path 'gep_checks'

    script:
    def run_dir = file("${params.outdir}/cnmf/${meta.tag}/${meta.run_name}").toAbsolutePath()
    def ks = (meta.k as List).sort()
    def i = ks.indexOf(meta.selected_k)
    def prev = i > 0 ? "--previous-k ${ks[i - 1]}" : ''
    def next = (i >= 0 && i < ks.size() - 1) ? "--next-k ${ks[i + 1]}" : ''
    """
    k_rule.py reliability \\
        --run-dir ${run_dir} \\
        --name ${meta.run_name} \\
        --selected-k ${meta.selected_k} \\
        --threshold ${meta.threshold} \\
        --cosine ${meta.k_rule_cosine} \\
        ${prev} ${next} \\
        --out gep_checks
    """

    stub:
    """
    mkdir gep_checks
    echo 'gep,reproducibility' > gep_checks/reliability.csv
    """
}
