/*
 * GEP reliability (step consensus, after consensus): one row per GEP of selected_k, numbered as cNMF numbers them,
 * for the report's programme tab (bin/k_rule.py reliability). Publishes files one by one into gep_checks/, so tables
 * the user put there stay; meta.json keeps their entries and gains 'reliability'. Reads the run folder under a shared
 * lock (consensus rewrites the merged spectra under the exclusive one).
 */

process cnmf_gep_reliability {
    label 'cnmf_consensus'
    container "${params.container_dir}/cnmf_env.sif"
    tag "${meta.tag}"
    publishDir { "${params.outdir}/cnmf/${meta.tag}" }, mode: 'copy'

    input:
    val meta

    output:
    path 'gep_checks/*'

    script:
    def run_dir = file("${params.outdir}/cnmf/${meta.tag}/${meta.run_name}").toAbsolutePath()
    def published_meta = file("${params.outdir}/cnmf/${meta.tag}/gep_checks/meta.json").toAbsolutePath()
    def ks = (meta.k as List).sort(false)
    def i = ks.indexOf(meta.selected_k)
    def prev = i > 0 ? "--previous-k ${ks[i - 1]}" : ''
    def next = (i >= 0 && i < ks.size() - 1) ? "--next-k ${ks[i + 1]}" : ''
    """
    (
        flock -s 9
        k_rule.py reliability \\
            --run-dir ${run_dir} \\
            --name ${meta.run_name} \\
            --selected-k ${meta.selected_k} \\
            --threshold ${meta.threshold} \\
            --neighbour-threshold ${meta.k_rule_threshold} \\
            --cosine ${meta.k_rule_cosine} \\
            --meta ${published_meta} \\
            ${prev} ${next} \\
            --out gep_checks
    ) 9>"${run_dir}/.consensus.lock"
    """

    stub:
    """
    mkdir gep_checks
    echo 'gep,reproducibility' > gep_checks/reliability.csv
    echo '{"selected_k": ${meta.selected_k}, "threshold": ${meta.threshold}}' > gep_checks/reliability.json
    echo '{}' > gep_checks/meta.json
    """
}
