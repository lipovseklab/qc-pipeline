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
    // reliability.csv/json always replace what is there (also from a cached task: they must describe the active
    // selected_k); meta.json keeps Nextflow's default, so a cached copy never replaces later edits
    publishDir { "${params.outdir}/cnmf/${meta.tag}" }, pattern: 'gep_checks/reliability.*', mode: 'copy', overwrite: true
    publishDir { "${params.outdir}/cnmf/${meta.tag}" }, pattern: 'gep_checks/meta.json', mode: 'copy'

    input:
    val meta

    output:
    path 'gep_checks/*'

    script:
    def run_dir = file("${params.outdir}/cnmf/${meta.tag}/${meta.run_name}").toAbsolutePath()
    def published_meta = file("${params.outdir}/cnmf/${meta.tag}/gep_checks/meta.json").toAbsolutePath()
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
            --k ${(meta.k as List).join(' ')} \\
            --out gep_checks
    ) 9>"${run_dir}/.consensus.lock"
    """

    stub:
    """
    mkdir gep_checks
    echo 'gep,reproducibility' > gep_checks/reliability.csv
    echo '{"selected_k": ${meta.selected_k}, "threshold": ${meta.threshold}, "reliability.csv sha256": "'\$(sha256sum gep_checks/reliability.csv | cut -d' ' -f1)'"}' > gep_checks/reliability.json
    echo '{}' > gep_checks/meta.json
    """
}
