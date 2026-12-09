/*
 * k rule (step cnmf, after combine): rebuilds the consensus at every k of the run and counts the new reliable GEPs per
 * step of the grid (bin/k_rule.py grid). Suggests a k; selected_k stays the user's choice. Reads the run folder only,
 * under a shared lock (consensus rewrites the merged spectra under the exclusive one).
 */

process cnmf_k_rule {
    label 'cnmf_consensus'
    container "${params.container_dir}/cnmf_env.sif"
    tag "${meta.tag}"
    // overwrite: a resumed run that reuses this cached task restores its own results (Nextflow's default keeps the
    // files a later run published)
    publishDir { "${params.outdir}/cnmf/${meta.tag}" }, pattern: 'k_rule', mode: 'copy', overwrite: true

    input:
    val meta

    output:
    path 'k_rule'

    script:
    def run_dir = file("${params.outdir}/cnmf/${meta.tag}/${meta.run_name}").toAbsolutePath()
    """
    (
        flock -s 9
        k_rule.py grid \\
            --run-dir ${run_dir} \\
            --name ${meta.run_name} \\
            --k ${meta.k.join(' ')} \\
            --r ${meta.k_rule_reproducibility.join(' ')} \\
            --threshold ${meta.k_rule_threshold} \\
            --cosine ${meta.k_rule_cosine} \\
            --out k_rule
    ) 9>"${run_dir}/.consensus.lock"
    """

    stub:
    """
    mkdir k_rule
    echo '{"k requested": [${meta.k.join(', ')}], "k used": [${meta.k.join(', ')}]}' > k_rule/k_rule.json
    """
}
