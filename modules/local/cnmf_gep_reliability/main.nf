/*
 * GEP reliability (step consensus, after consensus): one row per GEP of selected_k, numbered as cNMF numbers them,
 * for the report's programme tab (bin/k_rule.py reliability: reliability.csv, and reliability.json with the k, the
 * CSV's checksum and the report's description). Publishes those two files into gep_checks/; the user's own tables and
 * meta.json there are left alone. Reads the run folder under a shared lock (consensus rewrites the merged spectra
 * under the exclusive one).
 */

process cnmf_gep_reliability {
    label 'cnmf_consensus'
    container "${params.container_dir}/cnmf_env.sif"
    tag "${meta.tag}"
    // overwrite: also from a cached task, as they must describe the active selected_k
    publishDir { "${params.outdir}/cnmf/${meta.tag}" }, mode: 'copy', overwrite: true

    input:
    val meta

    output:
    path 'gep_checks/*'

    script:
    def run_dir = file("${params.outdir}/cnmf/${meta.tag}/${meta.run_name}").toAbsolutePath()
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
            --k ${(meta.k as List).join(' ')} \\
            --out gep_checks
    ) 9>"${run_dir}/.consensus.lock"
    """

    stub:
    """
    mkdir gep_checks
    echo 'gep,reproducibility' > gep_checks/reliability.csv
    echo '{"selected_k": ${meta.selected_k}, "threshold": ${meta.threshold}, "written": "2026-01-01T00:00:00Z", "description": "stub", "reliability.csv sha256": "'\$(sha256sum gep_checks/reliability.csv | cut -d' ' -f1)'"}' > gep_checks/reliability.json
    """
}
