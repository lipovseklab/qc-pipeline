/*
 * GEP analysis of one subset after consensus: merges the GEP usages into the AnnData, top genes, the genes of each GEP
 * (membership rule), PROGENy + GO BP + CollecTRI enrichment, DGE by cluster and the figures (docs/conventions.md).
 * Writes <outdir>/cnmf/<tag>/<analysis_dir>/.
 */

process cnmf_analysis {
    label 'cnmf_analysis'
    container "${params.container_dir}/cnmf-analysis.sif"
    tag "${meta.tag}"
    publishDir { "${params.outdir}/cnmf/${meta.tag}" }, mode: 'copy'

    input:
    tuple val(meta), path(adata), path(labels, stageAs: 'labels/*'),   // labels: [] without cluster_labels
          path(cluster_checks, stageAs: 'checks/clusters'),            // report check tables: [] without
          path(gep_checks, stageAs: 'checks/geps')
    path gmt
    path collectri
    path progeny

    output:
    path "${meta.analysis_dir}"

    script:
    def run_dir = file("${params.outdir}/cnmf/${meta.tag}/${meta.run_name}").toAbsolutePath()
    """
    # matplotlib / numba want writable cache folders; the container's home may not be
    export MPLCONFIGDIR=\$PWD/.matplotlib NUMBA_CACHE_DIR=\$PWD/.numba

    # what started this run, for the call record written next to the outputs
    cat > nextflow_info.txt <<'NXF_INFO'
command: ${workflow.commandLine}
run name: ${workflow.runName}
session id: ${workflow.sessionId}
pipeline version: ${workflow.manifest.version}
git revision: ${workflow.revision ?: 'none (local copy)'}
git commit: ${workflow.commitId ?: 'none (local copy)'}
script revision: ${workflow.scriptId}
launch directory: ${workflow.launchDir}
project directory: ${workflow.projectDir}
NXF_INFO

    gep_analysis.py \\
        --adata ${adata} \\
        --run_dir ${run_dir} \\
        --run_name ${meta.run_name} \\
        --k ${meta.selected_k} \\
        --threshold ${meta.threshold} \\
        --gmt '${gmt}' \\
        --collectri '${collectri}' \\
        --progeny '${progeny}' \\
        --sample ${meta.tag} \\
        --out ${meta.analysis_dir} \\
        --projection ${meta.projection} \\
        ${labels ? "--cluster_labels ${labels}" : ''} \\
        --clusters ${meta.clusters} \\
        --age ${meta.age} \\
        ${meta.summary_cols ? "--summary_cols '${meta.summary_cols.join(',')}'" : ''} \\
        --min_cells ${meta.min_cells} \\
        --n_top_genes ${meta.n_top_genes} \\
        --membership_genes ${meta.membership_genes} \\
        --membership_r2 ${meta.membership_r2} \\
        --membership_rho ${meta.membership_rho} \\
        --geps_per_page ${meta.geps_per_page} \\
        ${meta.replicate ? "--replicate ${meta.replicate}" : ''} \\
        ${meta.batch ? "--batch ${meta.batch}" : ''} \\
        ${meta.celltype_group ? "--celltype_group ${meta.celltype_group}" : ''} \\
        --superplot_max_points ${meta.superplot_max_points} \\
        ${meta.superplot_genes ? '--superplot_genes' : ''} \\
        ${meta.report ? '' : '--no_report'} \\
        ${cluster_checks ? "--cluster_checks ${cluster_checks}" : ''} \\
        ${gep_checks ? "--gep_checks ${gep_checks}" : ''} \\
        --report_cells ${meta.report_cells} \\
        --formats ${meta.formats} \\
        --nextflow_info nextflow_info.txt
    """

    stub:
    """
    mkdir -p ${meta.analysis_dir}/figures ${meta.analysis_dir}/csvs
    touch ${meta.analysis_dir}/csvs/top${meta.n_top_genes}_genes.csv
    echo "${labels ? "--cluster_labels ${labels}" : ''}" > ${meta.analysis_dir}/analysis_call.txt   # tests read it
    echo "${cluster_checks ? "--cluster_checks ${cluster_checks}" : ''} ${gep_checks ? "--gep_checks ${gep_checks}" : ''}" > ${meta.analysis_dir}/checks_call.txt
    """
}
