/*
 * cNMF: topometry on one subset (bin/topometry.py --cnmf_outputs). Selects the HVGs that cNMF uses and writes the
 * raw counts (genes in >= 3 cells) that cnmf prepare reads, plus the topometry AnnData for the analysis step.
 */

process cnmf_topometry {
    label 'cnmf_topometry'
    container "${params.container_dir}/utricle-qc.sif"
    tag "${meta.tag}"
    // files are named by the label (as before B3b: topometry.py also uses it to name earlier embeddings) and
    // published under the tag
    publishDir { "${params.outdir}/cnmf/${meta.tag}/anndatas" }, pattern: 'adata_topometry_*.h5ad', mode: 'copy',
        saveAs: { _fn -> "adata_topometry_${meta.tag}.h5ad" }
    // the raw counts cnmf prepare reads, so step cnmf can start from what step cluster published
    publishDir { "${params.outdir}/cnmf/${meta.tag}/anndatas" }, pattern: 'counts_*.h5ad', mode: 'copy',
        saveAs: { _fn -> "counts_${meta.tag}.h5ad" }
    // what the subset was made from (main.nf compares it before reusing these files); written after topometry, so a
    // failed run leaves the previous record next to the previous files
    publishDir { "${params.outdir}/cnmf/${meta.tag}/anndatas" }, pattern: 'subset_*.json', mode: 'copy'
    publishDir { "${params.outdir}/cnmf/${meta.tag}" }, pattern: 'hvgs_*.csv', mode: 'copy',
        saveAs: { _fn -> "hvgs_${meta.tag}.csv" }
    publishDir { "${params.outdir}/cnmf/${meta.tag}/topometry" }, pattern: '{*.png,*.pkl}', mode: 'copy'

    input:
    tuple val(meta), path(adata)

    output:
    tuple val(meta), path("counts_${meta.label}.h5ad"), path("hvgs_${meta.label}.csv"), emit: counts
    tuple val(meta), path("adata_topometry_${meta.label}.h5ad"),                     emit: adata
    path "subset_${meta.tag}.json"
    path '*.png', optional: true
    path '*.pkl', optional: true

    script:
    """
    topometry.py \\
        --adata ${adata} \\
        --descriptor ${meta.label} \\
        ${meta.column ? "--metadata ${meta.column}" : ''} \\
        --cnmf_outputs

    cat > subset_${meta.tag}.json <<'JSON'
    ${meta.definition}
    JSON
    """

    stub:
    """
    touch counts_${meta.label}.h5ad hvgs_${meta.label}.csv adata_topometry_${meta.label}.h5ad
    cat > subset_${meta.tag}.json <<'JSON'
    ${meta.definition}
    JSON
    touch pca_variance_ratio_${meta.label}.png topometry_object_${meta.label}.pkl
    """
}
