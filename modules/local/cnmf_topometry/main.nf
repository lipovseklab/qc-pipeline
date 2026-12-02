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
    // what the subset was made from, and the byte size of each file above (main.nf checks both before reusing these
    // files, so an interrupted copy that leaves old and new files side by side is not reused)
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

    cat > definition.json <<'JSON'
    ${meta.definition}
    JSON
    printf '{"subset": %s, "files": {"counts": %s, "hvgs": %s, "adata": %s}}\\n' "\$(cat definition.json)" \\
        "\$(wc -c < counts_${meta.label}.h5ad)" "\$(wc -c < hvgs_${meta.label}.csv)" \\
        "\$(wc -c < adata_topometry_${meta.label}.h5ad)" > subset_${meta.tag}.json
    """

    stub:
    """
    touch counts_${meta.label}.h5ad hvgs_${meta.label}.csv adata_topometry_${meta.label}.h5ad
    cat > definition.json <<'JSON'
    ${meta.definition}
    JSON
    printf '{"subset": %s, "files": {"counts": %s, "hvgs": %s, "adata": %s}}\\n' "\$(cat definition.json)" \\
        "\$(wc -c < counts_${meta.label}.h5ad)" "\$(wc -c < hvgs_${meta.label}.csv)" \\
        "\$(wc -c < adata_topometry_${meta.label}.h5ad)" > subset_${meta.tag}.json
    touch pca_variance_ratio_${meta.label}.png topometry_object_${meta.label}.pkl
    """
}
