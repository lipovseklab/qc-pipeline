/*
 * cNMF: the cells of one subset (obs[column] == value, the `where` conditions, or all cells for the whole dataset),
 * with the parent's own results (GEPs, clusterings, embeddings) set aside under `parent_` (bin/subset.py).
 * Fails if the subset has 0 cells.
 */

process cnmf_subset {
    label 'cnmf_small'
    container "${params.container_dir}/cnmf_env.sif"
    tag "${meta.tag}"
    publishDir { "${params.outdir}/cnmf/${meta.tag}/anndatas" }, pattern: '{adata_*.h5ad,subset_*.json}', mode: 'copy'

    input:
    tuple val(meta), path(adata)

    output:
    tuple val(meta), path("adata_${meta.tag}.h5ad"), emit: adata
    path "subset_${meta.tag}.json"                  // what the subset was made from (main.nf checks it before reusing)

    script:
    // values may hold spaces: the single value is single-quoted for the shell; `where` goes in a JSON file through
    // a quoted heredoc (no shell expansion; main.nf rejects line breaks in values). The file name uses the tag.
    def value = meta.value != null ? "'" + meta.value.toString().replace("'", "'\"'\"'") + "'" : null
    def select = meta.where
        ? "--where where.json"
        : (value != null ? "--metadata ${meta.column} --subset ${value}" : '')
    def whereJson = meta.where ? groovy.json.JsonOutput.toJson(meta.where) : '{}'
    """
    cat > where.json <<'JSON'
    ${whereJson}
    JSON
    cat > subset_${meta.tag}.json <<'JSON'
    ${meta.definition}
    JSON

    subset.py \\
        --counts ${adata} \\
        ${select} \\
        --label ${meta.tag} \\
        --output-dir .
    """

    stub:
    """
    touch adata_${meta.tag}.h5ad
    cat > subset_${meta.tag}.json <<'JSON'
    ${meta.definition}
    JSON
    """
}
