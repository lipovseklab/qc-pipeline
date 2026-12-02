/*
 * cNMF step cnmf, reusing what step cluster published: check that the published counts, HVGs and topometry AnnData
 * are the files recorded in anndatas/subset_<tag>.json (sha256), so a set left mixed by an interrupted copy, or a
 * file replaced by hand, is not factorized. Runs as a task so the multi-GB files are read on a compute node, not at
 * launch.
 */

process cnmf_reuse_check {
    label 'cnmf_small'
    container "${params.container_dir}/cnmf_env.sif"
    tag "${meta.tag}"

    input:
    tuple val(meta), path(counts, stageAs: 'reuse/*'), path(hvgs, stageAs: 'reuse/*'), path(adata, stageAs: 'reuse/*')

    output:
    val meta, emit: meta

    script:
    def sha = meta.reuse.sha256
    """
    cat > expected.sha256 <<'SHA'
    ${sha.counts}  ${counts}
    ${sha.hvgs}  ${hvgs}
    ${sha.adata}  ${adata}
    SHA
    if ! sha256sum -c expected.sha256; then
        echo "the files published in ${params.outdir}/cnmf/${meta.tag} are not the ones recorded in anndatas/subset_${meta.tag}.json (an interrupted copy, or changed by hand): use recluster: true" >&2
        exit 1
    fi
    """
}
