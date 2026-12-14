/*
* Communication stage, one scope: its labelled nuclei (labels from an obs column, or a CSV joined in), the replicates
* and the groups each one tests (bin/communication.py prepare).
*/
process communication_prepare {
    tag "${meta.subset}"
    label 'process_medium'
    container "${params.container_dir}/communication.sif"

    input:
    // labels: [] without a CSV; whole: the whole data's AnnData, for a subset that takes the whole data's
    // cluster,label CSV ([] otherwise); args: utils_pipeline communicationPrepareArgs (they differ by scope)
    tuple val(meta), path(adata, stageAs: 'in/*'), path(labels, stageAs: 'labels/*'), path(whole, stageAs: 'whole/*'),
        val(args)

    output:
    tuple val(meta), path('scope.h5ad'), path('group_sizes.csv'), emit: scope
    tuple val(meta), path('replicates.txt'), emit: replicates

    script:
    def whole_data = whole ? "--whole-data=${whole}" : ''
    """
    communication.py prepare --adata=${adata} ${whole_data} ${args}
    """

    stub:
    """
    touch scope.h5ad group_sizes.csv
    printf 'rep1\\trep1\\n' > replicates.txt
    """
}
