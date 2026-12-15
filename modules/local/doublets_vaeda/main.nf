/*
* vaeda, run within each doublet unit. On the CPU: a GPU test on the paper data ran out of GPU memory.
*/
process doublets_vaeda {
    label 'process_high'
    container "${params.container_dir}/vaeda.sif"

    input:
    path adata
    val unit

    output:
    path 'doublets_vaeda.csv', emit: csv
    path 'version_vaeda.txt',  emit: version

    script:
    """
    doublets_vaeda.py --adata=${adata} --unit=${unit} --seed ${params.seed}
    """

    stub:
    """
    touch doublets_vaeda.csv
    echo stub > version_vaeda.txt
    """
}
