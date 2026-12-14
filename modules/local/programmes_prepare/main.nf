/*
* Programmes stage, one scope: the scope's nuclei (those with a cluster label), its raw counts on the cNMF genes and the
* k grid; `cnmf prepare` into the folder cnmf/ (bin/programmes.py prepare).
*/
process programmes_prepare {
    tag "${meta.subset}"
    label 'process_medium'
    container "${params.container_dir}/programmes.sif"

    input:
    tuple val(meta), path(adata, stageAs: 'input/*')
    path hvgs           // optional gene list (programmes_hvgs; [] = the clusters stage's HVGs)
    val args            // grid settings (utils_pipeline: programmesPrepareArgs)

    output:
    tuple val(meta), path('cnmf'), emit: prepared

    script:
    """
    programmes.py prepare --adata=${adata} --scope='${meta.scope}' ${hvgs ? "--hvgs=${hvgs}" : ''} ${args} \\
        --selected-k ${meta.selected_k} --seed ${params.seed}
    """

    stub:
    """
    mkdir -p cnmf/cnmf_tmp && echo '{}' > cnmf/grid.json
    """
}
