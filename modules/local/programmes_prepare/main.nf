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
    programmes.py prepare --adata=${adata} --scope='${meta.scope}' --replicate='${meta.replicate ?: ''}' ${hvgs ? "--hvgs=${hvgs}" : ''} ${args} \\
        --seed ${params.seed}
    """

    stub:      // the grid only when programmes_k sets it (else no k: the selected_k check is skipped)
    def grid = params.programmes_k ? "{\"k\": [${params.programmes_k.join(', ')}]}" : '{}'
    """
    mkdir -p cnmf/cnmf_tmp && echo '${grid}' > cnmf/grid.json
    """
}
