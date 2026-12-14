/*
* Programmes stage, one scope: the prepared folder and every worker's spectra, linked into one cNMF folder; then
* `cnmf combine`, the k rule over the grid, the density threshold of each k, and `cnmf consensus` at the chosen k
* (bin/programmes.py consensus).
*/
process programmes_consensus {
    tag "${meta.subset}"
    label 'process_medium'
    container "${params.container_dir}/programmes.sif"

    input:
    tuple val(meta), path(prepared, stageAs: 'prepared'), path(spectra, stageAs: 'spectra/*'), val(selected_k)  // 0 = the k rule
    val args            // k rule and consensus settings (utils_pipeline: programmesConsensusArgs)

    output:
    tuple val(meta), path('consensus'), emit: consensus

    script:
    """
    mkdir run && cp -rs "\$(readlink -f prepared)" run/cnmf
    for f in spectra/*; do ln -s "\$(readlink -f "\$f")" run/cnmf/cnmf_tmp/; done
    programmes.py consensus --run run ${args} --selected-k ${selected_k} --out consensus
    """

    stub:
    """
    mkdir consensus && echo '{}' > consensus/consensus.json
    """
}
