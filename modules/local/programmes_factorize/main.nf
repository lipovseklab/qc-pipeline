/*
* Programmes stage, one scope: one cNMF worker (`cnmf factorize`). The task works in its own folder: the prepared
* folder is copied as links (cp -rs), so the worker writes only its own spectra and never into a shared folder.
* The workers of a scope together run every factorisation of every k.
*/
process programmes_factorize {
    tag "${meta.subset} ${worker + 1}/${workers}"
    label 'process_single'
    container "${params.container_dir}/programmes.sif"

    input:
    tuple val(meta), path(prepared, stageAs: 'prepared'), val(worker), val(workers)

    output:
    tuple val(meta), path('run/cnmf/cnmf_tmp/cnmf.spectra.k_*.iter_*.df.npz'), emit: spectra

    script:
    """
    mkdir run && cp -rs "\$(readlink -f prepared)" run/cnmf
    cnmf factorize --output-dir run --name cnmf --worker-index ${worker} --total-workers ${workers}
    """

    stub:
    """
    mkdir -p run/cnmf/cnmf_tmp && touch run/cnmf/cnmf_tmp/cnmf.spectra.k_2.iter_${worker}.df.npz
    """
}
