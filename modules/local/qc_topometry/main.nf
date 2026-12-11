/*
* TopOMetry on the QC data: the bases and maps, their geometry scores, and the chosen basis and map.
* Leiden QC clusters at each resolution, on the graph of the chosen basis (cluster_qc_res<r>, cluster_qc).
*/
process qc_topometry {
    label 'process_high'
    container "${params.container_dir}/qc.sif"

    input:
    tuple val(meta), path(adata)
    val args            // the TopOMetry settings (utils_pipeline: topometryArgs)

    output:
    tuple val(meta), path('adata_qc.h5ad'), emit: adata

    script:
    def n_jobs = params.qc_n_jobs ?: task.cpus      // qc_n_jobs limits the threads; default: all the task's cores
    """
    topometry.py --adata=${adata} --scope qc ${args} --n-jobs ${n_jobs} --seed ${params.seed} --out adata_qc.h5ad
    """

    stub:
    """
    touch adata_qc.h5ad
    """
}
