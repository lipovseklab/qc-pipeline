/*
* TopOMetry on the QC data: the bases and maps, their geometry scores, and the chosen basis and map.
* Leiden QC clusters at each resolution, on the graph of the chosen basis (cluster_qc_res<r>, cluster_qc).
* The TopOGraph is kept, so the graphs and bases can be used again without a re-run.
*/
process qc_topometry {
    label 'process_high'
    container "${params.container_dir}/scanpy.sif"

    input:
    tuple val(meta), path(adata)
    val args            // the TopOMetry settings (utils_pipeline: topometryArgs)

    output:
    tuple val(meta), path('adata_qc.h5ad'), emit: adata
    tuple val(meta), path('topograph_qc.pkl'), emit: topograph

    script:
    def n_jobs = params.qc_n_jobs ?: task.cpus      // qc_n_jobs limits the threads; default: all the task's cores
    """
    topometry.py --adata=${adata} --scope qc ${args} --n-jobs ${n_jobs} --seed ${params.seed} \
        --save-topograph topograph_qc.pkl --out adata_qc.h5ad
    """

    stub:
    """
    touch adata_qc.h5ad topograph_qc.pkl
    """
}
