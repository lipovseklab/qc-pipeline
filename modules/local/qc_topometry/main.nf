/*
* TopOMetry on the QC data: the bases and maps, their geometry scores, the chosen basis and map, and the Leiden QC
* clusters at each resolution on the basis graph (cluster_qc_res<r>, cluster_qc).
*/
process qc_topometry {
    label 'process_high'
    container "${params.container_dir}/utricle-qc.sif"

    input:
    tuple val(meta), path(adata)
    val args            // the TopOMetry settings (utils_pipeline: topometryArgs)

    output:
    tuple val(meta), path('adata_topometry_qc.h5ad'), emit: adata

    script:
    """
    topometry.py --adata=${adata} --scope qc ${args} --n-jobs ${task.cpus} --seed ${params.seed}
    """

    stub:
    """
    touch adata_topometry_qc.h5ad
    """
}
