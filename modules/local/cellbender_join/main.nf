/*
* Join CellBender's cell calls and ambient estimates to the input AnnData, by barcode within each batch.
* Keep the nuclei with a cell probability above cellbender_min_probability. The counts stay raw.
*/
process cellbender_join {
    label 'process_high'
    container "${params.container_dir}/scanpy.sif"

    input:
    tuple val(meta), path(adata)
    path h5s, stageAs: 'h5/*'              // cellbender_<batch>.h5, every batch
    path metrics, stageAs: 'metrics/*'     // cellbender_<batch>_metrics.csv ([] when not available)
    val version
    val args            // --metrics and how CellBender ran (utils_pipeline: q() quoted)

    output:
    tuple val(meta), path('adata_cellbender.h5ad'), emit: adata

    script:
    // the files are read through globs, so their names never become part of the command
    def cb_metrics = metrics ? '--cellbender-metrics metrics/*' : ''
    // the version can come from a log file (stage_cellbender): quoted for the shell, as utils_pipeline q() does, and
    // bound with = so that a value that starts with '-' is not read as an option
    def cb_version = "'" + version.toString().replace("'", "'\\''") + "'"
    """
    cellbender_join.py --adata=${adata} --batch=${meta.batch} ${args} --h5 h5/*.h5 ${cb_metrics} \\
        --min-probability ${params.cellbender_min_probability} --version=${cb_version} --seed ${params.seed}
    """

    stub:
    """
    touch adata_cellbender.h5ad
    """
}
