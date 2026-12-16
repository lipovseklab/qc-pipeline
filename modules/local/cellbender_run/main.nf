/*
* CellBender remove-background on one batch: a cell probability and an ambient estimate per barcode. The settings
* per batch (total droplets, expected cells) come from the cellbender CSV, or CellBender's own estimates.
*/
process cellbender_run {
    tag "${batch}"
    label 'process_gpu'
    container "${params.container_dir}/cellbender.sif"

    input:
    tuple val(batch), path(split), val(total_droplets_included), val(expected_cells)

    output:
    tuple val(batch), path("cellbender_${batch}.h5"),          emit: h5
    tuple val(batch), path("cellbender_${batch}_metrics.csv"), emit: metrics
    path "cellbender_${batch}_report.html",                    emit: report
    path "cellbender_${batch}.log",                            emit: log
    path "version_cellbender.txt",                             emit: version

    script:
    def droplets = total_droplets_included ? "--total-droplets-included ${total_droplets_included}" : ''
    def cells    = expected_cells          ? "--expected-cells ${expected_cells}"                   : ''
    """
    cellbender remove-background \\
        --input=${split} \\
        --output=cellbender_${batch}.h5 \\
        --cuda \\
        --learning-rate ${params.cellbender_learning_rate} \\
        --fpr ${params.cellbender_fpr} \\
        --epochs ${params.cellbender_epochs} \\
        ${droplets} ${cells}
    cellbender --version 2>&1 | tail -n 1 > version_cellbender.txt
    """

    stub:
    """
    touch cellbender_${batch}.h5 cellbender_${batch}_metrics.csv cellbender_${batch}_report.html cellbender_${batch}.log
    echo stub > version_cellbender.txt
    """
}
