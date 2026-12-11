/*
* CellBender stage (optional): a cell probability and an ambient estimate per barcode, one CellBender run per batch;
* the barcodes above cellbender_min_probability are kept as nuclei. The counts stay raw.
*
*   cellbender: auto          CellBender's own estimates of expected cells and droplets
*   cellbender: <csv>         settings per batch (batch, total_droplets_included, expected_cells)
*   cellbender_h5: <folder>   the outputs of a run done elsewhere (cellbender_<batch>.h5, optional *_metrics.csv)
*/

include { cellbender_batches } from '../../../modules/local/cellbender_batches/main.nf'
include { cellbender_split }   from '../../../modules/local/cellbender_split/main.nf'
include { cellbender_run }     from '../../../modules/local/cellbender_run/main.nf'
include { cellbender_join }    from '../../../modules/local/cellbender_join/main.nf'
include { cellbenderCsv; metricsArg } from '../utils_pipeline/main.nf'

workflow STAGE_CELLBENDER {

    take:
    adata       // channel: [meta, AnnData] with every barcode, after the contract check

    main:
    published = channel.empty()
    def h5s
    def metrics
    def version
    if( params.cellbender_h5 ) {
        // outputs of an earlier CellBender run: read, not rerun
        def dir = params.cellbender_h5.toString().replaceAll('/+$', '')
        // cellbender_<batch>.h5 only: CellBender also writes cellbender_<batch>_filtered.h5 and _posterior.h5,
        // dropped when their cellbender_<batch>.h5 is there too (so a batch may itself end in _filtered)
        h5s     = channel.fromPath("${dir}/cellbender_*.h5", checkIfExists: true).collect().map { fs ->
            def names = fs*.name as Set
            fs.findAll { f ->
                def main_file = f.name.replaceFirst(/_(filtered|posterior)\.h5$/, '.h5')
                main_file == f.name || !names.contains(main_file)
            }
        }
        metrics = channel.fromPath("${dir}/cellbender_*_metrics.csv").collect().ifEmpty([])
        version = channel.value('')
    } else {
        // one run per batch, with the settings of that batch from the CSV (a batch without a row, or a blank
        // value: CellBender's own estimate)
        def batches = cellbender_batches(adata).splitText().map { b -> b.trim() }.filter { b -> b }
        cellbender_split(adata, batches.collect())
        def csv = cellbenderCsv()
        def rows = csv && csv.exists() ? csv.splitCsv(header: true).collectEntries { row -> [row.batch, row] } : [:]
        // the numbers go into the CellBender command, so they must be whole numbers
        rows.each { b, row -> ['total_droplets_included', 'expected_cells'].each { k ->
            if( row[k] && !(row[k] ==~ /\d+/) )
                error "cellbender CSV, batch ${b}: ${k} must be a whole number (found '${row[k]}')" } }
        cellbender_run(cellbender_split.out.split.map { b, f ->
            [b, f, rows[b]?.total_droplets_included ?: null, rows[b]?.expected_cells ?: null] })
        h5s     = cellbender_run.out.h5.map { _b, f -> f }.collect()
        metrics = cellbender_run.out.metrics.map { _b, f -> f }.collect()
        version = cellbender_run.out.version.first().map { f -> f.text.trim() }
        published = published.mix(
            cellbender_run.out.h5.map      { _b, f -> ['cellbender/outputs', f] },
            cellbender_run.out.metrics.map { _b, f -> ['cellbender/outputs', f] },
            cellbender_run.out.report.map  { f -> ['cellbender/reports', f] },
            cellbender_run.out.log.map     { f -> ['cellbender/reports', f] },
        )
    }
    cellbender_join(adata, h5s, metrics, version, metricsArg())
    published = published.mix(cellbender_join.out.adata.map { _meta, f -> ['cellbender/anndatas', f] })

    emit:
    adata     = cellbender_join.out.adata
    published = published
}
