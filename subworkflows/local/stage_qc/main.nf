/*
* QC stage: QC metrics from the species gene sets, the minimal filter, then TopOMetry and the QC clusters. The minimal
* filter is the only step that removes nuclei. The doublets and outliers stages add labels.
*/

include { qc_filter }    from '../../../modules/local/qc_filter/main.nf'
include { qc_topometry } from '../../../modules/local/qc_topometry/main.nf'
include { metricsJson; opts; speciesFile; topometryArgs } from '../utils_pipeline/main.nf'

workflow STAGE_QC {

    take:
    adata       // channel: [meta, AnnData], nuclei only (CellBender's, or an input already cell-called)
    meta        // the dataset's names (samplesheet)

    main:
    def gtf = params.genes_gtf ? file(params.genes_gtf) : []
    def filter_args = opts([metrics: metricsJson()] +
                           (meta.gene_symbols ? ['gene-symbols': meta.gene_symbols] : [:]))
    qc_filter(adata, speciesFile(), gtf, filter_args)
    qc_topometry(qc_filter.out.adata, topometryArgs())

    published = qc_topometry.out.adata.map { _meta, f -> ['qc/anndatas', f] }
        .mix(qc_topometry.out.topograph.map { _meta, f -> ['qc/topographs', f] })

    emit:
    adata     = qc_topometry.out.adata      // [meta, AnnData]
    published = published
}
