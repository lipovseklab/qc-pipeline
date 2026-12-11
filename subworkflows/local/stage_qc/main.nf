/*
* QC stage: QC metrics from the species gene sets and the minimal filter, TopOMetry and the QC clusters, then the
* doublet calls (scDblFinder and/or vaeda, within each doublet unit). Nothing is removed after the minimal filter:
* doublets are labelled, and the outliers stage reads the labels.
*/

include { qc_filter }         from '../../../modules/local/qc_filter/main.nf'
include { qc_topometry }      from '../../../modules/local/qc_topometry/main.nf'
include { qc_doublet_inputs } from '../../../modules/local/qc_doublet_inputs/main.nf'
include { qc_scdblfinder }    from '../../../modules/local/qc_scdblfinder/main.nf'
include { qc_vaeda }          from '../../../modules/local/qc_vaeda/main.nf'
include { qc_doublets }       from '../../../modules/local/qc_doublets/main.nf'
include { metricsJson; opts; speciesFile; topometryArgs; doubletUnit } from '../utils_pipeline/main.nf'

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

    // doublets within each unit (default: the batch); either method's call makes a doublet
    def unit = doubletUnit(meta)
    qc_doublet_inputs(qc_topometry.out.adata, unit)
    def run_scdbl = params.qc_doublets in ['scdblfinder', 'both']
    def run_vaeda = params.qc_doublets in ['vaeda', 'both']
    def scdbl_csv = channel.value([])
    def vaeda_csv = channel.value([])
    def versions  = channel.empty()
    if( run_scdbl ) {
        qc_scdblfinder(qc_doublet_inputs.out.scdblfinder, unit)
        scdbl_csv = qc_scdblfinder.out.csv
        versions  = versions.mix(qc_scdblfinder.out.version)
    }
    if( run_vaeda ) {
        qc_vaeda(qc_doublet_inputs.out.vaeda, unit)
        vaeda_csv = qc_vaeda.out.csv
        versions  = versions.mix(qc_vaeda.out.version)
    }
    qc_doublets(qc_topometry.out.adata, scdbl_csv, vaeda_csv, versions.collect(), unit)

    published = channel.empty().mix(
        qc_doublets.out.adata.map { _meta, f -> ['qc/anndatas', f] },
        scdbl_csv.filter { f -> f }.map { f -> ['qc/doublets', f] },
        vaeda_csv.filter { f -> f }.map { f -> ['qc/doublets', f] },
    )

    emit:
    adata     = qc_doublets.out.adata       // [meta, AnnData]
    published = published
}
