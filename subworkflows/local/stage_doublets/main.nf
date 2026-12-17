/*
* Doublets stage: scDblFinder and/or vaeda, run within each doublet unit on the qc stage's AnnData. A nucleus is a
* doublet if either method calls it. The stage labels nuclei and removes none. Start here to call doublets again on a
* saved qc AnnData, without a new TopOMetry run.
*/

include { doublets_inputs }      from '../../../modules/local/doublets_inputs/main.nf'
include { doublets_scdblfinder } from '../../../modules/local/doublets_scdblfinder/main.nf'
include { doublets_scdblfinder_join } from '../../../modules/local/doublets_scdblfinder_join/main.nf'
include { doublets_vaeda }       from '../../../modules/local/doublets_vaeda/main.nf'
include { doublets_combine }     from '../../../modules/local/doublets_combine/main.nf'
include { doubletUnit }          from '../utils_pipeline/main.nf'

workflow STAGE_DOUBLETS {

    take:
    adata       // channel: [meta, AnnData] from the qc stage, or from the contract check
    meta        // the dataset's names (samplesheet)

    main:
    def unit = doubletUnit(meta)
    doublets_inputs(adata, unit)
    def scdbl_csv = channel.value([])
    def vaeda_csv = channel.value([])
    def versions  = channel.empty()
    if( params.doublets_method in ['scdblfinder', 'both'] ) {
        // one task per unit; k (its place among the units) comes from the file name, scDblFinder_in_<k>.h5ad
        doublets_scdblfinder(doublets_inputs.out.scdblfinder.flatten()
            .map { f -> [f.baseName.tokenize('_')[-1] as int, f] })
        doublets_scdblfinder_join(doublets_scdblfinder.out.rds.collect(), doublets_inputs.out.barcodes)
        scdbl_csv = doublets_scdblfinder_join.out.csv
        versions  = versions.mix(doublets_scdblfinder_join.out.version)
    }
    if( params.doublets_method in ['vaeda', 'both'] ) {
        doublets_vaeda(doublets_inputs.out.vaeda, unit)
        vaeda_csv = doublets_vaeda.out.csv
        versions  = versions.mix(doublets_vaeda.out.version)
    }
    doublets_combine(adata, scdbl_csv, vaeda_csv, versions.collect(), unit)

    published = channel.empty().mix(
        doublets_combine.out.adata.map { _meta, f -> ['doublets/anndatas', f] },
        scdbl_csv.filter { f -> f }.map { f -> ['doublets/tables', f] },
        vaeda_csv.filter { f -> f }.map { f -> ['doublets/tables', f] },
    )

    emit:
    adata     = doublets_combine.out.adata  // [meta, AnnData]
    published = published
}
