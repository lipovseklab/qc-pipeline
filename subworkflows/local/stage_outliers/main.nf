/*
* Outliers stage: the outlier rule as labels (reads first, log1p 4 MADs per QC cluster, hard caps; every rule's result
* recorded) and the ambient label per QC cluster. No nucleus is removed: later stages use the nuclei with qc_pass.
*/

include { outliers_flag } from '../../../modules/local/outliers_flag/main.nf'
include { outlierArgs }   from '../utils_pipeline/main.nf'

workflow STAGE_OUTLIERS {

    take:
    adata       // channel: [meta, AnnData] from the doublets stage, or from the contract check

    main:
    outliers_flag(adata, outlierArgs())

    published = channel.empty().mix(
        outliers_flag.out.adata.map  { _meta, f -> ['outliers/anndatas', f] },
        outliers_flag.out.limits.map { f -> ['outliers/tables', f] },
    )

    emit:
    adata     = outliers_flag.out.adata     // [meta, AnnData]
    published = published
}
