/*
* QC stage (with CellBender when it is set): cell calling, minimal filter, doublets, TopOMetry and the QC clusters.
*
* Build step 2 wraps the v1 QC workflow (workflows/qc.nf) so the stage order can be built and tested first; build step
* 3 replaces the inside with the v2 QC code. What goes in and comes out stays the same.
*/

include { QC } from '../../../workflows/qc.nf'

workflow STAGE_QC {

    take:
    ds          // the v1 settings map (utils_pipeline: legacyDataset)
    adata       // channel: [meta, AnnData], after the contract check

    main:
    QC(ds, adata.map { _meta, f -> f }.first())

    // every file the stage keeps, as [folder under outdir, files]; main.nf publishes them all in one place
    published = channel.empty().mix(
        QC.out.adata_doublets.map           { f -> ['qc/anndatas', f] },
        QC.out.adata_joined_batches.map     { f -> ['qc/anndatas', f] },
        QC.out.cellbender_h5.map            { f -> ['qc/anndatas/cellbender', f] },
        QC.out.cellbender_report.map        { f -> ['qc/reports/cellbender', f] },
        QC.out.cellbender_log.map           { f -> ['qc/reports/cellbender', f] },
        QC.out.cellbender_pdf.map           { f -> ['qc/reports/cellbender', f] },
        QC.out.cellbender_metrics.map       { f -> ['qc/reports/cellbender', f] },
        QC.out.csv_scdblfinder.map          { f -> ['qc/csv', f] },
        QC.out.csv_vaeda.map                { f -> ['qc/csv', f] },
        QC.out.sessionInfo_scdblfinder.map  { f -> ['qc/reports/doublets', f] },
        QC.out.stats_all.map                { f -> ['qc/reports/stats', f] },
        QC.out.batch_stats_all.map          { f -> ['qc/reports/stats', f] },
        // plots: replaced by each report's "Download all figures" button in build step 3
        QC.out.plot_barcode_rank.map        { f -> ['qc/plots/cellcalling', f] },
        QC.out.plot_doublets_comparison.map { f -> ['qc/plots/doublets', f] },
        QC.out.plot_cluster_comparison.map  { f -> ['qc/plots/clusters', f] },
        QC.out.plot_clustree.map            { f -> ['qc/plots/clusters', f] },
        QC.out.qcplots_unfiltered.map       { f -> ['qc/plots/filtering', f] },
        QC.out.qcplots_cellcalling.map      { f -> ['qc/plots/filtering', f] },
        QC.out.qcplots_minFilter.map        { f -> ['qc/plots/filtering', f] },
        QC.out.plot_topo_pca.map            { f -> ['qc/plots/topometry', f] },
        QC.out.plot_topo_geom.map           { f -> ['qc/plots/topometry', f] },
        QC.out.plot_topo_embeddings.map     { f -> ['qc/plots/topometry', f] },
    )

    emit:
    adata           = adata.map { meta, _f -> meta }.combine(QC.out.adata_doublets)    // [meta, AnnData]
    stats           = QC.out.stats_all          // per-step counts, read by the outlier stage's summary
    batch_stats     = QC.out.batch_stats_all
    published       = published
}
