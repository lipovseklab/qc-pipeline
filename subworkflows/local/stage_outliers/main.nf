/*
* Outliers stage: the outlier rules per QC cluster, then TopOMetry and clusters on the nuclei that pass.
*
* Build step 2 wraps the v1 outlier workflow (workflows/outliers.nf); build step 3 replaces the inside with the
* decided v2 rule (reads first, log1p 4 MADs, hard caps, every failing rule recorded).
*/

include { OUTLIERS } from '../../../workflows/outliers.nf'

workflow STAGE_OUTLIERS {

    take:
    ds              // the v1 settings map (utils_pipeline: legacyDataset)
    adata           // channel: [meta, AnnData] from the QC stage, or from the contract check
    stats           // channel: the QC stage's per-step counts (empty when the run starts here)
    batch_stats

    main:
    OUTLIERS(adata.map { _meta, f -> f }.first(), ds, stats, batch_stats)

    published = channel.empty().mix(
        OUTLIERS.out.adata_outliers.map          { f -> ['outliers/anndatas', f] },
        OUTLIERS.out.adata_cluster.map           { f -> ['outliers/anndatas', f] },
        OUTLIERS.out.topo_object.map             { f -> ['outliers/anndatas', f] },
        OUTLIERS.out.csv_outliers.map            { f -> ['outliers/reports', f] },
        OUTLIERS.out.log_outliers.map            { f -> ['outliers/reports', f] },
        // plots: replaced by each report's "Download all figures" button in build step 3
        OUTLIERS.out.madplots.map                { f -> ['outliers/plots/qc', f] },
        OUTLIERS.out.plot_qc.map                 { f -> ['outliers/plots/qc', f] },
        OUTLIERS.out.plot_stats.map              { f -> ['outliers/plots/qc', f] },
        OUTLIERS.out.plot_stats_batch.map        { f -> ['outliers/plots/qc', f] },
        OUTLIERS.out.plot_filter_summary.map     { f -> ['outliers/plots/qc', f] },
        OUTLIERS.out.plot_proportions.map        { f -> ['outliers/plots/qc', f] },
        OUTLIERS.out.plot_topo_pca.map           { f -> ['outliers/plots/topo', f] },
        OUTLIERS.out.plot_topo_geom.map          { f -> ['outliers/plots/topo', f] },
        OUTLIERS.out.plot_topo_embeddings.map    { f -> ['outliers/plots/topo', f] },
        OUTLIERS.out.plot_clustree.map           { f -> ['outliers/plots/clusters', f] },
        OUTLIERS.out.plot_cluster_comparison.map { f -> ['outliers/plots/clusters', f] },
    )

    emit:
    adata     = adata.map { meta, _f -> meta }.combine(OUTLIERS.out.adata_cluster)     // [meta, AnnData]
    published = published
}
