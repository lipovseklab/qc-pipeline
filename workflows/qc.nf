/*
* Modules
*/
include { plot_barcode_rank } from '../modules/local/plot_barcode_rank/main.nf'
include { get_batches }       from '../modules/local/get_batches/main.nf'
include { split_adata }       from '../modules/local/split_adata/main.nf'
include { run_cellbender }    from '../modules/local/run_cellbender/main.nf'
include { join_adatas }       from '../modules/local/join_adatas/main.nf'

include { prep_doublets }    from '../modules/local/prep_doublets/main.nf'
include { run_vaeda }        from '../modules/local/run_vaeda/main.nf'
include { run_scDblFinder }  from '../modules/local/run_scdblfinder/main.nf'
include { combine_doublets } from '../modules/local/combine_doublets/main.nf'

include { qc_plots as qc_unfiltered; qc_plots as qc_cellCalling; qc_plots as qc_minFilter } from '../modules/local/qc_plots/main.nf'
include { report_stats as report_unfiltered; report_stats as report_cellCalling; report_stats as report_minFilter } from '../modules/local/report_stats/main.nf'

include { cell_typing }    from '../modules/local/cell_typing/main.nf'
include { minimal_filter } from '../modules/local/minimal_filter/main.nf'
include { run_topometry }  from '../modules/local/run_topometry/main.nf'

include { clustree }         from '../modules/local/clustree/main.nf'
include { combine_clusters } from '../modules/local/combine_clusters/main.nf'

/*
* Workflow
*/
workflow QC {

    take:
    ds      // dataset settings: one entry of run.yaml `datasets:` merged with defaults (see main.nf)
    adata   // the input AnnData, after the input check (main.nf)

    main:

    raw_adata = adata

    /*
    * Cell calling
    */

    // qcplots - unfiltered
    if (!ds.skip_cellbender) {
        qc_unfiltered(
            raw_adata,
            ds.batch,
            'unfiltered'
        )
    }

    // report stats - unfiltered
    if (!ds.skip_cellbender) {
        report_unfiltered(
            raw_adata,
            'unfiltered',
            ds.batch
        )
    }

    // barcode_rank plot
    if (!ds.skip_cellbender) {
        plot_barcode_rank(
            raw_adata,
            ds.batch
        )
    }

    // get batch names as a channel
    if (!ds.skip_cellbender) {
        ch_batches = get_batches(raw_adata, ds.batch)
                        .splitText()
                        .map { b -> b.trim() }
    }

    // split adata by batch (one process per batch)
    if (!ds.skip_cellbender) {
        split_adata(
            raw_adata,
            ch_batches,
            ds.batch
        )
    }

    // load per-batch cellbender settings, or default to null for all batches
    if (!ds.skip_cellbender) {
        ch_cellbender_params = ds.cellbender_csv
            ? channel.fromPath(ds.cellbender_csv)
                .splitCsv(header: true)
                .map { row -> tuple(row.batch, row.total_droplets_included ?: null, row.expected_cells ?: null) }
            : split_adata.out.split_path.map { batch, _path -> tuple(batch, null, null) }
    }

    // run cellbender — (batch, split.h5ad, total_droplets, expected_cells)
    if (!ds.skip_cellbender) {
        run_cellbender(split_adata.out.split_path.join(ch_cellbender_params))
    }

    // re-join split paths with cellbender outputs by batch key
    // -> (batch, split.h5ad, cellbender.h5)
    if (!ds.skip_cellbender) {
        ch_for_join = split_adata.out.split_path
                                        .join(run_cellbender.out.h5)
    }

    // join raw adata with cellbender metadata — collect all batches into lists
    if (!ds.skip_cellbender) {
        join_adatas(
            raw_adata,
            ch_for_join.map { _batch, _split, cb -> cb }.collect()
        )
    }

    // supply either the adata from params or the outputs from the workflow
    ch_cell_calling_adata = ds.skip_cellbender ? raw_adata : join_adatas.out.filtered

    // qcplots - post cell calling
    qc_cellCalling(
        ch_cell_calling_adata,
        ds.batch,
        'cellCalling'
    )

    // report stats - post cell calling
    report_cellCalling(
        ch_cell_calling_adata,
        'cellCalling',
        ds.batch
    )

    // simple cell typing (optional: only with a celltype_csv; it names clusters in the comparison plot)
    if (ds.celltype_csv) {
        cell_typing(
            ch_cell_calling_adata,
            ds.celltype_csv,
            'qc'
        )
    }
    celltype_csv = ds.celltype_csv ? cell_typing.out.csv : []

    /*
    * QC minimal filter
    */
    minimal_filter(
        ch_cell_calling_adata,
        'qc'
    )

    // qcplots - post minimal filter
    qc_minFilter(
        minimal_filter.out,
        ds.batch,
        'minimalFilter'
    )

    // report stats - post minimal filter
    report_minFilter(
        minimal_filter.out,
        'minimalFilter',
        ds.batch
    )

    /*
    * Dimensionality reduction
    */
    run_topometry(
        minimal_filter.out,
        ds.sample,
        'qc'
    )

    /*
    * Clustering & cluster stability
    */
    // cluster comparison plot
    combine_clusters(
        run_topometry.out.adata,
        celltype_csv,
        'qc'
    )

    // clustree of the same clusterings (combine_clusters writes its input table)
    clustree(combine_clusters.out.clustree_input)

    /*
    * Doublet analysis
    */

    // inputs for the doublet methods: all genes with the HVGs marked (scDblFinder), HVGs only (vaeda)
    prep_doublets(run_topometry.out.adata)

    // doublet calls with the method(s) in `doublets`: scdblfinder (default), vaeda or both
    def use_scdbl = ds.doublets in ['scdblfinder', 'both']
    def use_vaeda = ds.doublets in ['vaeda', 'both']
    if (use_scdbl) {
        run_scDblFinder(prep_doublets.out.scDblFinder, ds.batch)
    }
    if (use_vaeda) {
        run_vaeda(prep_doublets.out.vaeda, ds.batch)
    }

    // add the doublet calls to the adata (and doublet_union: a doublet by any method used)
    combine_doublets(
        combine_clusters.out.adata,
        use_scdbl ? run_scDblFinder.out.csv : [],
        use_vaeda ? run_vaeda.out.csv : [],
        ds.batch
    )

    emit:
    /*
    * Cell calling
    */

    // barcode rank plot
    plot_barcode_rank    = ds.skip_cellbender ? channel.empty() : plot_barcode_rank.out.plot

    // adatas
    adata_joined_batches = ds.skip_cellbender ? channel.empty() : join_adatas.out.all

    // all cellbender outputs
    cellbender_h5       = ds.skip_cellbender ? channel.empty() : run_cellbender.out.h5.map      { _batch, path -> path }
    cellbender_report   = ds.skip_cellbender ? channel.empty() : run_cellbender.out.report.map  { _batch, path -> path }
    cellbender_log      = ds.skip_cellbender ? channel.empty() : run_cellbender.out.log.map     { _batch, path -> path }
    cellbender_pdf      = ds.skip_cellbender ? channel.empty() : run_cellbender.out.pdf.map     { _batch, path -> path }
    cellbender_metrics  = ds.skip_cellbender ? channel.empty() : run_cellbender.out.metrics.map { _batch, path -> path }

    /*
    * Doublets
    */

    // adatas
    adata_doublets = combine_doublets.out.adata

    // csvs
    csv_scdblfinder = use_scdbl ? run_scDblFinder.out.csv : channel.empty()
    csv_vaeda       = use_vaeda ? run_vaeda.out.csv : channel.empty()

    // plots
    plot_doublets_comparison = combine_doublets.out.plot

    // session info
    sessionInfo_scdblfinder = use_scdbl ? run_scDblFinder.out.session : channel.empty()

    /*
    * Dimensionality reduction
    */
    plot_topo_pca = run_topometry.out.plt_pca
    plot_topo_geom = run_topometry.out.plt_geometry
    plot_topo_embeddings = run_topometry.out.plt_comparison

    /*
    * Clustering
    */

    // clustree
    plot_clustree = clustree.out.plot

    // combine clusters
    plot_cluster_comparison = combine_clusters.out.plot

    /*
    * QC reporting
    */

    // plots
    qcplots_unfiltered = ds.skip_cellbender ? channel.empty() : qc_unfiltered.out
    qcplots_cellcalling = qc_cellCalling.out
    qcplots_minFilter = qc_minFilter.out

    // stats
    stats_unfiltered        = ds.skip_cellbender ? channel.empty() : report_unfiltered.out.stats
    stats_cellCalling       = report_cellCalling.out.stats
    stats_minFilter         = report_minFilter.out.stats
    batch_stats_unfiltered  = ds.skip_cellbender ? channel.empty() : report_unfiltered.out.batch_stats
    batch_stats_cellCalling = report_cellCalling.out.batch_stats
    batch_stats_minFilter   = report_minFilter.out.batch_stats

    // for chaining into OUTLIERS: all per-stage stats, mixed
    stats_all       = (ds.skip_cellbender ? channel.empty() : report_unfiltered.out.stats)
                        .mix(report_cellCalling.out.stats, report_minFilter.out.stats)
    batch_stats_all = (ds.skip_cellbender ? channel.empty() : report_unfiltered.out.batch_stats)
                        .mix(report_cellCalling.out.batch_stats, report_minFilter.out.batch_stats)
}
