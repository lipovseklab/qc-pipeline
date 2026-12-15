/*
* Clusters stage: count-split clustering of the whole data and of each subset (a scope each), with cluster DGEs and GO.
*
*   prepare (nuclei, genes, TopOMetry on the full counts, dispersion groups) → split × clusters_splits → edgeR pair tests per split
*   → combine (the rules, the final clusters) → DGEs on the medoid split's half B → finish (AnnData, tables, Excel)
*   → report (HTML)
*
* The scopes run side by side. Each writes its own folder: clusters/ for the whole data, clusters_<subset>/ for a
* subset, with anndatas/, tables/, reports/ and topographs/ (the scope's TopOGraph, and the selected split's or every split's).
*/

include { clusters_prepare } from '../../../modules/local/clusters_prepare/main.nf'
include { clusters_split }   from '../../../modules/local/clusters_split/main.nf'
include { clusters_test }    from '../../../modules/local/clusters_test/main.nf'
include { clusters_combine } from '../../../modules/local/clusters_combine/main.nf'
include { clusters_dge }     from '../../../modules/local/clusters_dge/main.nf'
include { clusters_finish }  from '../../../modules/local/clusters_finish/main.nf'
include { clusters_report }  from '../../../modules/local/clusters_report/main.nf'
include { clusterScopes; clustersPrepareArgs; clustersTopometryArgs; clustersGroupsArgs; clustersSplitArgs; clustersCombineArgs; clustersSettings; goGmt } from '../utils_pipeline/main.nf'

workflow STAGE_CLUSTERS {

    take:
    adata       // channel: [meta, AnnData] from the outliers stage, or from the contract check
    meta        // the dataset's names (samplesheet)

    main:
    def n = params.clusters_splits
    def scoped = adata.flatMap { m, f -> clusterScopes().collect { s -> [m + s, f] } }
    clusters_prepare(scoped, clustersPrepareArgs(meta), clustersTopometryArgs(), clustersGroupsArgs(meta))
    def prepared = clusters_prepare.out.adata

    clusters_split(prepared.flatMap { m, f -> (0..<n).collect { i -> [m, f, params.seed + i] } },
                   clustersSplitArgs(meta))
    clusters_test(clusters_split.out.split)

    // all splits of a scope together, by subset name
    def combine_in = prepared.map { m, f -> [m.subset, m, f] }
        .join(bySubset(clusters_split.out.split, n))
        .join(bySubset(clusters_test.out.tests, n))
        .map { _subset, m, f, splits, tests -> [m, f, splits, tests] }
    clusters_combine(combine_in, clustersCombineArgs(meta))
    clusters_dge(clusters_combine.out.dge_input, goGmt())

    def finish_in = prepared.map { m, f -> [m.subset, m, f] }
        .join(clusters_combine.out.clusters.map { m, cl, det, comb -> [m.subset, cl, det, comb] })
        .join(clusters_dge.out.dge.map { m, pairs, markers, camera, summary, logcpm, info ->
              [m.subset, pairs, markers, camera, summary, logcpm, info] })
        .map { _subset, m, f, cl, det, comb, pairs, markers, camera, summary, logcpm, info ->
               [m, f, cl, det, comb, pairs, markers, camera, summary, logcpm, info] }
    clusters_finish(finish_in, clustersSettings())

    // the report reads the scope's AnnData and every table of the scope
    def report_in = clusters_finish.out.adata.map { m, f -> [m.subset, m, f] }
        .join(clusters_finish.out.tables.map { m, csvs, _xlsx -> [m.subset, csvs] })
        .join(clusters_combine.out.tables.map { m, files -> [m.subset, files] })
        .map { _subset, m, f, csvs, files -> [m, f, csvs + files] }
    clusters_report(report_in)

    // TopOGraphs: the scope's own, and the selected (medoid) split's, or every split's (clusters_save_topographs: all)
    def split_topographs = clusters_split.out.topograph
        .map { m, seed, f -> [m.subset, m, seed, f] }
        .combine(clusters_combine.out.medoid.map { m, medoid -> [m.subset, medoid as int] }, by: 0)
        .filter { _subset, _m, seed, _f, medoid -> params.clusters_save_topographs == 'all' || seed == medoid }
        .map { _subset, m, _seed, f, _medoid -> ["${m.folder}/topographs", f] }

    published = channel.empty().mix(
        clusters_finish.out.adata.map  { m, f -> ["${m.folder}/anndatas", f] },
        clusters_finish.out.tables.map { m, csvs, xlsx -> ["${m.folder}/tables", csvs + [xlsx]] },
        clusters_combine.out.tables.map { m, files -> ["${m.folder}/tables", files] },
        clusters_prepare.out.topograph.map { m, f -> ["${m.folder}/topographs", f] },
        clusters_report.out.html.map { m, f -> ["${m.folder}/reports", f] },
        split_topographs,
    )

    emit:
    adata     = clusters_finish.out.adata     // [meta + scope, AnnData], one per scope
    published = published
}

// [subset, [folders]] once all n splits of a subset are in (a size, so each scope goes on as soon as its splits are done)
def bySubset(ch, int n) {
    ch.map { m, _seed, dir -> [m.subset, dir] }.groupTuple(size: n)
}
