/*
* Clusters stage: count-split clustering of the whole data and of each subset (a scope each), with cluster DGEs and GO.
*
*   prepare (nuclei, genes, TopOMetry on the full counts, dispersion groups) → split × clusters_splits → edgeR pair tests per split,
*   one start resolution at a time, until at least half the splits merge a pair (the later resolutions are not tested)
*   → combine (the rules, the final clusters) → DGEs on the medoid split's half B (one fit, contrasts in chunks)
*   → finish (AnnData, tables, Excel)
*   → report (HTML)
*
* The scopes run side by side. Each writes its own folder: clusters/ for the whole data, clusters_<subset>/ for a
* subset, with anndatas/, tables/, reports/ and topographs/ (the scope's TopOGraph, and the selected split's or every split's).
*/

include { clusters_prepare } from '../../../modules/local/clusters_prepare/main.nf'
include { clusters_split }   from '../../../modules/local/clusters_split/main.nf'
include { CLUSTERS_TEST_RESOLUTION as TEST_RES_1 } from '../clusters_test_resolution/main.nf'
include { CLUSTERS_TEST_RESOLUTION as TEST_RES_2 } from '../clusters_test_resolution/main.nf'
include { CLUSTERS_TEST_RESOLUTION as TEST_RES_3 } from '../clusters_test_resolution/main.nf'
include { CLUSTERS_TEST_RESOLUTION as TEST_RES_4 } from '../clusters_test_resolution/main.nf'
include { clusters_combine } from '../../../modules/local/clusters_combine/main.nf'
include { clusters_dge_fit }     from '../../../modules/local/clusters_dge_fit/main.nf'
include { clusters_dge_chunk }   from '../../../modules/local/clusters_dge_chunk/main.nf'
include { clusters_dge_combine } from '../../../modules/local/clusters_dge_combine/main.nf'
include { clusters_finish }  from '../../../modules/local/clusters_finish/main.nf'
include { clusters_report }  from '../../../modules/local/clusters_report/main.nf'
include { clusterScopes; clustersPrepareArgs; clustersTopometryArgs; clustersGroupsArgs; clustersSplitArgs; clustersCombineArgs; clustersSettings; goGmt; resKey } from '../utils_pipeline/main.nf'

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

    // the merge tests, one start resolution at a time (clusters_resolutions holds at most 4): a scope goes on to the
    // next resolution only if fewer than half its splits merged a pair (its gate), and stops at its start resolution
    def splits = clusters_split.out.split
    def res = params.clusters_resolutions
    def last = res.size()
    TEST_RES_1(splits, prepared.map { m, _f -> [m.subset] }, res[0], resKey(res[0]), n)
    def tested = TEST_RES_1.out.result.map { subset, dirs, found -> [subset, dirs, found || last == 1] }
    def done = tested.filter { _subset, _dirs, stop -> stop }
    if( last > 1 ) {
        def next = tested.filter { _subset, _dirs, stop -> !stop }
        TEST_RES_2(splits, next.map { subset, _dirs, _stop -> [subset] }, res[1], resKey(res[1]), n)
        tested = next.join(TEST_RES_2.out.result)
            .map { subset, before, _stop, dirs, found -> [subset, before + dirs, found || last == 2] }
        done = done.mix(tested.filter { _subset, _dirs, stop -> stop })
    }
    if( last > 2 ) {
        def next = tested.filter { _subset, _dirs, stop -> !stop }
        TEST_RES_3(splits, next.map { subset, _dirs, _stop -> [subset] }, res[2], resKey(res[2]), n)
        tested = next.join(TEST_RES_3.out.result)
            .map { subset, before, _stop, dirs, found -> [subset, before + dirs, found || last == 3] }
        done = done.mix(tested.filter { _subset, _dirs, stop -> stop })
    }
    if( last > 3 ) {
        def next = tested.filter { _subset, _dirs, stop -> !stop }
        TEST_RES_4(splits, next.map { subset, _dirs, _stop -> [subset] }, res[3], resKey(res[3]), n)
        tested = next.join(TEST_RES_4.out.result).map { subset, before, _stop, dirs, _found -> [subset, before + dirs, true] }
        done = done.mix(tested)
    }

    // all splits of a scope together, by subset name, with the test folders of every resolution tested
    def combine_in = prepared.map { m, f -> [m.subset, m, f] }
        .join(bySubset(splits, n))
        .join(done.map { subset, dirs, _stop -> [subset, dirs] })
        .map { _subset, m, f, splits_, tests -> [m, f, splits_, tests] }
    clusters_combine(combine_in, clustersCombineArgs(meta))

    // the cluster DGEs: one shared fit, the contrasts in chunks of clusters_dge_chunk_size (one empty chunk when
    // there are none), then all chunks of a scope together (groupKey: each scope goes on when its chunks are done)
    clusters_dge_fit(clusters_combine.out.dge_input, goGmt())
    def size = params.clusters_dge_chunk_size
    clusters_dge_chunk(clusters_dge_fit.out.fit.flatMap { m, fit, jobs ->
        def count = jobs as int
        def firsts = count ? (1..count).step(size) : [1]
        firsts.collect { first -> [m, fit, first, Math.min(first + size - 1, count), firsts.size()] }
    })
    def chunks = clusters_dge_chunk.out.chunk
        .map { m, k, f -> [groupKey(m.subset, k), f] }
        .groupTuple()
        .map { key, files -> [key.getGroupTarget(), files] }
    clusters_dge_combine(clusters_dge_fit.out.fit.map { m, fit, _jobs -> [m.subset, m, fit] }
        .join(chunks)
        .map { _subset, m, fit, files -> [m, fit, files] })

    def finish_in = prepared.map { m, f -> [m.subset, m, f] }
        .join(clusters_combine.out.clusters.map { m, cl, det, comb -> [m.subset, cl, det, comb] })
        .join(clusters_dge_combine.out.dge.map { m, pairs, markers, camera, summary, logcpm, info ->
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
