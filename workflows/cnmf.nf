/*
* cNMF on one dataset, one chain per entry under `cnmf.subsets` in run.yaml (see main.nf `cnmfRuns`).
*
*   step cluster    subset -> topometry, plus cluster comparison and clustree (choose clusters and the range of k)
*   step cluster_checks  count splits of what step cluster published: TopOMetry on half A, edgeR on half B, the merge
*                   and reproducibility rules, the final clustering and the cluster DGEs (docs/cnmf-reference.md)
*   step cnmf       subset -> topometry -> prepare -> factorize -> combine (+ k selection plot), plus clustree;
*                   subsets whose topometry step cluster published already start at prepare (main.nf `reuse`)
*   step consensus  consensus, for the subsets with a `selected_k`
*   step analysis   GEP analysis, for the subsets with a `selected_k`
*
* cNMF keeps its run folders under <outdir>/cnmf/<tag>/<run_name>, outside the Nextflow work directory, so the
* three steps are separate runs on the same outdir.
*/

include { cnmf_subset          } from '../modules/local/cnmf_subset/main.nf'
include { cnmf_topometry       } from '../modules/local/cnmf_topometry/main.nf'
include { cnmf_reuse_check     } from '../modules/local/cnmf_reuse_check/main.nf'
include { cnmf_prep            } from '../modules/local/cnmf_prep/main.nf'
include { cnmf_factorize       } from '../modules/local/cnmf_factorize/main.nf'
include { cnmf_combine         } from '../modules/local/cnmf_combine/main.nf'
include { cnmf_consensus       } from '../modules/local/cnmf_consensus/main.nf'
include { cnmf_k_rule          } from '../modules/local/cnmf_k_rule/main.nf'
include { cnmf_gep_reliability } from '../modules/local/cnmf_gep_reliability/main.nf'
include { cnmf_analysis        } from '../modules/local/cnmf_analysis/main.nf'
include { cnmf_cluster_compare } from '../modules/local/cnmf_cluster_compare/main.nf'
include { cnmf_clustree        } from '../modules/local/cnmf_clustree/main.nf'
include { cluster_checks_split   } from '../modules/local/cluster_checks_split/main.nf'
include { cluster_checks_test    } from '../modules/local/cluster_checks_test/main.nf'
include { cluster_checks_combine } from '../modules/local/cluster_checks_combine/main.nf'
include { cluster_checks_dge     } from '../modules/local/cluster_checks_dge/main.nf'

// subset and topometry only get the fields they use: Nextflow hashes val inputs, so the whole run settings
// (k, n_iters, stride, ...) would otherwise invalidate their cache whenever one of those changed
def smallMeta(m) {
    [tag: m.tag, column: m.column, value: m.value, where: m.where, label: m.label, definition: m.definition,
     hvgs: m.hvgs]
}

workflow CNMF {

    take:
    runs       // list of run settings (main.nf cnmfRuns)
    adata      // path: the dataset's AnnData (raw counts)
    factorize  // boolean: false for step cluster (stop after topometry, cluster comparison and clustree)

    main:
    ch_runs = channel.fromList(runs)

    ch_input = ch_runs.branch { m ->
        reuse     : m.reuse != null                 // step cluster published subset + topometry: straight to prepare
        fresh     : true                            // subset (or the whole dataset), parent results set aside
    }

    cnmf_subset( ch_input.fresh.map { m -> smallMeta(m) }.combine(adata) )
    // a whole dataset with a given HVG list skips topometry and goes to prepare with the set-aside AnnData
    ch_subset = cnmf_subset.out.adata.branch { sm, _a ->
        direct    : sm.hvgs != null
        topometry : true
    }
    cnmf_topometry( ch_subset.topometry )
    // published files are checked against their recorded checksums before prepare
    cnmf_reuse_check( ch_input.reuse.map { m -> tuple(m, file(m.reuse.counts), file(m.reuse.hvgs), file(m.reuse.adata)) } )

    // the full settings are joined back on the tag
    ch_by_tag = ch_runs.map { m -> tuple(m.tag, m) }
    ch_prep = cnmf_topometry.out.counts
        .map { sm, counts, hvgs -> tuple(sm.tag, counts, hvgs) }
        .join(ch_by_tag)
        .map { _tag, counts, hvgs, m -> tuple(m, counts, hvgs) }
        .mix( ch_subset.direct.map { sm, a -> tuple(sm.tag, a) }.join(ch_by_tag).map { _tag, a, m -> tuple(m, a, file(m.hvgs)) } )
        .mix( cnmf_reuse_check.out.meta.map { m -> tuple(m, file(m.reuse.counts), file(m.reuse.hvgs)) } )
        .filter { _m, _counts, _hvgs -> factorize }
    // the k rule settings are left out, so changing them doesn't invalidate prepare / factorize / combine
    cnmf_prep( ch_prep.map { m, counts, hvgs -> tuple(withoutKRule(m), counts, hvgs) } )

    // chunks of `stride` worker indices per task
    cnmf_factorize( cnmf_prep.out.meta.flatMap { m ->
        (1..m.n_jobs).collate(m.stride).collect { chunk -> tuple(m, chunk) }
    } )

    // each run's combine starts as soon as its own chunks are done
    cnmf_combine( cnmf_factorize.out.meta
        .map { m -> tuple(groupKey(m.tag, m.n_chunks), m) }
        .groupTuple()
        .map { _key, ms -> ms[0] } )

    // cluster comparison and clustree only need the topometry AnnData, so they start as soon as it exists
    ch_topo = cnmf_topometry.out.adata
        .map { sm, a -> tuple(sm.tag, a) }
        .join(ch_by_tag)
        .map { _tag, a, m -> tuple(m, a) }
    cnmf_cluster_compare(ch_topo)
    cnmf_clustree(cnmf_cluster_compare.out.table)

    // k rule over the run's k values, as soon as combine is done (needs two or more k)
    cnmf_k_rule( cnmf_combine.out.meta
        .map { m -> tuple(m.tag, m) }
        .join(ch_by_tag)
        .map { _tag, _m, full -> full }
        .filter { m -> m.k_rule && m.k.size() > 1 } )

    emit:
    combined = cnmf_combine.out.meta
}

// run settings without the k rule's own (prepare, factorize and combine don't use them)
def withoutKRule(m) {
    m.findAll { key, _v -> !key.toString().startsWith('k_rule') }
}

// the settings each split uses: the split (TopOMetry, about an hour) reruns only when one of these changes
def splitMeta(cm) {
    cm.subMap(['tag', 'replicate', 'countsplit_theta_groups', 'countsplit_start', 'countsplit_max_start', 'countsplit_min_share'])
}

// the settings the cluster checks use, so other changes to the run settings don't invalidate their cache
def checksMeta(m) {
    [tag: m.tag, replicate: m.replicate, cluster_color: m.cluster_color] +
        m.findAll { k, _v -> k.toString().startsWith('countsplit_') }
}

workflow CLUSTER_CHECKS {

    take:
    runs     // runs whose subset and topometry step cluster published (m.reuse set; main.nf cnmfRuns)
    gmt      // path: GO BP gene sets for camera, or [] (no camera)

    main:
    // the published files are checked against their recorded sha256 first, as for step cnmf
    cnmf_reuse_check( channel.fromList(runs).map { m -> tuple(m, file(m.reuse.counts), file(m.reuse.hvgs), file(m.reuse.adata)) } )
    ch_inputs = cnmf_reuse_check.out.meta.map { m -> tuple(checksMeta(m), file(m.reuse.counts), file(m.reuse.adata)) }
    ch_splits = ch_inputs.flatMap { cm, counts, adata ->
        (0..<cm.countsplit_splits).collect { seed -> tuple(splitMeta(cm), seed, counts, adata) }
    }
    cluster_checks_split(ch_splits)
    // the tests and later steps get every cluster-check setting back, by subset tag
    ch_test = cluster_checks_split.out.split
        .map { sm, seed, dir -> tuple(sm.tag, seed, dir) }
        .combine( ch_inputs.map { cm, _counts, _adata -> tuple(cm.tag, cm) }, by: 0 )
        .map { _tag, seed, dir, cm -> tuple(cm, seed, dir) }
    cluster_checks_test(ch_test)
    ch_combine = cluster_checks_test.out.split
        .map { cm, _seed, dir -> tuple(groupKey(cm.tag, cm.countsplit_splits), cm, dir) }
        .groupTuple()
        .map { _key, cms, dirs -> tuple(cms[0].tag, cms[0], dirs) }
        .join( ch_inputs.map { cm, counts, adata -> tuple(cm.tag, counts, adata) } )
        .map { _tag, cm, dirs, counts, adata -> tuple(cm, dirs, counts, adata) }
    cluster_checks_combine(ch_combine)
    cluster_checks_dge(cluster_checks_combine.out.pseudobulk, gmt)

    emit:
    labels = cluster_checks_combine.out.labels
}

workflow CNMF_CONSENSUS {

    take:
    runs     // runs with a selected_k

    main:
    cnmf_consensus( channel.fromList(runs) )
    cnmf_gep_reliability( cnmf_consensus.out.meta.filter { m -> m.k_rule } )

    emit:
    consensus = cnmf_consensus.out.meta
}

workflow CNMF_ANALYSIS {

    take:
    runs       // runs with a selected_k, each with `analysis_adata` set (main.nf)
    gmt        // path: GO BP gene sets (bin/fetch_resources.py)
    collectri  // path: CollecTRI network (bin/fetch_resources.py)
    progeny    // path: PROGENy pathway footprints (bin/fetch_resources.py)

    main:
    cnmf_analysis(
        channel.fromList(runs).map { m -> tuple(m, file(m.analysis_adata), m.cluster_labels ? file(m.cluster_labels) : [],
                                                m.cluster_checks ? file(m.cluster_checks) : [], m.gep_checks ? file(m.gep_checks) : []) },
        gmt,
        collectri,
        progeny
    )

    emit:
    analysis = cnmf_analysis.out
}
