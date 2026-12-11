/*
* cNMF on one dataset, one chain per entry under `cnmf.subsets` in run.yaml (see main.nf `cnmfRuns`).
*
*   step cluster    subset -> topometry, plus cluster comparison and clustree (choose clusters and the range of k)
*   step cnmf       subset -> topometry -> prepare -> factorize -> combine (+ k selection plot), plus clustree;
*                   subsets whose topometry step cluster published already start at prepare (main.nf `reuse`)
*   step consensus  consensus, for the subsets with a `selected_k`
*   step analysis   GEP analysis, for the subsets with a `selected_k`
*
* v1 code, not run by main.nf: build step 5 rewrites it as the programmes stage. Its count-split cluster checks are
* now the clusters stage (subworkflows/local/stage_clusters).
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
