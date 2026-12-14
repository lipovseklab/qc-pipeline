/*
* Communication stage: LIANA+ ligand-receptor analysis between labelled groups, for each scope that has labels (the
* whole data with `labels`; a subset with its own labels, or `labels`).
*
*   prepare (labelled nuclei, replicates, groups tested) → run (LIANA+, one task per replicate)
*   → finish (edges, resource labels, caveats, agreement; AnnData, tables, Excel) → report (HTML)
*
* Each scope writes its own folder: communication/ for the whole data, communication_<subset>/ for a subset, with
* anndatas/, tables/ and reports/.
*/

include { communication_prepare } from '../../../modules/local/communication_prepare/main.nf'
include { communication_run }     from '../../../modules/local/communication_run/main.nf'
include { communication_finish }  from '../../../modules/local/communication_finish/main.nf'
include { communication_report }  from '../../../modules/local/communication_report/main.nf'
include { communicationScopes; communicationResource; communicationPrepareArgs; communicationRunArgs;
          communicationFinishArgs; communicationSettings } from '../utils_pipeline/main.nf'

workflow STAGE_COMMUNICATION {

    take:
    adata       // channel: [meta, AnnData]: one per scope from the programmes stage, or one from the contract check

    main:
    // one AnnData per labelled scope: the programmes stage gives each scope its own (a scope without labels is left
    // out); a start from communication gives one AnnData for every labelled scope
    def scopes = communicationScopes()
    def scoped = adata.flatMap { m, f ->
        def mine = m.containsKey('scope') ? scopes.findAll { s -> s.scope == m.scope } : scopes
        mine.collect { s -> [m + s, f] }
    }
    def resource = communicationResource()
    def adjacency = params.communication_adjacency ? file(params.communication_adjacency) : []

    // a subset that takes the whole data's labels CSV also gets the whole data's AnnData: a cluster,label CSV names the
    // whole data's clusters, and a subset's own AnnData (from the programmes stage) has only cluster_<subset>. At a
    // start from communication there is one AnnData, which has them.
    def whole = adata.filter { m, _f -> !m.scope }.map { _m, f -> f }
    communication_prepare(scoped.combine(whole).map { m, f, w ->
        [m, f, m.labels_csv ? file(m.labels) : [], m.labels_csv && !m.own && m.scope && w != f ? w : [],
         communicationPrepareArgs(m)]
    })

    // one LIANA task per replicate of each scope (prepare lists the replicates that have two groups to compare, one
    // a line: a unique file-safe name, a tab, the replicate)
    def per_replicate = communication_prepare.out.scope
        .join(communication_prepare.out.replicates)
        .flatMap { m, scope, _sizes, reps ->
            reps.readLines().findAll { line -> line }.collect { line ->
                def (name, rep) = line.split('\t', 2)
                [m, scope, rep, name]
            }
        }
    communication_run(per_replicate, resource, per_replicate.map { m, _s, _r, _n -> communicationRunArgs(m) }.first())

    // every replicate of a scope together, by subset name
    def finish_in = communication_prepare.out.scope.map { m, scope, sizes -> [m.subset, m, scope, sizes] }
        .join(communication_run.out.liana.map { m, f -> [m.subset, f] }.groupTuple())
        .map { _subset, m, scope, sizes, files -> [m, scope, sizes, files.flatten(), communicationFinishArgs(m)] }
    communication_finish(finish_in, resource, adjacency, communicationSettings())

    def report_in = communication_finish.out.adata.map { m, f -> [m.subset, m, f] }
        .join(communication_finish.out.tables.map { m, csvs, _xlsx -> [m.subset, csvs] })
        .map { _subset, m, f, csvs -> [m, f, csvs] }
    communication_report(report_in)

    published = channel.empty().mix(
        communication_finish.out.adata.map  { m, f -> ["${m.folder}/anndatas", f] },
        communication_finish.out.tables.map { m, csvs, xlsx -> ["${m.folder}/tables", [csvs, xlsx].flatten()] },
        communication_report.out.html.map   { m, f -> ["${m.folder}/reports", f] },
    )

    emit:
    adata     = communication_finish.out.adata    // [meta + scope, AnnData], one per labelled scope
    published = published
}
