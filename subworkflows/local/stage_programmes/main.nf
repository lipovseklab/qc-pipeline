/*
* Programmes stage: cNMF gene expression programmes (GEPs) of the whole data and of each subset (a scope each).
*
*   prepare (nuclei, cNMF genes, k grid) → factorize (programmesWorkers() cNMF workers, each in its own folder)
*   → consensus (the k rule, the density threshold of each k, the consensus at the chosen k)
*   → finish (AnnData, tables, Excel) → report (HTML)
*
* The scopes run side by side. Each writes its own folder: programmes/ for the whole data, programmes_<subset>/ for a
* subset, with anndatas/, tables/ and reports/. Nothing is written outside a task's own folder: the consensus task
* links the prepared folder and every worker's spectra into one cNMF folder.
*/

include { programmes_prepare }   from '../../../modules/local/programmes_prepare/main.nf'
include { programmes_factorize } from '../../../modules/local/programmes_factorize/main.nf'
include { programmes_consensus } from '../../../modules/local/programmes_consensus/main.nf'
include { programmes_finish }    from '../../../modules/local/programmes_finish/main.nf'
include { programmes_report }    from '../../../modules/local/programmes_report/main.nf'
include { programmesScopes; programmesWorkers; programmesPrepareArgs; programmesConsensusArgs; programmesFinishArgs;
          programmesReportArgs; programmesResources; programmesSettings; programmesSelectedK;
          checkSelectedKInGrid } from '../utils_pipeline/main.nf'

workflow STAGE_PROGRAMMES {

    take:
    adata       // channel: [meta, AnnData]: one per scope from the clusters stage, or one from the contract check

    main:
    // one AnnData per scope: the clusters stage gives each scope its own; a start from programmes gives one AnnData for
    // every scope (its nuclei: those with the scope's cluster label)
    def scopes = programmesScopes()
    def scoped = adata.flatMap { m, f ->
        m.containsKey('scope') ? [[m + scopes.find { s -> s.scope == m.scope }, f]]
                               : scopes.collect { s -> [m + s, f] }
    }
    def hvgs = params.programmes_hvgs ? file(params.programmes_hvgs) : []
    programmes_prepare(scoped, hvgs, programmesPrepareArgs())
    def prepared = programmes_prepare.out.prepared.map { m, dir -> checkSelectedKInGrid(m, dir); [m, dir] }

    def n = programmesWorkers()
    programmes_factorize(prepared.flatMap { m, dir -> (0..<n).collect { i -> [m, dir, i, n] } })

    // every worker's spectra of a scope together, by subset name (size: each scope goes on when its workers are done)
    def consensus_in = prepared.map { m, dir -> [m.subset, m, dir] }
        .join(programmes_factorize.out.spectra.map { m, files -> [m.subset, files] }.groupTuple(size: n))
        .map { _subset, m, dir, files -> [m, dir, files.flatten(), programmesSelectedK(m.subset)] }
    programmes_consensus(consensus_in, programmesConsensusArgs())

    def finish_in = scoped.map { m, f -> [m.subset, m, f] }
        .join(programmes_consensus.out.consensus.map { m, dir -> [m.subset, dir] })
        .map { _subset, m, f, dir -> [m, f, dir] }
    def resources = programmesResources()        // read once: it warns about each missing database
    programmes_finish(finish_in, resources.values() as List, programmesFinishArgs(resources), programmesSettings())

    def report_in = programmes_finish.out.adata.map { m, f -> [m.subset, m, f] }
        .join(programmes_finish.out.tables.map { m, csvs, _xlsx -> [m.subset, csvs] })
        .map { _subset, m, f, csvs -> [m, f, csvs] }
    programmes_report(report_in, programmesReportArgs())

    published = channel.empty().mix(
        programmes_finish.out.adata.map  { m, f -> ["${m.folder}/anndatas", f] },
        programmes_finish.out.tables.map { m, csvs, xlsx -> ["${m.folder}/tables", [csvs, xlsx].flatten()] },
        programmes_report.out.html.map   { m, f -> ["${m.folder}/reports", f] },
    )

    emit:
    adata     = programmes_finish.out.adata    // [meta + scope, AnnData], one per scope
    published = published
}
