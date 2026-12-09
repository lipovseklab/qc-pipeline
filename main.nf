#!/usr/bin/env nextflow
/*
* lipovseklab/qc-pipeline — mouse utricle single-nucleus QC.
*
* One entry point, driven by one params file:
*   nextflow run lipovseklab/qc-pipeline -r <tag> -profile <profile> -params-file run.yaml
*
* run.yaml:
*   step: qc | outliers | all        (all = qc, then outlier removal on its output)
*       | cnmf | consensus | analysis   (cNMF on the annotated adata: three separate runs on the same outdir)
*   outdir: <folder>
*   datasets:                        (exactly one entry for now)
*     - name: alldata
*       adata: <path>                (qc: raw adata; outliers: adata_doublets.h5ad from a qc run;
*                                     cnmf: annotated adata with raw counts)
*       cnmf:                        (cnmf steps only: settings + one entry per subset, see cnmfRuns below)
*       ...                          (see nextflow_schema.json and examples/)
*/

include { validateParameters } from 'plugin/nf-schema'
include { check_input } from './modules/local/check_input/main.nf'
include { QC }       from './workflows/qc.nf'
include { OUTLIERS } from './workflows/outliers.nf'
include { CNMF; CNMF_CONSENSUS; CNMF_ANALYSIS; CLUSTER_CHECKS } from './workflows/cnmf.nf'
include { checkCodeState; writeProvenance; containerHashes } from './subworkflows/local/provenance/main.nf'

// Settings every dataset gets unless run.yaml says otherwise. Keep in sync with nextflow_schema.json.
def datasetDefaults() { [
    batch           : 'plate',              // obs column with the batch (plate)
    sample          : 'sample',             // obs column used for QC plots
    celltype_csv    : null,                 // optional marker table for simple cell typing (names clusters in plots)
    skip_cellbender : true,                 // true when the adata is already cell-called
    cellbender_csv  : null,                 // optional per-batch CellBender settings
    clusters        : null,                 // outliers: obs column with the clusters to compute MADs in
    doublets        : 'scdblfinder',        // qc: doublet method: scdblfinder, vaeda or both
    doublet_column  : null,                 // outliers: obs column with doublet calls ('doublet'/'singlet'); default
                                            //   vaeda_calls for doublets: vaeda, else scDblFinder_calls (as in v1.1.0)
    mito_max        : 1,                    // outliers: flag every nucleus above this mito% (paper run: 5)
    mito_mad_floor  : 1,                    // outliers: MAD-flagged nuclei (> 5 MADs, per cluster) only above this mito%
    qc_stats        : null,                 // outliers alone: folder with report_stats_*.csv from the qc run
] }

// The container images a step uses (modules/local/*/main.nf), so a missing one stops the run at the start, not hours in
def requiredImages(ds, runs) {
    def qc       = ['utricle-qc', 'clustree'] + (ds.skip_cellbender ? [] : ['cellbender']) +
                   (ds.doublets in ['scdblfinder', 'both'] ? ['r-clustering'] : []) + (ds.doublets in ['vaeda', 'both'] ? ['vaeda'] : [])
    def outliers = ['utricle-qc', 'clustree']
    def images   = [qc: qc, outliers: outliers, all: qc + outliers,
                    cluster: ['cnmf_env', 'utricle-qc', 'cnmf-analysis', 'clustree'],
                    cnmf: ['cnmf_env', 'utricle-qc', 'cnmf-analysis', 'clustree'],
                    cluster_checks: ['cnmf_env', 'utricle-qc', 'r-clustering'],
                    consensus: ['cnmf_env'], analysis: ['cnmf-analysis']]
    // cNMF: images from what the runs execute. Reused runs go straight to prepare (cnmf_env); a whole-dataset run
    // with an HVG list skips TopOMetry, the cluster comparison and clustree; the input check needs utricle-qc
    if( params.step in ['cluster', 'cnmf'] && runs ) {
        def fresh = runs.findAll { !it.reuse }
        if( !fresh ) return ['cnmf_env']
        def topo = fresh.any { !it.hvgs }
        return ['cnmf_env', 'utricle-qc'] + (topo ? ['cnmf-analysis', 'clustree'] : [])
    }
    return (images[params.step] ?: []).unique()
}

def checkImages(ds, runs) {
    if( workflow.stubRun || !params.container_dir ) return
    def missing = requiredImages(ds, runs).findAll { !file("${params.container_dir}/${it}.sif").exists() }
    if( missing )
        error "Step ${params.step} needs these container images, not found in ${params.container_dir}: " +
              missing.collect { "${it}.sif" }.join(', ') + "\n" +
              "Get them with: bin/helpers/setup-containers.sh --dest ${params.container_dir} ${missing.join(' ')}"
}

// Release check: results meant to be kept should come from a release tag (vX.Y.Z), so they can be tied to a version
def warnIfNotRelease(code) {
    if( workflow.stubRun || params.allow_dirty ) return
    // -r vX.Y.Z, or a checkout whose nearest tag is a release (a commit can carry other tags as well)
    def release = ~/v\d+\.\d+\.\d+/
    if( !(workflow.revision ==~ release) && !(code.describe ==~ release) )
        log.warn "This run is not from a release tag (code: ${code.describe ?: code.commit}). For results you will keep, " +
                 "run a release: nextflow run lipovseklab/qc-pipeline -r <version, e.g. v1.2.0>"
}

// What the input check (bin/check_input.py) looks for, per step: obs columns, where counts are read, mt- genes.
// Steps consensus, analysis and cluster_checks read the pipeline's own outputs, so they have no input check.
def inputCheck(ds, runs) {
    def parse = ['tscp_count', 'mread_count', 'gene_count']      // Parse split-pipe metrics (docs/getting-started.md)
    // with CellBender, QC splits the batches from .raw when the input has one (split_adata.py, get_batches.py)
    if( params.step in ['qc', 'all'] )
        return [columns: [ds.batch, ds.sample] + parse, counts: ds.skip_cellbender ? 'x' : 'raw', mito: true]
    if( params.step == 'outliers' )
        return [columns: [ds.batch, ds.clusters, ds.doublet_column] + parse, counts: 'raw', mito: true]
    if( params.step in ['cluster', 'cnmf'] ) {
        // runs that reuse what step cluster published don't read the input
        if( runs && runs.every { it.reuse } ) return null
        // replicate and batch are read only by step analysis (where cluster_labels can add them), so not here.
        // Reused runs don't read the input; column is read only for a column/value subset (cnmf_subset).
        // cluster_color is optional: the cluster comparison plots the clusterings alone without it
        def cols = runs.findAll { !it.reuse }.collectMany { m ->
            [(!m.where && m.value != null) ? m.column : null] + (m.where ? m.where.keySet() as List : []) }
        return [columns: cols.findAll { it }.collect { it.toString() }.unique(), counts: 'raw_or_layer', mito: false]
    }
    return null
}

def cnmfStep() { params.step in ['cluster', 'cluster_checks', 'cnmf', 'consensus', 'analysis'] }

def datasetSettings() {
    if( !params.datasets || params.datasets.size() != 1 )
        error "run.yaml must list exactly one dataset under `datasets:` (found ${params.datasets?.size() ?: 0})"
    // removed in v1.2.0: warn and ignore, so run files from earlier versions still run
    def removed = ['skip_scSHC'].findAll { params.datasets[0].containsKey(it) }
    if( removed )
        log.warn "Ignored: ${removed.join(', ')} (scSHC was removed in v1.2.0; step cluster_checks replaces it). Delete it from run.yaml."
    def unknown = params.datasets[0].keySet() - datasetDefaults().keySet() - ['name', 'adata', 'cnmf'] - removed
    if( unknown )
        error "Unknown dataset setting(s) in run.yaml: ${unknown.join(', ')}. Allowed: name, adata, cnmf, ${datasetDefaults().keySet().join(', ')}"
    def ds = datasetDefaults() + params.datasets[0].findAll { k, v -> !(k in removed) }
    if( ds.cnmf != null && !(ds.cnmf instanceof Map) )
        error "Dataset setting cnmf must be a block of settings (got '${ds.cnmf}')"
    // types (nf-schema can't check list entries here, see nextflow.config `validation`); the cnmf block is checked in cnmfRuns
    def numeric = ['mito_max', 'mito_mad_floor']
    // a blank numeric setting would replace its default with null, so it is wrong too
    def wrong = ds.findAll { k, v -> k != 'cnmf' && (v != null || k in numeric) && (k.startsWith('skip_') ? !(v instanceof Boolean)
                                                               : k in numeric ? !(v instanceof Number && v >= 0)
                                                               : !(v instanceof CharSequence)) }
    if( wrong )
        error "Wrong type in run.yaml: " + wrong.collect { k, v -> k.startsWith('skip_') ? "${k} must be true/false (got '${v}')"
                                                     : k in numeric ? "${k} must be a number >= 0 (got ${v == null ? 'a blank' : "'${v}'"})" : "${k} must be text (got ${v})" }.join('; ')
    // input files must exist (stub runs use placeholders)
    if( !workflow.stubRun ) {
        def absent = ['adata', 'celltype_csv', 'cellbender_csv', 'qc_stats'].findAll { ds[it] && !file(ds[it]).exists() }
        if( absent )
            error "Not found: " + absent.collect { "${it} = ${ds[it]}" }.join('; ')
    }
    def need = ['name', 'adata'] + (params.step in ['outliers', 'all'] ? ['clusters'] : [])
    def missing = need.findAll { k -> ds[k] == null || ds[k].toString().trim().isEmpty() }
    if( missing )
        error "Dataset '${ds.name ?: '?'}' is missing: ${missing.join(', ')} (step: ${params.step})"
    // the schema's patterns for dataset entries are not applied (see nextflow.config `validation`), so check them
    // here: text settings go unquoted into task commands and the name into file names
    if( !(ds.name ==~ /[A-Za-z0-9_.-]+/) )
        error "Dataset name '${ds.name}' may contain only letters, digits, '_', '.' and '-'"
    def spaced = ds.findAll { k, v -> v instanceof CharSequence && (v.toString().trim().isEmpty() || (v.toString() =~ /\s/).find()) }
    if( spaced )
        error "Dataset settings must not be blank or contain spaces: ${spaced.keySet().join(', ')}"
    if( !ds.adata.toString().endsWith('.h5ad') )
        error "adata must be an .h5ad file (got ${ds.adata})"
    // outliers remove the calls of scDblFinder whenever it ran (as v1.1.0 did with both methods); doublet_union
    // (a doublet by either method) only when asked for with doublet_column
    def methods = ['scdblfinder': 'scDblFinder_calls', 'vaeda': 'vaeda_calls', 'both': 'scDblFinder_calls']
    if( !(ds.doublets in methods) )
        error "doublets must be one of ${methods.keySet().join(', ')} (got '${ds.doublets}')"
    ds.doublet_column = ds.doublet_column ?: methods[ds.doublets]
    if( params.step == 'outliers' && !ds.qc_stats )
        log.warn "No qc_stats folder given: the filtering summary will only show the outlier stage"
    // relative paths are taken from the launch folder (tasks need absolute ones); URIs such as s3:// stay as given.
    // Done after the checks above, so they see the values as written in run.yaml (a launch folder may contain spaces)
    if( workflow.stubRun )
        return ds
    return ds.collectEntries { k, v ->
        def local = k in ['adata', 'celltype_csv', 'cellbender_csv', 'qc_stats'] && v instanceof CharSequence &&
            !(v.toString() =~ /^[A-Za-z][A-Za-z0-9+.-]*:\/\//).find()
        [k, local ? file(v.toString()).toAbsolutePath().toString() : v]
    }
}

/*
* cNMF settings. In run.yaml, under the dataset:
*
*   cnmf:
*     column: ctype            obs column the subsets are taken from
*     k: [20, 30, 40]          settings here apply to every subset ...
*     subsets:
*       - value: HC            ... and can be overridden per subset
*         k: [10, 15, 20]
*         selected_k: 15       consensus/analysis: the k chosen from the k selection plot
*         threshold: 0.1       consensus/analysis: local density threshold
*         clusters: topo_clusters_ms_res0.6   analysis: obs column with the clusters (from clustree)
*         cluster_labels: labels.csv      analysis: cell labels joined into obs first (barcode, label columns)
*       - name: late_stroma    several columns and/or several values: `where` (cells matching every column, any
*         where:               of its values) and a `name` for the folder
*           timepoint: [day7, day14]
*           tissue: stroma
*       - {}                   no value: the whole dataset (topometry selects the HVGs, or give `hvgs:`)
*
* step cluster runs only subset -> topometry -> cluster comparison + clustree, so the clusters (and from them the
* range of k) can be chosen before factorizing; step cnmf then reuses those published files (`recluster: true`
* makes it start again).
*
* Without `subsets`, the whole dataset is one run. Each run gets a folder <outdir>/cnmf/<tag>, tag = <column>_<value>
* (other characters than letters, digits, . _ - in the value become _) or the dataset name for the whole dataset.
*/
def cnmfDefaults() { [
    column        : null,           // obs column the subsets are taken from
    k             : [20, 30, 40],   // numbers of components to factorize
    n_iters       : 100,            // iterations (replicates) per k
    stride        : 10,             // factorize iterations per task
    seed          : 42,             // cnmf prepare seed
    cluster_color : 'ctype',        // obs column shown next to the clusterings (cluster comparison plot)
    selected_k    : null,           // consensus/analysis: chosen k
    threshold     : 2,              // consensus/analysis: local density threshold (2 = no filtering)
    clusters      : 'clusters',     // analysis: obs column with the cluster labels
    cluster_labels: null,           // analysis: CSV of cell labels (barcode, then label columns) joined into obs first
    cluster_checks: null,           // analysis: folder of cluster-check tables for the report (default: what step
                                    //   cluster_checks wrote for this subset, if anything; 'none' to leave out)
    gep_checks    : null,           // analysis: folder of GEP-check tables for the report (default: what step
                                    //   consensus wrote for this subset, if anything; 'none' to leave out)
    projection    : 'projection',   // obsm key of the embedding to plot on
    age           : 'age_pretty',   // analysis: obs column with the age labels
    summary_cols  : null,           // analysis: projection summary columns (default: age, clusters, ctype_detailed)
    replicate     : null,           // analysis: obs column with the biological replicate, for the SuperPlots (no default)
    batch         : null,           // analysis: obs column with the processing batch (default: the dataset's batch; 'none')
    celltype_group: null,           // analysis: obs column plots are split by (default: tissue, ctype or predicted_celltype)
    superplot_max_points : 0,       // analysis: SuperPlots with no more cells than this show points, not violins
    superplot_genes : false,        // analysis: also SuperPlots of the top genes (supplementary)
    report        : true,           // analysis: write the interactive report.html
    report_cells  : 30000,          // analysis: cells shown in the report's maps (0 = all)
    min_cells     : 20,             // analysis: smallest group of cells summarised (heatmaps, SuperPlots, membership rule)
    n_top_genes   : 100,            // analysis: top genes per GEP saved in top<n>_genes.csv
    membership_genes : 200,         // analysis: top genes per GEP tested with the membership rule
    membership_r2 : 0.5,            // analysis: membership rule, R² of group-mean expression on group-mean usage (slope > 0)
    membership_rho: 0.5,            // analysis: membership rule, Spearman correlation of the same values
    geps_per_page : 6,              // analysis: GEPs per page in the multi-GEP figures (0 = one page)
    formats       : 'png,pdf',      // analysis: figure formats
    analysis_dir  : 'analysis',     // analysis: output folder name in <outdir>/cnmf/<tag>
    recluster     : false,          // cnmf: redo subset + topometry even when step cluster has published them
    k_rule        : true,           // cnmf: k rule over the run's k values (k_rule/); consensus: GEP reliability
                                    //   (gep_checks/reliability.csv, the report's programme tab). docs/cnmf-reference.md
    k_rule_reproducibility : [0.8, 0.9], // k rule: a GEP is reliable if found in at least this share of the runs
    k_rule_threshold : 0.1,         // k rule: local density threshold of the consensus rebuilt at each k
    k_rule_cosine : 0.9,            // k rule and reliability: cosine at which two GEPs count as the same
    // cluster_checks: count splitting (docs/clusters.md)
    countsplit_splits          : 10,     // number of count splits (seeds 0 .. n-1)
    countsplit_start           : 0.6,    // start resolution of the half-A multiscale clusters ...
    countsplit_max_start       : 1.0,    // ... moved up to this while the median number of merges across splits is 0
    countsplit_theta_groups    : 'topo_clusters_ms_res0.4',  // obs column: theta is estimated within these x replicate
    countsplit_min_share       : 0.02,   // neighbouring clusters: share of half-A graph weight to the other (either way)
    countsplit_lfc             : 1,      // merge rule: genes beyond 2^lfc-fold (glmTreat) ...
    countsplit_fdr             : 0.05,   // ... at this FDR; a pair with none is merged
    countsplit_min_replicates  : 3,      // pairs in fewer shared replicates are not tested or merged
    countsplit_min_jaccard     : 0.6,    // a cluster is found in another split if its best Jaccard is at least this ...
    countsplit_min_found       : 6,      // ... and kept if found in at least this many splits (itself included)
    countsplit_min_nuclei      : 10,     // merge tests and cluster DGEs: pseudobulk samples with fewer nuclei are dropped
] }

// gep_checks/reliability.json (written by step consensus with reliability.csv): [selected_k, threshold] when
// it describes the reliability.csv next to it, else [problem: why not]. Never stops the run: an interrupted copy must
// not stop the step that rewrites it.
def reliabilityInfo(dir) {
    try {
        return readReliability(dir)
    } catch( Exception e ) {   // a file of the wrong shape, an unreadable CSV, ...
        return [problem: "reliability.json or reliability.csv can't be read (${e.message})"]
    }
}

def readReliability(dir) {
    def f = dir.resolve('reliability.json')
    def j = new groovy.json.JsonSlurper().parse(f.toFile())
    if( !(j instanceof Map) || j.selected_k == null || j.threshold == null )
        return [problem: 'reliability.json does not name its selected_k and threshold']
    def want = j['reliability.csv sha256']
    if( want == null )
        return [problem: 'reliability.json has no checksum (made by an earlier pipeline version)']
    // a copy interrupted between the two files, or files of two runs, would attach one k's values to another k's GEPs
    def csv = dir.resolve('reliability.csv')
    def have = csv.exists() ? java.security.MessageDigest.getInstance('SHA-256').digest(csv.bytes).encodeHex().toString() : null
    if( want != have )
        return [problem: "reliability.csv ${csv.exists() ? 'was changed after it was written (checksum differs)' : 'is missing'}"]
    return [selected_k: j.selected_k, threshold: j.threshold as double]
}

// the user's own tables in a gep_checks folder (everything step consensus does not write)
def userGepTables(dir) {
    (dir.list() ?: []).findAll { f -> !(f in ['reliability.csv', 'reliability.json', 'meta.json']) }
}

def cnmfRuns(ds) {
    def c = ds.cnmf
    if( !(c instanceof Map) )
        error "step ${params.step} needs a `cnmf:` block under the dataset in run.yaml (see examples/cnmf.yaml)"
    def blockKeys  = cnmfDefaults().keySet() + ['subsets']
    def subsetKeys = cnmfDefaults().keySet() + ['value', 'where', 'name', 'run_name', 'hvgs']
    def unknown = c.keySet() - blockKeys
    if( unknown )
        error "Unknown cnmf setting(s) in run.yaml: ${unknown.join(', ')}. Allowed: ${blockKeys.join(', ')}"
    if( c.subsets != null && !(c.subsets instanceof List && c.subsets && c.subsets.every { e -> e instanceof Map }) )
        error "cnmf.subsets must be a list of entries, e.g. `- value: HC` (or leave it out for the whole dataset)"
    def entries = c.subsets ?: [[:]]
    def today = new Date().format('yyyyMMdd')

    def runs = entries.withIndex().collect { entry, i ->
        def where = "cnmf.subsets[${i}]${entry.value != null ? " (value ${entry.value})" : (entry.name ? " (${entry.name})" : '')}"
        def bad = entry.keySet() - subsetKeys
        if( bad )
            error "Unknown setting(s) in ${where}: ${bad.join(', ')}. Allowed: ${subsetKeys.join(', ')}"
        def s = cnmfDefaults() + c.findAll { key, _v -> key != 'subsets' } + entry

        // numbers
        def k = s.k instanceof List ? s.k : [s.k]
        if( !k || !k.every { kv -> kv instanceof Integer && kv > 1 } )
            error "${where}: k must be a list of whole numbers above 1, e.g. [20, 30, 40] (got ${s.k})"
        s.k = k
        def repro = s.k_rule_reproducibility instanceof List ? s.k_rule_reproducibility : [s.k_rule_reproducibility]
        if( !repro || !repro.every { r -> r instanceof Number && r > 0 && r <= 1 } )
            error "${where}: k_rule_reproducibility must be a list of numbers between 0 and 1, e.g. [0.8, 0.9] (got ${s.k_rule_reproducibility})"
        s.k_rule_reproducibility = repro
        ['k_rule_threshold', 'k_rule_cosine'].each { key ->
            if( !(s[key] instanceof Number) || s[key] <= 0 || (key == 'k_rule_cosine' && s[key] > 1) )
                error "${where}: ${key} must be a number${key == 'k_rule_cosine' ? ' between 0 and 1' : ' above 0'} (got ${s[key]})"
        }
        def minimum = [n_iters: 1, stride: 1, n_top_genes: 1, seed: 0, geps_per_page: 0, superplot_max_points: 0, report_cells: 0,
                       min_cells: 1, membership_genes: 1] +
            (s.selected_k != null ? [selected_k: 2] : [:])
        minimum.each { key, low ->
            if( !(s[key] instanceof Integer) || s[key] < low )
                error "${where}: ${key} must be a whole number of at least ${low} (got ${s[key]})"
        }
        def splitsMin = [countsplit_splits: 2, countsplit_min_found: 1, countsplit_min_replicates: 1, countsplit_min_nuclei: 1]
        splitsMin.each { key, low ->
            if( !(s[key] instanceof Integer) || s[key] < low )
                error "${where}: ${key} must be a whole number of at least ${low} (got ${s[key]})"
        }
        if( s.countsplit_min_found > s.countsplit_splits )
            error "${where}: countsplit_min_found (${s.countsplit_min_found}) can't be above countsplit_splits (${s.countsplit_splits})"
        def resolutions = [0.2, 0.4, 0.6, 0.8, 1, 1.2]       // the TopOMetry multiscale resolutions (bin/topometry.py)
        ['countsplit_start', 'countsplit_max_start'].each { key ->
            if( !(s[key] instanceof Number) || !resolutions.any { r -> Math.abs(r - s[key]) < 1e-9 } )
                error "${where}: ${key} must be one of the TopOMetry resolutions ${resolutions} (got ${s[key]})"
        }
        if( s.countsplit_max_start < s.countsplit_start )
            error "${where}: countsplit_max_start (${s.countsplit_max_start}) can't be below countsplit_start (${s.countsplit_start})"
        ['countsplit_min_share', 'countsplit_fdr', 'countsplit_min_jaccard', 'countsplit_lfc'].each { key ->
            if( !(s[key] instanceof Number) || s[key] < 0 || (key != 'countsplit_lfc' && s[key] > 1) )
                error "${where}: ${key} must be a number${key == 'countsplit_lfc' ? ' >= 0' : ' between 0 and 1'} (got ${s[key]})"
        }
        ['superplot_genes', 'report', 'recluster', 'k_rule'].each { key ->
            if( !(s[key] instanceof Boolean) )
                error "${where}: ${key} must be true or false (got ${s[key]})"
        }
        ['threshold', 'membership_r2', 'membership_rho'].each { key ->
            if( !(s[key] instanceof Number) )
                error "${where}: ${key} must be a number (got ${s[key]})"
        }
        ['membership_r2', 'membership_rho'].each { key ->
            if( s[key] < 0 || s[key] > 1 )
                error "${where}: ${key} must be between 0 and 1 (got ${s[key]})"
        }

        // text: goes unquoted into task commands
        s.batch = s.batch ?: ds.batch
        def text = ['column', 'cluster_color', 'clusters', 'projection', 'age', 'formats', 'analysis_dir', 'run_name', 'hvgs',
                    'replicate', 'batch', 'celltype_group', 'cluster_labels', 'countsplit_theta_groups', 'cluster_checks',
                    'gep_checks']
        text.each { key ->
            def v = s[key]
            if( v != null && !(v instanceof CharSequence && v.toString() ==~ /[\w.,:\/+@%=~-]+/) )
                error "${where}: ${key} must be text without spaces or shell characters (got '${v}')"
        }
        if( !(s.analysis_dir ==~ /[\w.-]+/) )
            error "${where}: analysis_dir may only use letters, digits, _, . and - (got '${s.analysis_dir}')"
        def summary = s.summary_cols == null ? null : (s.summary_cols instanceof List ? s.summary_cols : [s.summary_cols])
        if( summary != null && !summary.every { col -> col instanceof CharSequence && col.toString() ==~ /[\w.-]+/ } )
            error "${where}: summary_cols must be a list of obs column names (got ${s.summary_cols})"

        // what to run on
        def value = entry.value
        if( value != null && !(value instanceof CharSequence || value instanceof Number) )
            error "${where}: value must be a single value of the ${s.column ?: 'cnmf.column'} column"
        if( value != null ) {
            def v = value.toString()
            if( v.isEmpty() || v.trim() != v || (v =~ /[\t\r\n]/).find() )
                error "${where}: value may not be empty, start or end with spaces, or hold tabs or line breaks"
        }
        if( value != null && !s.column )
            error "${where}: a subset needs `column` (in the cnmf block or the entry)"

        // several columns / several values: `where` {column: value or [values]}, named by `name`
        def cond = entry.where
        if( cond != null ) {
            if( value != null )
                error "${where}: give either `value` or `where`, not both"
            if( !(cond instanceof Map) || !cond )
                error "${where}: where must be a block of `column: value` or `column: [values]` lines"
            def checked = [:]
            cond.each { col, vals ->
                if( !(col ==~ /[\w.-]+/) )
                    error "${where}: where column '${col}' may only use letters, digits, _, . and -"
                def list = vals instanceof List ? vals : [vals]
                if( !list || !list.every { v -> (v instanceof CharSequence || v instanceof Number) &&
                                                !v.toString().isEmpty() && v.toString().trim() == v.toString() &&
                                                !(v.toString() =~ /[\t\r\n]/).find() } )
                    error "${where}: where.${col} must be a value or a list of values (no blanks, tabs or line breaks; got ${vals})"
                checked[col.toString()] = list.collect { v -> (v instanceof Number) ? v : v.toString() }
            }
            cond = checked
        }
        if( entry.name != null && !(entry.name instanceof CharSequence && entry.name ==~ /[\w.-]+/) )
            error "${where}: name may only use letters, digits, _, . and - (got '${entry.name}')"
        if( cond != null && !entry.name )
            error "${where}: a `where` subset needs a `name` (its folder name)"
        if( entry.name && cond == null )
            error "${where}: name is only used with `where` (a `value` subset is named <column>_<value>)"
        def isSubset = value != null || cond != null
        if( isSubset && s.hvgs )
            error "${where}: hvgs is only used for the whole dataset (subsets get their HVGs from topometry)"
        if( s.hvgs && !workflow.stubRun && !file(s.hvgs).exists() )
            error "${where}: hvgs file not found: ${s.hvgs}"
        def label = cond != null ? entry.name.toString()
                  : value != null ? value.toString().replaceAll(/[^\w.-]+/, '_') : ds.name
        def tag   = cond != null ? label : value != null ? "${s.column}_${label}" : ds.name
        if( tag.toString().startsWith('.') )
            error "${where}: the folder name '${tag}' may not start with '.' (from the subset name or the dataset name)"
        if( params.step == 'cluster' && s.hvgs )
            error "${where}: an entry with hvgs skips TopOMetry, so step cluster has nothing to do for it (leave it out, or drop hvgs)"

        // run name: as given, else the one recorded by an earlier cnmf run into this outdir, else a new one
        def recorded = file("${params.outdir}/cnmf/${tag}/pipeline_info/run_name.txt")
        def run_name = s.run_name ?: (recorded.exists() ? recorded.text.trim() : null)
        if( !run_name && !(params.step in ['cluster', 'cluster_checks']) ) {      // the cluster steps need no cNMF run
            if( params.step == 'cnmf' || workflow.stubRun ) run_name = "cnmf_${tag}_${today}"
            else if( s.selected_k == null ) run_name = null      // skipped by consensus/analysis below
            else error "${where}: no cNMF run found for '${tag}' (${recorded} is missing): run step cnmf into this outdir first, or give run_name"
        }
        if( run_name != null && !(run_name ==~ /[\w.-]+/) )
            error "${where}: run name '${run_name}' may only use letters, digits, _, . and -"

        // what the subset is made from: selection, input path, size and modification time. cnmf_topometry publishes
        // it (anndatas/subset_<tag>.json) with the sha256 of the files it wrote, so reuse can tell a complete set
        def input = file(ds.adata)
        def definition = groovy.json.JsonOutput.toJson([
            column  : value != null ? s.column : null, value: value, where: cond,
            adata   : ds.adata.toString(),
            bytes   : input.exists() ? input.size() : -1,             // stub runs accept a placeholder path
            modified: input.exists() ? input.lastModified() : -1 ])

        // step cnmf: reuse the subset + topometry files that step cluster (or an earlier step cnmf) published into
        // this outdir, if they were made from the same subset of the same input
        def dir = "${params.outdir}/cnmf/${tag}"
        def published = [counts: file("${dir}/anndatas/counts_${tag}.h5ad"), hvgs: file("${dir}/hvgs_${tag}.csv"),
                         adata : file("${dir}/anndatas/adata_topometry_${tag}.h5ad")]
        def recordedDef = file("${dir}/anndatas/subset_${tag}.json")
        def reuse = ((params.step == 'cnmf' && !s.recluster) || params.step == 'cluster_checks') && s.hvgs == null &&
                    published.values().every { f -> f.exists() } && recordedDef.exists()
        if( params.step == 'cluster_checks' ) {
            if( s.hvgs != null )
                error "${where}: an entry with hvgs skips TopOMetry, so it has no clusters to check (leave it out, or drop hvgs)"
            if( !reuse )
                error "${where}: step cluster_checks needs what step cluster published in ${dir} (anndatas/, hvgs_${tag}.csv): run step cluster first"
        }
        if( params.step == 'cluster_checks' && !s.replicate )
            error "${where}: step cluster_checks needs `replicate`, the obs column with the biological replicate (no default is assumed)"
        if( reuse ) {
            // the record: {subset: <definition>, files: {counts, hvgs, adata: byte sizes}}, compared as parsed JSON
            def slurper = new groovy.json.JsonSlurper()
            def record = slurper.parseText(recordedDef.text)
            def recSubset = (record instanceof Map) ? record.subset : null
            def recSha = (record instanceof Map && record.sha256 instanceof Map) ? record.sha256 : [:]
            if( recSubset != slurper.parseText(definition) )
                error "${where}: ${dir} holds a clustering of another subset or input (${recordedDef.text.trim()}; now ${definition}). " +
                      "Use a new name or outdir, or `recluster: true` to replace it"
            def missing = published.keySet().findAll { name -> !(recSha[name] ==~ /[0-9a-f]{64}/) }
            if( missing )
                error "${where}: ${recordedDef} has no checksum for ${missing.join(', ')} (written by an older version?). " +
                      "Use `recluster: true` to redo the clustering"
            // the files themselves are checked against these checksums by cnmf_reuse_check, on a compute node
        }
        if( reuse )
            log.info "cnmf ${tag}: using the clustering published earlier in ${dir}; `recluster: true` redoes it"

        def n_jobs = k.size() * s.n_iters
        s + [
            tag          : tag,
            value        : value,
            where        : cond,
            definition   : definition,
            subset       : isSubset,
            reuse        : reuse ? [counts: published.counts.toString(), hvgs: published.hvgs.toString(),
                                    adata : published.adata.toString(),
                                    sha256: new groovy.json.JsonSlurper().parseText(recordedDef.text).sha256] : null,
            label        : label,
            k            : k,
            hvgs         : s.hvgs,
            run_name     : run_name,
            summary_cols : summary,
            n_jobs       : n_jobs,
            n_chunks     : Math.ceil(n_jobs / s.stride) as int,
        ]
    }

    def dupTag = runs.countBy { r -> r.tag }.findAll { _t, n -> n > 1 }.keySet()
    if( dupTag )
        error "cnmf.subsets give the same folder name more than once (values that differ only in spaces or punctuation?): ${dupTag.join(', ')}"
    def dupName = runs.findAll { r -> r.run_name != null }.countBy { r -> r.run_name }.findAll { _t, n -> n > 1 }.keySet()
    if( dupName )
        error "cnmf.subsets give the same run_name more than once: ${dupName.join(', ')}"

    if( params.step in ['cluster', 'cnmf'] )
        return runs
    if( params.step == 'cluster_checks' )
        return runs

    // consensus / analysis: the subsets whose k has been chosen
    def chosen = runs.findAll { r -> r.selected_k != null }
    if( !chosen )
        error "step ${params.step}: no subset has a selected_k yet. Add `selected_k:` (chosen from the k selection plot) to the subsets to run"
    runs.findAll { r -> r.selected_k == null }.each { r -> log.info "cnmf: skipping ${r.tag} (no selected_k)" }
    chosen.each { m ->
        if( !(m.selected_k in m.k) )
            log.warn "cnmf ${m.tag}: selected_k ${m.selected_k} is not one of k ${m.k}"
        def run_dir = file("${params.outdir}/cnmf/${m.tag}/${m.run_name}")
        if( !workflow.stubRun && !run_dir.exists() )
            error "cnmf ${m.tag}: run folder ${run_dir} not found (run step cnmf into this outdir first)"
        // step consensus at a new k: tables the user added to gep_checks/ next to the old reliability.csv would be
        // shown against the new GEP numbers (reliability.csv itself is rewritten); step analysis warns again
        def gepDir = file("${params.outdir}/cnmf/${m.tag}/gep_checks")
        def info = params.step == 'consensus' && m.k_rule && gepDir.resolve('reliability.json').exists() ? reliabilityInfo(gepDir) : null
        def own = info ? userGepTables(gepDir) : []
        if( own && info.problem )
            log.warn "cnmf ${m.tag}: ${gepDir} holds your tables ${own.join(', ')}, and ${info.problem}: check that " +
                     "they belong to k ${m.selected_k} before step analysis"
        else if( own && (info.selected_k != m.selected_k || info.threshold != (m.threshold as double)) )
            log.warn "cnmf ${m.tag}: ${gepDir} holds your tables ${own.join(', ')}, next to reliability.csv for k " +
                     "${info.selected_k}. If they were made for that k, they won't match the GEPs of k ${m.selected_k}: " +
                     "move them out before step analysis"
    }
    if( params.step == 'analysis' ) {
        chosen = chosen.collect { m ->
            // topometry runs use the topometry AnnData; a run with a given HVG list uses its subset AnnData (the
            // dataset with earlier results set aside)
            def a = m.hvgs == null
                ? "${params.outdir}/cnmf/${m.tag}/anndatas/adata_topometry_${m.tag}.h5ad"
                : "${params.outdir}/cnmf/${m.tag}/anndatas/adata_${m.tag}.h5ad"
            if( !workflow.stubRun && !file(a).exists() )
                error "cnmf ${m.tag}: ${a} not found (run step cnmf into this outdir first)"
            if( m.cluster_labels && !m.cluster_labels.toString().startsWith('/') )
                error "cnmf ${m.tag}: cluster_labels must be an absolute path (got ${m.cluster_labels})"
            if( m.cluster_labels && !workflow.stubRun && !file(m.cluster_labels).isFile() )
                error "cnmf ${m.tag}: cluster_labels ${m.cluster_labels} not found"
            // check tables for the report: cluster checks default to what step cluster_checks wrote
            def published = file("${params.outdir}/cnmf/${m.tag}/cluster_checks")
            def cc = m.cluster_checks == 'none' ? null
                   : m.cluster_checks ?: (published.resolve('clusters.csv').exists() ? published.toString() : null)
            // GEP checks default to <outdir>/cnmf/<tag>/gep_checks/. If step consensus wrote reliability.json there,
            // the folder is used only when it was made for this selected_k and threshold (reliability rows of another
            // k would be joined to the wrong GEPs); a folder of the user's own tables only is used as it is
            def gepPublished = file("${params.outdir}/cnmf/${m.tag}/gep_checks")
            def gc = m.gep_checks == 'none' ? null : m.gep_checks
            if( m.gep_checks == null && gepPublished.isDirectory() && gepPublished.list()?.size() ) {
                def made = gepPublished.resolve('reliability.json')
                def info = made.exists() ? reliabilityInfo(gepPublished) : null
                if( !made.exists() && gepPublished.resolve('reliability.csv').exists() )
                    // no record of the k it is for (e.g. an interrupted first copy): it could be joined to the wrong GEPs
                    log.warn "cnmf ${m.tag}: ${gepPublished} has reliability.csv but no reliability.json (no record of " +
                             "the k it is for): not used. Run step consensus with k_rule: true, or set gep_checks to " +
                             "the folder if the table is your own"
                else if( !made.exists() )
                    gc = gepPublished.toString()
                else if( info.problem )
                    log.warn "cnmf ${m.tag}: ${gepPublished} not used: ${info.problem}. Run step consensus again with " +
                             "k_rule: true, or set gep_checks"
                else if( info.selected_k == m.selected_k && info.threshold == (m.threshold as double) ) {
                    gc = gepPublished.toString()
                    // older than the copy of reliability.json: may warn about tables made for this k after a resumed
                    // run copied it again, but never misses tables left from an earlier k
                    def older = userGepTables(gepPublished).findAll { f ->
                        gepPublished.resolve(f).lastModified() < made.lastModified() }
                    if( older )
                        log.warn "cnmf ${m.tag}: ${gepPublished}: ${older.join(', ')} are older than reliability.csv " +
                                 "(k ${m.selected_k}). If they were made for an earlier k, move them out: the report " +
                                 "joins them to the GEPs of k ${m.selected_k} by number"
                }
                else
                    log.warn "cnmf ${m.tag}: ${gepPublished} was made for k ${info.selected_k}, threshold ${info.threshold}, " +
                             "not k ${m.selected_k}, threshold ${m.threshold}: not used. Run step consensus again with " +
                             "k_rule: true, or set gep_checks"
            }
            ['cluster_checks': cc, 'gep_checks': gc].each { key, v ->
                if( v && !v.toString().startsWith('/') )
                    error "cnmf ${m.tag}: ${key} must be an absolute path (got ${v})"
                if( v && !workflow.stubRun && !file(v).isDirectory() )
                    error "cnmf ${m.tag}: ${key} folder ${v} not found"
            }
            m + [analysis_adata: a, cluster_checks: cc, gep_checks: gc]
        }
        ['progeny', 'gmt', 'collectri'].each { key ->
            if( !workflow.stubRun && !file(params[key]).exists() )
                error "The analysis step needs ${key} = ${params[key]}: run `python bin/fetch_resources.py` once (needs internet), or set ${key}"
        }
    }
    return chosen
}

workflow {

    main:
    // Nextflow ignores a stray word without complaint, so a typo such as `threshold 0.18` (no --) would run with the
    // default value. The same happens to `-resume <run name>`, which only accepts `last` or a full session id.
    // (Not checked in stub runs: Nextflow 25.10 passes `-stub-run` on as a stray `true`.)
    if( args && !workflow.stubRun )
        error "Unexpected argument(s): ${args.join(' ')}\n" +
              "Pipeline options need two dashes (--outdir x). Nextflow options take one, and -resume only accepts a full session id (-resume 1f50da21-...), not a run name."
    validateParameters()
    def code = checkCodeState()     // stops on uncommitted pipeline code unless --allow_dirty
    def ds = datasetSettings()
    def runs = cnmfStep() ? cnmfRuns(ds) : []
    checkImages(ds, runs)           // every image the step needs, before anything runs
    warnIfNotRelease(code)
    writeProvenance(code, ds, [status: 'running'])
    def wf = workflow                 // `workflow` and `params` are not visible inside the handler closure
    def container_dir = params.container_dir
    wf.onComplete {
        writeProvenance(code, ds, [
            status    : wf.success ? 'completed' : 'failed',
            completed : wf.complete?.toString(),
            duration  : wf.duration?.toString(),
            error     : wf.errorMessage,
            containers: [dir: container_dir, sha256: containerHashes()],
        ])
    }
    def qc       = params.step in ['qc', 'all']
    def outliers = params.step in ['outliers', 'all']

    // the input AnnData is checked first; the steps that read it take it from the check, so they wait for it
    def spec  = inputCheck(ds, runs)
    def adata = spec ? check_input(file(ds.adata), params.step, spec.columns, spec.counts, spec.mito).adata.first()
                     : channel.value(file(ds.adata))

    if( params.step in ['cluster', 'cnmf'] ) {
        CNMF(runs, adata, params.step == 'cnmf')
    }
    if( params.step == 'consensus' ) {
        CNMF_CONSENSUS(runs)
    }
    if( params.step == 'cluster_checks' ) {
        CLUSTER_CHECKS(runs, file(params.gmt).exists() ? file(params.gmt) : [])
    }
    if( params.step == 'analysis' ) {
        CNMF_ANALYSIS(runs, file(params.gmt), file(params.collectri), file(params.progeny))
    }

    if( qc ) {
        QC(ds, adata)
    }
    if( outliers ) {
        def stats_dir = ds.qc_stats ? file(ds.qc_stats) : null
        OUTLIERS(
            qc ? QC.out.adata_doublets : adata,
            ds,
            qc ? QC.out.stats_all
               : (stats_dir ? channel.fromPath("${stats_dir}/report_stats_*.csv").filter { !it.name.endsWith('_batch.csv') } : channel.empty()),
            qc ? QC.out.batch_stats_all
               : (stats_dir ? channel.fromPath("${stats_dir}/report_stats_*_batch.csv") : channel.empty())
        )
    }

    publish:
    qc_plot_barcode_rank         = qc ? QC.out.plot_barcode_rank : channel.empty()
    qc_adata_joined_batches      = qc ? QC.out.adata_joined_batches : channel.empty()
    qc_cellbender_h5             = qc ? QC.out.cellbender_h5 : channel.empty()
    qc_cellbender_report         = qc ? QC.out.cellbender_report : channel.empty()
    qc_cellbender_log            = qc ? QC.out.cellbender_log : channel.empty()
    qc_cellbender_pdf            = qc ? QC.out.cellbender_pdf : channel.empty()
    qc_cellbender_metrics        = qc ? QC.out.cellbender_metrics : channel.empty()
    qc_adata_doublets            = qc ? QC.out.adata_doublets : channel.empty()
    qc_csv_scdblfinder           = qc ? QC.out.csv_scdblfinder : channel.empty()
    qc_csv_vaeda                 = qc ? QC.out.csv_vaeda : channel.empty()
    qc_plot_doublets_comparison  = qc ? QC.out.plot_doublets_comparison : channel.empty()
    qc_sessionInfo_scdblfinder   = qc ? QC.out.sessionInfo_scdblfinder : channel.empty()
    qc_plot_topo_pca             = qc ? QC.out.plot_topo_pca : channel.empty()
    qc_plot_topo_geom            = qc ? QC.out.plot_topo_geom : channel.empty()
    qc_plot_topo_embeddings      = qc ? QC.out.plot_topo_embeddings : channel.empty()
    qc_plot_clustree             = qc ? QC.out.plot_clustree : channel.empty()
    qc_plot_cluster_comparison   = qc ? QC.out.plot_cluster_comparison : channel.empty()
    qc_qcplots_unfiltered        = qc ? QC.out.qcplots_unfiltered : channel.empty()
    qc_qcplots_cellcalling       = qc ? QC.out.qcplots_cellcalling : channel.empty()
    qc_qcplots_minFilter         = qc ? QC.out.qcplots_minFilter : channel.empty()
    qc_stats_unfiltered          = qc ? QC.out.stats_unfiltered : channel.empty()
    qc_stats_cellCalling         = qc ? QC.out.stats_cellCalling : channel.empty()
    qc_stats_minFilter           = qc ? QC.out.stats_minFilter : channel.empty()
    qc_batch_stats_unfiltered    = qc ? QC.out.batch_stats_unfiltered : channel.empty()
    qc_batch_stats_cellCalling   = qc ? QC.out.batch_stats_cellCalling : channel.empty()
    qc_batch_stats_minFilter     = qc ? QC.out.batch_stats_minFilter : channel.empty()

    outliers_madplots            = outliers ? OUTLIERS.out.madplots : channel.empty()
    outliers_csv_outliers        = outliers ? OUTLIERS.out.csv_outliers : channel.empty()
    outliers_adata_outliers      = outliers ? OUTLIERS.out.adata_outliers : channel.empty()
    outliers_log_outliers        = outliers ? OUTLIERS.out.log_outliers : channel.empty()
    outliers_plot_qc             = outliers ? OUTLIERS.out.plot_qc : channel.empty()
    outliers_plot_stats          = outliers ? OUTLIERS.out.plot_stats : channel.empty()
    outliers_plot_stats_batch    = outliers ? OUTLIERS.out.plot_stats_batch : channel.empty()
    outliers_plot_filter_summary = outliers ? OUTLIERS.out.plot_filter_summary : channel.empty()
    outliers_plot_proportions    = outliers ? OUTLIERS.out.plot_proportions : channel.empty()
    outliers_plot_topo_pca       = outliers ? OUTLIERS.out.plot_topo_pca : channel.empty()
    outliers_plot_topo_geom      = outliers ? OUTLIERS.out.plot_topo_geom : channel.empty()
    outliers_plot_topo_embeddings= outliers ? OUTLIERS.out.plot_topo_embeddings : channel.empty()
    outliers_topo_object         = outliers ? OUTLIERS.out.topo_object : channel.empty()
    outliers_plot_clustree       = outliers ? OUTLIERS.out.plot_clustree : channel.empty()
    outliers_plot_cluster_comparison= outliers ? OUTLIERS.out.plot_cluster_comparison : channel.empty()
    outliers_adata_cluster       = outliers ? OUTLIERS.out.adata_cluster : channel.empty()
}

output {


    /*
    * NB: Final adata for outliers etc is combine_doublets.out.adata
    */

    // adatas
    // raw - cell calling labelled
    qc_adata_joined_batches {
        path 'qc/anndatas'
        mode 'copy'
    }
    // final output
    qc_adata_doublets {
        path 'qc/anndatas'
        mode 'copy'
    }

    // plots
    qc_plot_barcode_rank {
        path 'qc/plots/cellcalling'
        mode 'copy'
    }
    qc_plot_doublets_comparison {
        path 'qc/plots/doublets'
        mode 'copy'
    }
    qc_plot_cluster_comparison {
        path 'qc/plots/clusters'
        mode 'copy'
    }
    qc_plot_clustree {
        path 'qc/plots/clusters'
        mode 'copy'
    }

    // cellbender
    qc_cellbender_h5 {
        path 'qc/anndatas/cellbender'
        mode 'copy'
    }
    qc_cellbender_report {
        path 'qc/reports/cellbender'
        mode 'copy'
    }
    qc_cellbender_log {
        path 'qc/reports/cellbender'
        mode 'copy'
    }
    qc_cellbender_pdf {
        path 'qc/reports/cellbender'
        mode 'copy'
    }
    qc_cellbender_metrics {
        path 'qc/reports/cellbender'
        mode 'copy'
    }

    // filter reports
    qc_stats_unfiltered {
        path 'qc/reports/stats'
        mode 'copy'
    }
    qc_stats_cellCalling {
        path 'qc/reports/stats'
        mode 'copy'
    }
    qc_stats_minFilter {
        path 'qc/reports/stats'
        mode 'copy'
    }
    qc_batch_stats_unfiltered {
        path 'qc/reports/stats'
        mode 'copy'
    }
    qc_batch_stats_cellCalling {
        path 'qc/reports/stats'
        mode 'copy'
    }
    qc_batch_stats_minFilter {
        path 'qc/reports/stats'
        mode 'copy'
    }

    // other reports
    qc_sessionInfo_scdblfinder {
        path 'qc/reports/doublets'
        mode 'copy'
    }

    // qc plots
    qc_qcplots_unfiltered {
        path 'qc/plots/filtering'
        mode 'copy'
    }
    qc_qcplots_cellcalling {
        path 'qc/plots/filtering'
        mode 'copy'
    }
    qc_qcplots_minFilter {
        path 'qc/plots/filtering'
        mode 'copy'
    }

    // topometry
    qc_plot_topo_pca {
        path 'qc/plots/topometry'
        mode 'copy'
    }
    qc_plot_topo_geom {
        path 'qc/plots/topometry'
        mode 'copy'
    }
    qc_plot_topo_embeddings {
        path 'qc/plots/topometry'
        mode 'copy'
    }

    // csvs
    qc_csv_scdblfinder {
        path 'qc/csv'
        mode 'copy'
    }
    qc_csv_vaeda {
        path 'qc/csv'
        mode 'copy'
    }

    // ---- outlier removal ----
    outliers_madplots {
        path 'outliers/plots/qc'
        mode 'copy'
    }
    outliers_csv_outliers {
        path 'outliers/reports'
        mode 'copy'
    }
    outliers_adata_outliers {
        path 'outliers/anndatas'
        mode 'copy'
    }
    outliers_log_outliers {
        path 'outliers/reports'
        mode 'copy'
    }
    outliers_plot_qc {
        path 'outliers/plots/qc'
        mode 'copy'
    }
    outliers_plot_stats {
        path 'outliers/plots/qc'
        mode 'copy'
    }
    outliers_plot_stats_batch {
        path 'outliers/plots/qc'
        mode 'copy'
    }
    outliers_plot_filter_summary {
        path 'outliers/plots/qc'
        mode 'copy'
    }
    outliers_plot_proportions {
        path 'outliers/plots/qc'
        mode 'copy'
    }
    outliers_plot_topo_pca {
        path 'outliers/plots/topo'
        mode 'copy'
    }
    outliers_plot_topo_geom {
        path 'outliers/plots/topo'
        mode 'copy'
    }
    outliers_plot_topo_embeddings {
        path 'outliers/plots/topo'
        mode 'copy'
    }
    outliers_topo_object {
        path 'outliers/anndatas'
        mode 'copy'
    }
    outliers_plot_clustree {
        path 'outliers/plots/clusters'
        mode 'copy'
    }
    outliers_plot_cluster_comparison {
        path 'outliers/plots/clusters'
        mode 'copy'
    }
    outliers_adata_cluster {
        path 'outliers/anndatas'
        mode 'copy'
    }
}
