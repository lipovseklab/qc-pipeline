/*
* Helper functions for main.nf: which stages run, the samplesheet, the contract check's arguments and the container
* images a run needs. Functions only (no processes), so main.nf reads as the order of the stages.
*/

include { samplesheetToList } from 'plugin/nf-schema'

// The stages in run order. A run goes from `start` to `stop`; each stage reads the AnnData of the stage before it.
def stageOrder() { ['cellbender', 'qc', 'outliers', 'clusters', 'programmes', 'communication'] }

// Stages whose v2 code is not built yet (build steps 4-6). A stub run passes through them so the wiring can be tested;
// a real run stops before it starts.
def pendingStages() { [clusters: 4, programmes: 5, communication: 6] }

/*
* The stages this run goes through, from params.start to params.stop.
*   start: default cellbender when params.cellbender is set, else qc
*   stop:  default programmes, or communication when labels are given (the one manual stop: labels come from a person)
*/
def stagesToRun() {
    def order = stageOrder()
    def start = params.start ?: (params.cellbender ? 'cellbender' : 'qc')
    def stop  = params.stop ?: (params.labels ? 'communication' : 'programmes')
    // CellBender runs inside the QC stage until build step 3, so a run cannot stop after it
    if( stop == 'cellbender' )
        error "stop: cellbender is not possible in this version: CellBender runs inside the qc stage. Use stop: qc"
    if( order.indexOf(stop) < order.indexOf(start) )
        error "stop (${stop}) comes before start (${start}). Stages run in this order: ${order.join(' → ')}"
    def stages = order.subList(order.indexOf(start), order.indexOf(stop) + 1)
    // CellBender runs only when asked for; starting at qc with cellbender set would ignore it, so say so
    if( 'cellbender' in stages && !params.cellbender )
        error "start: cellbender needs the cellbender setting (auto, or a CSV of settings per batch)"
    if( start == 'qc' && params.cellbender )
        log.warn "cellbender is set but the run starts at qc, so CellBender does not run. Leave out start to run it."
    // reading saved CellBender outputs comes with the v2 CellBender stage (build step 3)
    if( params.cellbender_h5 )
        error "cellbender_h5 is not used yet in this version (build step 3). Leave it out, and set cellbender to run CellBender."
    if( 'communication' in stages && !params.labels )
        error "The communication stage needs cell-type labels: set labels to a CSV (barcode or cluster, label) or " +
              "to an obs column. Without labels the run stops after programmes."
    // the outliers contract asks for v2 QC columns (pct_mito, pct_rrna, X_projection_qc) that the v1 QC code inside
    // the qc stage does not write yet, so a real run cannot start here until build step 3
    if( start == 'outliers' && !workflow.stubRun )
        error "start: outliers needs the output of the v2 qc stage, built in step 3. Start at qc for now."
    def pending = stages.findAll { s -> s in pendingStages() }
    if( pending && !workflow.stubRun )
        error "Stage(s) ${pending.join(', ')} are not built yet in this version " +
              "(v2 build steps ${pending.collect { s -> pendingStages()[s] }.join(', ')}). Set stop to an earlier stage."
    return stages
}

/*
* The dataset from the samplesheet (assets/schema_input.json): [meta, adata path]. One row per run for now.
* An adata path that is not absolute is taken from the samplesheet's own folder, so a samplesheet and its data can be
* moved together.
*/
def readSamplesheet() {
    def rows = samplesheetToList(params.input, "${projectDir}/assets/schema_input.json")
    if( rows.size() != 1 )
        error "The samplesheet ${params.input} must have exactly one dataset row (found ${rows.size()})"
    def (meta, adata) = rows[0]
    // optional columns left empty arrive as an empty list or string: make them null
    meta = meta.collectEntries { k, v -> [k, (v instanceof Collection || v == '') && !v ? null : v] }
    def path = adata.toString()
    def remote = (path =~ /^[A-Za-z][A-Za-z0-9+.-]*:\/\//).find()          // s3://, https://, ...
    def file_ = remote || path.startsWith('/') ? file(path) : file(params.input).parent.resolve(path)
    if( !workflow.stubRun && !file_.exists() )
        error "The samplesheet's adata ${path} was not found (looked for ${file_})"
    return [meta, file_]
}

// outliers_metrics as given, with any member left out taken from the defaults
def metricColumns() {
    [reads: 'mread_count', transcripts: 'tscp_count', genes: 'gene_count'] + (params.outliers_metrics ?: [:])
}

// labels: a CSV file (joined into obs by the communication stage) or the name of an obs column
def labelsColumn() {
    def labels = params.labels?.toString()
    return labels && !(labels ==~ /.*\.(csv|tsv)(\.gz)?$/) ? labels : 'label'
}

// shell-quote one value for a task script
def q(value) { "'" + value.toString().replace("'", "'\\''") + "'" }

/*
* Arguments of bin/check_contract.py for the stage a run starts at. Names come from the samplesheet (meta) and the
* settings; the species file and the GTF are passed as staged files, not paths, so they also work in a container.
*/
def contractArgs(String stage, Map meta) {
    // names are bound with '=', so a name that starts with '-' is not read as an option
    def named = [stage: stage, batch: meta.batch, sample: meta.sample,
                 metrics: groovy.json.JsonOutput.toJson(metricColumns()),
                 // rRNA genes are needed only by the rRNA rule, which the v1 outlier code inside the outliers stage
                 // does not apply (build step 3 adds it): 0 asks for none
                 'rrna-max': 0]
    // the outlier columns: the same names the outliers stage is given (legacyDataset)
    if( stage == 'outliers' ) named += ['doublet-column': doubletColumn(), 'qc-clusters': qcClusters()]
    if( params.outliers_ambient_column ) named['ambient-column'] = params.outliers_ambient_column
    if( meta.replicate )    named['replicate'] = meta.replicate
    if( meta.gene_symbols ) named['gene-symbols'] = meta.gene_symbols
    if( params.labels )     named['labels'] = labelsColumn()
    return named.collect { k, v -> "--${k}=${q(v)}" }.join(' ')
}

// a species given as a file is staged into the task; a name is looked up in assets/species/
def speciesFile() {
    def s = params.species.toString()
    return s.endsWith('.yaml') ? file(s) : file("${projectDir}/assets/species/${s}.yaml")
}

// The container images each stage uses (modules/local/*/main.nf), so a missing one stops the run at the start
def requiredImages(List stages) {
    def images = ['utricle-qc']                                  // the contract check
    if( 'cellbender' in stages ) images += ['cellbender']
    if( 'qc' in stages ) {
        images += ['utricle-qc', 'clustree']
        if( params.qc_doublets in ['scdblfinder', 'both'] ) images += ['r-clustering']
        if( params.qc_doublets in ['vaeda', 'both'] )       images += ['vaeda']
    }
    if( 'outliers' in stages ) images += ['utricle-qc', 'clustree']
    return images.unique()
}

def checkImages(List stages) {
    if( workflow.stubRun ) return
    // every task's image is <container_dir>/<name>.sif, so a container engine without the folder cannot start a task
    if( !params.container_dir ) {
        if( workflow.containerEngine )
            error "container_dir is not set, but ${workflow.containerEngine} is on: set container_dir to the folder of " +
                  "the .sif images (bin/helpers/setup-containers.sh downloads them)"
        return
    }
    def missing = requiredImages(stages).findAll { img -> !file("${params.container_dir}/${img}.sif").exists() }
    if( missing )
        error "This run needs these container images, not found in ${params.container_dir}: " +
              missing.collect { img -> "${img}.sif" }.join(', ') + "\n" +
              "Get them with: bin/helpers/setup-containers.sh --dest ${params.container_dir} ${missing.join(' ')}"
}

// the doublet calls the outliers stage reads: outliers_doublet_column, else the column qc_doublets writes
def doubletColumn() {
    def written = [scdblfinder: 'scDblFinder_calls', vaeda: 'vaeda_calls', both: 'scDblFinder_calls']
    return params.outliers_doublet_column ?: written[params.qc_doublets]
}

// qc_resolution as TopOMetry names it, checked against the resolutions the v1 TopOMetry step writes
def qcResolution() {
    // named as Python prints them (1, not 1.0)
    def written = ['0.2', '0.4', '0.6', '0.8', '1', '1.2']
    def res = new BigDecimal(params.qc_resolution.toString()).stripTrailingZeros().toPlainString()
    if( !(res in written) )
        error "qc_resolution ${params.qc_resolution} is not one of the resolutions the QC stage writes: ${written.join(', ')}"
    return res
}

// the QC clusters the outlier limits are computed in: outliers_clusters, else TopOMetry's clusters at qc_resolution
def qcClusters() {
    return params.outliers_clusters ?: "topo_clusters_ms_res${qcResolution()}"
}

/*
* Settings the v1 QC and outlier code inside the stages does not read yet (build step 3 wires them). The run stops if
* one of them was changed, so a record never lists a rule that did not run. Provenance lists the ones whose default
* does not run either (settings_not_applied); the rest are defaults the v1 code has built in (v1Defaults).
*/
def settingsNotApplied(List stages) {
    // the settings groups of the stages that run on v1 code (CellBender runs inside the qc stage)
    def groups = ['cellbender', 'qc', 'outliers'].findAll { g -> g in stages }
    if( !groups ) return []
    groups += ['run', 'report']                               // seed; the v1 QC plots have fixed formats
    // settings the stages do read, and run settings that are not rules of a stage
    def read = ['cellbender', 'cellbender_learning_rate', 'cellbender_fpr', 'cellbender_epochs',
                'qc_doublets', 'qc_resolution', 'outliers_clusters', 'outliers_doublet_column', 'outliers_mito_max',
                'input', 'outdir', 'start', 'stop', 'labels', 'subsets', 'species', 'genes_gtf', 'container_dir',
                'allow_dirty']
    def schema = new groovy.json.JsonSlurper().parse(file("${projectDir}/nextflow_schema.json").toFile())
    def defaults = groups.collectEntries { g -> schema['$defs'][g].properties.collectEntries { name, prop ->
        [name, prop.default] } }.findAll { name, _d -> !(name in read) }
    // the v1 QC plots read the Parse metric names, so a renamed metric is refused whenever QC runs
    if( 'qc' in stages ) defaults.outliers_metrics = schema['$defs'].outliers.properties.outliers_metrics.default
    def changed = defaults.findAll { name, value -> !sameValue(params[name], value) && !contractOnly(name) }
    if( changed )
        error "These settings are not used yet by the qc and outliers stages (v2 build step 3): " +
              changed.collect { name, _d -> "${name} = ${params[name]}" }.join('; ') + ". Leave them at their defaults."
    // the rRNA cap at 0 is applied: no rRNA rule, as in v1
    def notApplied = defaults.keySet() - v1Defaults()
    if( sameValue(params.outliers_rrna_max, 0) ) notApplied -= ['outliers_rrna_max']
    return notApplied.sort()
}

/*
* Settings that may be changed although the v1 code has no rule for them: outliers_rrna_max 0 (no rRNA rule, which is
* what v1 does), and outliers_ambient_column, which names, or blanks, the column the contract check looks for (v1 has
* no ambient rule). Their rules still do not run, so they stay in settings_not_applied.
*/
def contractOnly(String name) {
    return (name == 'outliers_rrna_max' && sameValue(params.outliers_rrna_max, 0)) || name == 'outliers_ambient_column'
}

// v2 settings whose default the v1 code applies as a fixed value: the 75,000 reads cap and the Parse metric names in
// bin/outlier_filter.py, min_genes / min_cells in bin/minimal_filter.py, the resolutions and projections in
// bin/topometry.py
def v1Defaults() {
    ['outliers_reads_max', 'outliers_metrics', 'qc_min_genes', 'qc_min_cells', 'qc_resolutions', 'qc_projections']
}

// equal settings values; numbers compare by value (444 == 444.0, 0.4 as Double == 0.4 from JSON)
def sameValue(a, b) {
    if( a instanceof Number && b instanceof Number ) return (a as BigDecimal) == (b as BigDecimal)
    return a == b
}

/*
* The settings map the v1 QC and outlier workflows (workflows/qc.nf, workflows/outliers.nf) read, built from the v2
* settings. Build step 3 replaces both workflows and this bridge.
*/
def legacyDataset(Map meta, List stages) {
    // qc_resolution checked whenever QC runs (also when outliers_clusters names the clusters), so a resolution
    // TopOMetry does not write is refused before the QC stage
    if( 'qc' in stages ) qcResolution()
    return [
        name            : meta.id,
        batch           : meta.batch,
        sample          : meta.sample,
        celltype_csv    : null,                       // cell typing was dropped in v2
        skip_cellbender : !('cellbender' in stages),  // start: qc skips CellBender even when it is set
        cellbender_csv  : cellbenderCsv(stages),
        doublets        : params.qc_doublets,
        clusters        : ('qc' in stages || 'outliers' in stages) ? qcClusters() : null,
        doublet_column  : doubletColumn(),
        mito_max        : params.outliers_mito_max,
        mito_mad_floor  : 1,                          // v1 rule; the mito MAD rule is removed in build step 3
    ]
}

// cellbender: a CSV of settings per batch (checked here, so a missing file stops the run before any task), or auto
def cellbenderCsv(List stages) {
    if( !('cellbender' in stages) || params.cellbender == 'auto' ) return null
    def csv = file(params.cellbender)
    if( !workflow.stubRun && !csv.exists() )
        error "The cellbender CSV ${params.cellbender} was not found (set cellbender to auto, or to a CSV of settings per batch)"
    return csv
}

/*
* Text settings go into task scripts (column names, file names), so they may not hold spaces, quotes or shell
* characters; nf-schema checks types and limits, not this. trace_report_suffix names files in pipeline_info/.
*/
def checkTextSettings() {
    // config_profile_* are descriptions set by institutional profiles, never used in a task
    def unsafe = params.findAll { k, v -> !k.startsWith('config_profile_') && v instanceof CharSequence &&
                                          (v.toString() =~ /[\s'"`;$\\|&<>]/).find() }
    if( unsafe )
        error "These settings may not contain spaces, quotes or shell characters: " +
              unsafe.collect { k, v -> "${k} = '${v}'" }.join('; ')
    if( !(params.trace_report_suffix.toString() ==~ /[A-Za-z0-9_.-]+/) )
        error "trace_report_suffix may only contain letters, digits, '_', '.' and '-' (it names files): " +
              "'${params.trace_report_suffix}'"
}
