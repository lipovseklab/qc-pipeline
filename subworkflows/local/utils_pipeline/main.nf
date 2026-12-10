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
    if( order.indexOf(stop) < order.indexOf(start) )
        error "stop (${stop}) comes before start (${start}). Stages run in this order: ${order.join(' → ')}"
    def stages = order.subList(order.indexOf(start), order.indexOf(stop) + 1)
    // CellBender runs only when asked for; starting at qc with cellbender set would ignore it, so say so
    if( 'cellbender' in stages && !params.cellbender )
        error "start: cellbender needs the cellbender setting (auto, or a CSV of settings per batch)"
    if( start == 'qc' && params.cellbender )
        log.warn "cellbender is set but the run starts at qc, so CellBender does not run. Leave out start to run it."
    if( 'communication' in stages && !params.labels )
        error "The communication stage needs cell-type labels: set labels to a CSV (barcode or cluster, label) or " +
              "to an obs column. Without labels the run stops after programmes."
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
    def args = ['--stage', stage, '--batch', q(meta.batch), '--sample', q(meta.sample),
                '--metrics', q(groovy.json.JsonOutput.toJson(metricColumns())),
                '--doublet-column', q(params.outliers_doublet_column ?: 'doublet'),
                '--ambient-column', q(params.outliers_ambient_column),
                '--rrna-max', params.outliers_rrna_max]
    if( meta.replicate )    args += ['--replicate', q(meta.replicate)]
    if( meta.gene_symbols ) args += ['--gene-symbols', q(meta.gene_symbols)]
    if( params.labels )     args += ['--labels', q(labelsColumn())]
    return args.join(' ')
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
    if( workflow.stubRun || !params.container_dir ) return
    def missing = requiredImages(stages).findAll { img -> !file("${params.container_dir}/${img}.sif").exists() }
    if( missing )
        error "This run needs these container images, not found in ${params.container_dir}: " +
              missing.collect { img -> "${img}.sif" }.join(', ') + "\n" +
              "Get them with: bin/helpers/setup-containers.sh --dest ${params.container_dir} ${missing.join(' ')}"
}

/*
* The settings map the v1 QC and outlier workflows (workflows/qc.nf, workflows/outliers.nf) read, built from the v2
* settings. Build step 3 replaces both workflows and this bridge.
*/
def legacyDataset(Map meta) {
    def doublet_columns = [scdblfinder: 'scDblFinder_calls', vaeda: 'vaeda_calls', both: 'scDblFinder_calls']
    [
        name            : meta.id,
        batch           : meta.batch,
        sample          : meta.sample,
        celltype_csv    : null,                       // cell typing was dropped in v2
        skip_cellbender : !params.cellbender,
        cellbender_csv  : params.cellbender && params.cellbender != 'auto' ? file(params.cellbender) : null,
        doublets        : params.qc_doublets,
        clusters        : params.outliers_clusters ?: "topo_clusters_ms_res${params.qc_resolution}",
        doublet_column  : params.outliers_doublet_column ?: doublet_columns[params.qc_doublets],
        mito_max        : params.outliers_mito_max,
        mito_mad_floor  : 1,                          // v1 rule; the mito MAD rule is removed in build step 3
    ]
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
