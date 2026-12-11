/*
* Helper functions for main.nf: which stages run, the samplesheet, the contract check's arguments and the container
* images a run needs. Functions only (no processes), so main.nf reads as the order of the stages.
*/

include { samplesheetToList } from 'plugin/nf-schema'

// The stages in run order. A run goes from `start` to `stop`; each stage reads the AnnData of the stage before it.
def stageOrder() { ['cellbender', 'qc', 'doublets', 'outliers', 'clusters', 'programmes', 'communication'] }

// Stages whose v2 code is not built yet (build steps 4-6). A stub run passes through them so the wiring can be tested;
// a real run stops before it starts.
def pendingStages() { [clusters: 4, programmes: 5, communication: 6] }

/*
* The stages this run goes through, from params.start to params.stop.
*   start: default cellbender when cellbender or cellbender_h5 is set, else qc
*   stop:  default programmes, or communication when labels are given (the one manual stop: labels come from a person)
*/
def stagesToRun() {
    def order = stageOrder()
    def cellbender = params.cellbender || params.cellbender_h5
    def start = params.start ?: (cellbender ? 'cellbender' : 'qc')
    def stop  = params.stop ?: (params.labels ? 'communication' : 'programmes')
    if( order.indexOf(stop) < order.indexOf(start) )
        error "stop (${stop}) comes before start (${start}). Stages run in this order: ${order.join(' → ')}"
    def stages = order.subList(order.indexOf(start), order.indexOf(stop) + 1)
    // CellBender runs only when asked for; starting at qc with it set would ignore it, so say so
    if( 'cellbender' in stages && !cellbender )
        error "start: cellbender needs the cellbender setting (auto, or a CSV of settings per batch), or cellbender_h5"
    if( params.cellbender && params.cellbender_h5 )
        error "Set cellbender (run CellBender) or cellbender_h5 (read the outputs of an earlier run), not both"
    if( start != 'cellbender' && cellbender )
        log.warn "cellbender is set but the run starts at ${start}, so the CellBender stage does not run. Leave out start to run it."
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

// task arguments from a map: --name='value', bound with '=' so a value starting with '-' is not read as an option
def opts(Map named) { named.collect { k, v -> "--${k}=${q(v)}" }.join(' ') }

/*
* Arguments of bin/check_contract.py for the stage a run starts at. Names come from the samplesheet (meta) and the
* settings; the species file and the GTF are passed as staged files, not paths, so they also work in a container.
*/
def contractArgs(String stage, Map meta, List stages) {
    def named = [stage: stage, batch: meta.batch, sample: meta.sample,
                 metrics: metricsJson(),
                 // rRNA genes are needed only when the outliers stage applies the rRNA rule
                 'rrna-max': 'outliers' in stages ? params.outliers_rrna_max : 0]
    // the outlier columns: the same names the outliers stage is given (outlierArgs). The doublets stage checks them
    // too, because the outliers stage always follows it.
    if( stage in ['doublets', 'outliers'] ) named['qc-clusters'] = qcClusters()
    if( stage == 'outliers' ) named['doublet-column'] = doubletColumn()
    if( stage == 'doublets' && params.doublets_unit ) named['doublet-unit'] = params.doublets_unit
    if( params.outliers_ambient_column ) named['ambient-column'] = params.outliers_ambient_column
    if( meta.replicate )    named['replicate'] = meta.replicate
    if( meta.gene_symbols ) named['gene-symbols'] = meta.gene_symbols
    if( params.labels )     named['labels'] = labelsColumn()
    return opts(named)
}

// --metrics for the scripts: the obs columns of reads, transcripts and genes, as JSON
def metricsJson() { groovy.json.JsonOutput.toJson(metricColumns()) }
def metricsArg() { opts(metrics: metricsJson()) }

// a species given as a file is staged into the task; a name is looked up in assets/species/
def speciesFile() {
    def s = params.species.toString()
    return s.endsWith('.yaml') ? file(s) : file("${projectDir}/assets/species/${s}.yaml")
}

// The container images each stage uses (modules/local/*/main.nf), so a missing one stops the run at the start
def requiredImages(List stages) {
    def images = ['qc']                          // the contract check, qc, doublet inputs, outliers and the QC report
    if( 'cellbender' in stages && params.cellbender ) images += ['cellbender']
    if( 'doublets' in stages ) {
        if( params.doublets_method in ['scdblfinder', 'both'] ) images += ['r-clustering']
        if( params.doublets_method in ['vaeda', 'both'] )       images += ['vaeda']
    }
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

// the doublet calls the outlier rule reads: outliers_doublet_column, else the column the qc stage writes
def doubletColumn() { params.outliers_doublet_column ?: 'doublet' }

// the clusters the outlier limits are computed in: outliers_clusters, else the QC clusters (at qc_resolution)
def qcClusters() { params.outliers_clusters ?: 'cluster_qc' }

// the doublet unit: doublets_unit, else the batch
def doubletUnit(Map meta) { params.doublets_unit ?: meta.batch }

// a number as Python prints it in a column name (1, not 1.0)
def plain(value) { new BigDecimal(value.toString()).stripTrailingZeros().toPlainString() }

// TopOMetry's settings for the qc stage (bin/topometry.py)
def topometryArgs() {
    if( !params.qc_resolutions.any { r -> plain(r) == plain(params.qc_resolution) } )
        error "qc_resolution ${params.qc_resolution} is not one of qc_resolutions (${params.qc_resolutions.join(', ')})"
    def named = [basis: params.qc_basis, resolutions: params.qc_resolutions.collect { r -> plain(r) }.join(','),
                 resolution: plain(params.qc_resolution), leiden: params.qc_leiden,
                 'n-neighbors': params.qc_n_neighbors, projections: params.qc_projections.join(','),
                 'id-method': params.qc_id_method, 'id-ks': params.qc_id_ks, 'id-quantile': params.qc_id_quantile,
                 'id-min-components': params.qc_id_min_components, 'id-max-components': params.qc_id_max_components,
                 'pca-comps': params.qc_pca_comps, 'pca-npcs': params.qc_pca_npcs]
    if( params.qc_n_hvgs ) named['n-hvgs'] = params.qc_n_hvgs
    return opts(named)
}

// the outlier rule's settings (bin/outliers_flag.py)
def outlierArgs() {
    opts(clusters: qcClusters(), 'doublet-column': doubletColumn(), metrics: metricsJson(),
         nmads: params.outliers_nmads, transform: params.outliers_transform, 'reads-max': params.outliers_reads_max,
         'mito-max': params.outliers_mito_max, 'rrna-max': params.outliers_rrna_max,
         'ambient-column': params.outliers_ambient_column ?: '', 'ambient-max': params.outliers_ambient_max,
         'min-nuclei': params.outliers_min_nuclei)
}

// the QC report's names (bin/qc_report.py); a doublet unit other than the batch is drawn as a grid
def reportArgs() {
    def named = [metrics: metricsJson()]
    if( params.doublets_unit ) named['well'] = params.doublets_unit
    return opts(named)
}

// cellbender: a CSV of settings per batch (checked here, so a missing file stops the run before any task), or auto
def cellbenderCsv() {
    if( !params.cellbender || params.cellbender == 'auto' ) return null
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
                                          (v.toString() =~ /[\s'"`;$\\|&<>()*?\[\]{}!#~]/).find() }
    if( unsafe )
        error "These settings may not contain spaces, quotes or shell characters (; \$ | & < > ( ) * ? [ ] { } ! # ~): " +
              unsafe.collect { k, v -> "${k} = '${v}'" }.join('; ')
    if( !(params.trace_report_suffix.toString() ==~ /[A-Za-z0-9_.-]+/) )
        error "trace_report_suffix may only contain letters, digits, '_', '.' and '-' (it names files): " +
              "'${params.trace_report_suffix}'"
}
