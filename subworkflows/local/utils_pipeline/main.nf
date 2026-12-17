/*
* Helper functions for main.nf: which stages run, the samplesheet, the contract check's arguments and the container
* images a run needs. Functions only (no processes), so main.nf reads as the order of the stages.
*/

include { samplesheetToList } from 'plugin/nf-schema'

// The stages in run order. A run goes from `start` to `stop`; each stage reads the AnnData of the stage before it.
def stageOrder() { ['cellbender', 'qc', 'doublets', 'outliers', 'clusters', 'programmes', 'communication'] }

/*
* The stages this run goes through, from params.start to params.stop.
*   start: default cellbender when cellbender or cellbender_h5 is set, else qc
*   stop:  default programmes, or communication when labels are given (the one manual stop: labels come from a person)
*          for the whole data (labels) or a subset (its labels)
*/
def stagesToRun() {
    def order = stageOrder()
    def cellbender = params.cellbender || params.cellbender_h5
    def start = params.start ?: (cellbender ? 'cellbender' : 'qc')
    def labelled = communicationScopes()
    def stop  = params.stop ?: (labelled ? 'communication' : 'programmes')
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
    if( 'communication' in stages && !labelled )
        error "The communication stage needs cell-type labels: set labels to a CSV (barcode or cluster, label) or " +
              "to an obs column, or give a subset its own labels. Without labels the run stops after programmes."
    if( 'communication' in stages ) {
        communicationResource()                  // stops now if there is none
        labelled.findAll { s -> s.labels_csv }.each { s ->
            if( !workflow.stubRun && !file(s.labels).exists() )
                error "The labels CSV ${s.labels} (${s.scope ?: 'whole data'}) was not found"
        }
    }
    if( stages.any { s -> s in ['clusters', 'programmes', 'communication'] } )
        log.info "Reference files (resources_dir): ${resourcesDir()}"
    return stages
}

// settings renamed in v2.0.0: name the new setting, before nf-schema reports the old one as unknown
def checkRenamedSettings() {
    def renamed = [qc_min_cells: 'qc_min_cells_per_gene', clusters_min_cells: 'clusters_min_cells_per_gene']
    def used = renamed.findAll { old, _new -> params.containsKey(old) }
    if( used )
        error used.collect { old, now -> "${old} is now ${now} (v2.0.0). Rename it in your params file." }.join('\n')
}

// a new run in an outdir that holds an earlier run would mix the two runs' files: stop at launch, before any task.
// -resume continues the earlier run; overwrite: true writes over it (with a warning).
def checkOutdir() {
    def earlier = file("${params.outdir}/pipeline_info/provenance.json")
    if( workflow.resume || !earlier.exists() )
        return
    def started = null
    try {
        started = new groovy.json.JsonSlurper().parseText(earlier.text)?.run?.started
    } catch( Exception e ) {
        log.debug "could not read ${earlier}: ${e.message}"
    }
    def when = started ? started.toString().take(16).replace('T', ' ') : 'an unknown date'
    if( params.overwrite ) {
        log.warn "overwrite: true: this run writes over the run from ${when} in ${params.outdir}"
        return
    }
    error "${params.outdir} holds a run from ${when}. Use a new outdir, add -resume to continue that run, or set overwrite: true to write over it."
}

/*
* The dataset from the samplesheet (assets/schema_input.json): [meta, adata path]. One row per run for now.
* An adata path that is not absolute is taken from the samplesheet's own folder, so a samplesheet and its data can be
* moved together. The adata setting replaces the path (not the column names) when the run starts at a later stage:
* the first stage (cellbender, else qc) must read the samplesheet's raw data.
*/
def readSamplesheet(List stages) {
    def rows = samplesheetToList(params.input, "${projectDir}/assets/schema_input.json")
    if( rows.size() != 1 )
        error "The samplesheet ${params.input} must have exactly one dataset row (found ${rows.size()})"
    def (meta, adata) = rows[0]
    // optional columns left empty arrive as an empty list or string: make them null
    meta = meta.collectEntries { k, v -> [k, (v instanceof Collection || v == '') && !v ? null : v] }
    def path = adata.toString()
    if( params.adata ) {
        def first = params.cellbender || params.cellbender_h5 ? 'cellbender' : 'qc'
        if( stages.first() == first )
            error "The adata setting is only for a run that starts after ${first}: set start to the stage that " +
                  "reads it (e.g. start: outliers), or give the AnnData in the samplesheet"
        log.info "adata: ${params.adata} (instead of the samplesheet's ${path})"
        path = params.adata.toString()
    }
    def remote = (path =~ /^[A-Za-z][A-Za-z0-9+.-]*:\/\//).find()          // s3://, https://, ...
    // the adata setting, like any setting, is taken from where the run is launched
    def file_ = remote || path.startsWith('/') || params.adata ? file(path) : file(params.input).parent.resolve(path)
    def what = params.adata ? 'The adata setting' : "The samplesheet's adata"
    if( !workflow.stubRun && !file_.exists() )
        error "${what} ${path} was not found (looked for ${file_})"
    return [meta, file_]
}

// outliers_metrics as given, with any member left out taken from the defaults
def metricColumns() {
    [reads: 'mread_count', transcripts: 'tscp_count', genes: 'gene_count'] + (params.outliers_metrics ?: [:])
}

// a labels setting that names a table (joined into obs by the communication stage), not an obs column
def isTable(String labels) { labels ==~ /.*\.(csv|tsv)(\.gz)?$/ }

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
    if( stage == 'communication' ) {
        named['label-columns'] = groovy.json.JsonOutput.toJson(labelColumns())
        named['labels-inherited'] = groovy.json.JsonOutput.toJson(labelsInherited())
    }
    if( stage == 'clusters' ) named['settings-obs'] = groovy.json.JsonOutput.toJson(clustersObs())
    if( stage == 'programmes' ) {
        def subsets = (params.subsets ?: []).collect { sub -> sub.name }
        if( subsets ) named['subsets'] = subsets.join(',')
        named['settings-obs'] = groovy.json.JsonOutput.toJson(programmesObs())
    }
    def args = opts(named)
    return stage == 'programmes' && params.programmes_hvgs ? "${args} --hvgs-given" : args
}

// --metrics for the scripts: the obs columns of reads, transcripts and genes, as JSON
def metricsJson() { groovy.json.JsonOutput.toJson(metricColumns()) }
def metricsArg() { opts(metrics: metricsJson()) }

// how CellBender ran, for the QC report's Methods (bin/cellbender_join.py --source ...)
def cellbenderRunArgs() {
    if( params.cellbender_h5 ) return opts(source: 'files')
    return opts(source: 'run', fpr: params.cellbender_fpr, epochs: params.cellbender_epochs,
                'learning-rate': params.cellbender_learning_rate, expected: cellbenderCsv() ? 'csv' : 'own')
}

// a species given as a file is staged into the task; a name is looked up in assets/species/
def speciesFile() {
    def s = params.species.toString()
    return s.endsWith('.yaml') ? file(s) : file("${projectDir}/assets/species/${s}.yaml")
}

// The container images each stage uses (modules/local/*/main.nf), so a missing one stops the run at the start
def requiredImages(List stages) {
    def images = ['scanpy']                      // the contract check, qc, doublet inputs, outliers and the QC report
    if( 'cellbender' in stages && params.cellbender ) images += ['cellbender']
    if( 'clusters' in stages ) images += ['clusters']   // edgeR; the Python steps use scanpy
    if( 'programmes' in stages ) images += ['programmes']
    if( 'communication' in stages ) images += ['communication']
    if( 'doublets' in stages ) {
        if( params.doublets_method in ['scdblfinder', 'both'] ) images += ['doublets']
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

// the doublet calls the outlier rule reads: outliers_doublet_column, else the column the doublets stage writes
def doubletColumn() { params.outliers_doublet_column ?: 'doublet' }

// the clusters the outlier limits are computed in: outliers_clusters, else the QC clusters (at qc_resolution)
def qcClusters() { params.outliers_clusters ?: 'cluster_qc' }

// the doublet unit: doublets_unit, else the batch
def doubletUnit(Map meta) { params.doublets_unit ?: meta.batch }

// a number as Python prints it in a column name (1, not 1.0)
def plain(value) { new BigDecimal(value.toString()).stripTrailingZeros().toPlainString() }

// TopOMetry's graph settings, shared by the qc and clusters stages (bin/topometry.py, bin/clusters.py split)
def topometryGraphSettings() {
    qcGraphParams().collectEntries { option, name -> [option, params[name]] }
}

// option -> qc_* setting of the TopOMetry graph (core/graph_args.py); also listed in the clusters stage record
def qcGraphParams() {
    ['n-neighbors': 'qc_n_neighbors', 'id-method': 'qc_id_method', 'id-ks': 'qc_id_ks',
     'id-quantile': 'qc_id_quantile', 'id-min-components': 'qc_id_min_components',
     'id-max-components': 'qc_id_max_components', 'pca-comps': 'qc_pca_comps', 'pca-npcs': 'qc_pca_npcs']
}

// TopOMetry's settings for the qc stage (bin/topometry.py)
def topometryArgs() {
    if( !params.qc_resolutions.any { r -> plain(r) == plain(params.qc_resolution) } )
        error "qc_resolution ${params.qc_resolution} is not one of qc_resolutions (${params.qc_resolutions.join(', ')})"
    def named = [basis: params.qc_basis, resolutions: params.qc_resolutions.collect { r -> plain(r) }.join(','),
                 resolution: plain(params.qc_resolution), leiden: params.qc_leiden,
                 projections: params.qc_projections.join(',')] + topometryGraphSettings()
    if( params.qc_n_hvgs ) named['n-hvgs'] = params.qc_n_hvgs
    return opts(named)
}

/*
* The scopes of the clusters stage: the whole data, then each subset. Names follow <thing>_<scope>: the whole data has
* no scope (obs cluster, folder clusters/), a subset its name (obs cluster_<name>, folder clusters_<name>/).
*   scope   '' or the subset name (column names)      subset  'all' or the subset name (tables, tags)
*   record  uns key and file names                    folder  output folder       where  {column: [values]}
*/
def clusterScopes() {
    def scopes = [[scope: '', subset: 'all', record: 'clusters', folder: 'clusters', where: [:]]]
    (params.subsets ?: []).each { s ->
        def where = s.where ?: [(s.column): s.values]
        def name = s.name.toString()            // name: 0 is the subset '0', not the whole data
        scopes << [scope: name, subset: name, record: "clusters_${name}", folder: "clusters_${name}", where: where]
    }
    return scopes
}

/*
* The subsets setting, checked at launch with the rules of its schema entry (nf-schema skips it: nextflow.config).
* Each subset: a name (letters, digits, _; not 'all'; unique), and either column + values or where.
*/
def checkSubsets() {
    def subsets = params.subsets
    if( subsets == null ) return
    if( !(subsets instanceof List) ) badSubsets("expected a list, got '${subsets}'")
    def names = []
    subsets.eachWithIndex { s, i ->
        if( !(s instanceof Map) ) badSubsets("subset ${i + 1} is not a {name, ...} entry")
        def extra = s.keySet() - ['name', 'column', 'values', 'where', 'labels', 'compare_within']
        if( extra ) badSubsets("subset ${i + 1} has unknown keys ${extra}")
        if( !(s.name ==~ /[A-Za-z0-9_]+/) ) badSubsets("subset ${i + 1}: the name '${s.name ?: ''}' must be letters, digits or _")
        if( s.name == 'all' ) badSubsets("a subset may not be called 'all' (the tables use it for the whole data)")
        def byColumn = s.containsKey('column') || s.containsKey('values')
        if( byColumn == s.containsKey('where') ) badSubsets("subset ${s.name} needs either column and values, or where")
        if( byColumn && !(s.column instanceof CharSequence && s.values instanceof List && s.values) )
            badSubsets("subset ${s.name}: column must be a column name and values a non-empty list")
        if( !byColumn && !(s.where instanceof Map && s.where) )
            badSubsets("subset ${s.name}: where must be {column: value or [values], ...}")
        if( s.containsKey('labels') && !(s.labels instanceof CharSequence && s.labels) )
            badSubsets("subset ${s.name}: labels must be an obs column name or a CSV path")
        if( s.labels && (s.labels.toString() =~ /[\s'"`;$\\|&<>()*?\[\]{}!#~]/).find() )
            badSubsets("subset ${s.name}: labels may not contain spaces, quotes or shell characters")
        // compare_within: an obs column, or null for none in this subset (when communication_compare_within is set)
        if( s.compare_within != null && !(s.compare_within instanceof CharSequence && s.compare_within) )
            badSubsets("subset ${s.name}: compare_within must be an obs column name, or null for none")
        if( s.compare_within && (s.compare_within.toString() =~ /[\s'"`;$\\|&<>()*?\[\]{}!#~]/).find() )
            badSubsets("subset ${s.name}: compare_within may not contain spaces, quotes or shell characters")
        // the subset goes into a task command as JSON in single quotes
        if( groovy.json.JsonOutput.toJson(s).contains("'") ) badSubsets("subset ${s.name}: values may not contain a single quote")
        names << s.name.toString()          // name: 123 and name: '123' write the same folder
    }
    if( names.size() != names.unique(false).size() ) badSubsets("names must differ (${names.join(', ')})")
}

def badSubsets(String why) {
    error "subsets: ${why}. Each subset is {name, column, values} or {name, where}, with optional labels and " +
          "compare_within, e.g. {name: coastal, column: habitat, values: [coast, estuary], labels: cell_type}"
}

// the obs columns the clusters settings name: subset columns, and dispersion groups and describe when set
def clustersObs() {
    def cols = [:]
    (params.subsets ?: []).each { s ->
        (s.where ? s.where.keySet() : [s.column]).each { c -> cols["subset ${s.name} column ${c}".toString()] = c }
    }
    if( params.clusters_dispersion_groups ) cols['dispersion groups'] = params.clusters_dispersion_groups
    if( params.clusters_describe )     cols['describe column'] = params.clusters_describe
    return cols
}

def resolutionList(values) { values.collect { r -> plain(r) }.join(',') }

// a start resolution's name in file names, as res_key in bin/clusters.py: rounded half up to 6 significant digits
// (res0.6, res1)
def resKey(r) {
    def rule = new java.math.MathContext(6, java.math.RoundingMode.HALF_UP)
    'res' + new BigDecimal(r.toString()).round(rule).stripTrailingZeros().toPlainString()
}

// the clusters stage: the scope's nuclei and genes (bin/clusters.py prepare); the replicate and the
// clusters_dispersion_groups column are checked there (no missing values in the scope), before the TopOMetry fit
def clustersPrepareArgs(Map meta) {
    opts(['min-cells': params.clusters_min_cells_per_gene, replicate: meta.replicate ?: '',
          'dispersion-groups': params.clusters_dispersion_groups ?: ''])
}

// the clusters stage: TopOMetry on the full counts of a scope (no Leiden: the clusters come from the splits)
def clustersTopometryArgs() {
    def named = [basis: params.clusters_basis, leiden: params.qc_leiden, projections: params.qc_projections.join(',')] +
                topometryGraphSettings()
    if( params.qc_n_hvgs ) named['n-hvgs'] = params.qc_n_hvgs
    return opts(named)
}

// the clusters stage: the groups the count split estimates the overdispersion within (bin/clusters.py groups): the
// clusters_dispersion_groups column, else Leiden on the scope's graph with the seed and Leiden settings of the splits
def clustersGroupsArgs(Map meta) {
    // the step writes dispersion_group[_<subset>]: a replicate column of that name would lose its replicate IDs
    def written = clusterScopes().collect { c -> c.scope ? "dispersion_group_${c.scope}".toString() : 'dispersion_group' }
    if( meta.replicate && meta.replicate in written )
        error "The samplesheet's replicate column '${meta.replicate}' has the name of a column the clusters stage " +
              "writes (the dispersion groups). Rename it in the AnnData and the samplesheet."
    opts([replicate: meta.replicate ?: '', column: params.clusters_dispersion_groups ?: '',
          resolution: params.clusters_dispersion_resolution, leiden: params.qc_leiden])
}

// the clusters stage: one count split (bin/clusters.py split)
def clustersSplitArgs(Map meta) {
    opts([replicate: meta.replicate ?: '',
          resolutions: resolutionList(params.clusters_resolutions), 'max-nuclei': params.clusters_max_nuclei,
          'min-share': params.clusters_min_share, leiden: params.qc_leiden] + topometryGraphSettings())
}

// the clusters stage: the rules over all splits (bin/clusters.py combine)
def clustersCombineArgs(Map meta) {
    // checked here, before any split runs: combine would only fail after every split and test
    if( params.clusters_min_found > params.clusters_splits )
        error "clusters_min_found (${params.clusters_min_found}) is more than clusters_splits (${params.clusters_splits})"
    // a nucleus-level test samples at most max_nuclei per cluster, then leaves out clusters below min_nuclei
    if( params.clusters_min_nuclei > params.clusters_max_nuclei )
        error "clusters_min_nuclei (${params.clusters_min_nuclei}) is more than clusters_max_nuclei (${params.clusters_max_nuclei})"
    // two values must not share a name: the same rule as res_key in bin/clusters.py (6 significant digits, half up)
    def names = params.clusters_resolutions.collect { r -> resKey(r) }
    if( names.size() != names.unique(false).size() )
        error "clusters_resolutions must differ in their first 6 significant digits (${params.clusters_resolutions.join(', ')})"
    opts([replicate: meta.replicate ?: '',
          resolutions: resolutionList(params.clusters_resolutions), 'max-nuclei': params.clusters_max_nuclei,
          'min-jaccard': params.clusters_min_jaccard, 'min-found': params.clusters_min_found,
          describe: params.clusters_describe ?: ''])
}

// every clusters setting, the qc_* settings the stage also uses (TopOMetry and Leiden, topometryGraphSettings), and the
// seed, as JSON, for the stage record (uns) and the workbook's info tab
def clustersSettings() {
    def qc = qcGraphParams().values() + ['qc_n_hvgs', 'qc_projections', 'qc_leiden']   // clustersTopometryArgs
    groovy.json.JsonOutput.toJson(params.findAll { k, _v -> k.startsWith('clusters_') || k == 'seed' || k in qc }.sort())
}

// the folder of the reference files: resources_dir, else the pipeline's assets/resources
def resourcesDir() { params.resources_dir ?: "${projectDir}/assets/resources" }

// the command that writes a missing reference file into resourcesDir(): fetch_resources.py, or for the ligand-receptor
// resource (liana) the helper in the communication image. A species given as a .yaml file: <species> stands for its name
def resourceCommand(String key, String name) {
    def s = params.species.toString()
    def species = s.endsWith('.yaml') ? '<species>' : s
    def images = params.container_dir ?: '<container_dir>'
    key == 'liana' ? "apptainer exec ${images}/communication.sif python bin/helpers/build_liana_resource.py " +
                     "--species ${species} --out ${resourcesDir()}/${name ?: '<file>'}"
                   : "apptainer exec ${images}/programmes.sif python bin/helpers/fetch_resources.py --species ${species} " +
                     "--outdir ${resourcesDir()}"
}

// A gene-set resource the species file names (resources: <key>), from resourcesDir() (bin/helpers/fetch_resources.py); null
// when it is not named or not there, with a warning that says what runs without it.
def speciesResource(String key, String without) {
    def spec = new org.yaml.snakeyaml.Yaml().load(speciesFile().text)
    def name = spec?.resources?.get(key)
    // a plain file name: the name reaches a task command, and must not leave the resources folder
    if( name && !(name ==~ /[A-Za-z0-9][A-Za-z0-9_.+-]*/) )
        error "species file: resources.${key} must be a file name (letters, digits, _ . + -), got '${name}'"
    if( key == 'go_gmt' && name && !name.endsWith('.gmt') )
        error "species file: resources.go_gmt must be a .gmt file, got '${name}'"
    def f = name ? file("${resourcesDir()}/${name}") : null
    if( f?.exists() ) return f
    if( !workflow.stubRun )
        log.warn "No ${key} (${name ?: "no ${key} in the species file"}, not in ${resourcesDir()}): ${without}. " +
                 "Get it with: ${resourceCommand(key, name)}"
    return null
}

// The reference files this run can read, by role: the species file, genes_gtf, the species file's resources in
// resourcesDir(), communication_resource and programmes_hvgs; only those that exist. For provenance.json (their sha256).
// No warnings here: speciesResource() warns when a stage needs a missing one. The stages download nothing at run time.
def referenceFiles() {
    def files = [species: speciesFile()]
    def named = new org.yaml.snakeyaml.Yaml().load(speciesFile().text)?.resources ?: [:]
    ['go_gmt', 'progeny', 'collectri', 'liana'].each { k ->
        if( named[k] && named[k] ==~ /[A-Za-z0-9][A-Za-z0-9_.+-]*/ )
            files[k] = file("${resourcesDir()}/${named[k]}")
    }
    if( params.genes_gtf )              files.genes_gtf = file(params.genes_gtf)
    if( params.communication_resource ) files.communication_resource = file(params.communication_resource)
    if( params.programmes_hvgs )        files.programmes_hvgs = file(params.programmes_hvgs)
    return files.findAll { _k, f -> f.exists() }
}

// GO biological process gene sets for camera; without them the clusters stage runs without camera
def goGmt() { speciesResource('go_gmt', 'the clusters stage runs without camera') ?: [] }

/*
* The scopes of the programmes stage: those of the clusters stage (clusterScopes), with programmes record and folder
* names: uns programmes / programmes_<name>, folder programmes/ / programmes_<name>/.
*/
def programmesScopes() {
    clusterScopes().collect { s -> s + [record: s.scope ? "programmes_${s.scope}" : 'programmes',
                                        folder: s.scope ? "programmes_${s.scope}" : 'programmes'] }
}

// the programmes_selected_k of one scope (by subset name, 'all' = the whole data); 0 = the k rule. Kept out of the
// scope meta, so a new k reuses the cached prepare and factorize tasks (-resume) and only the consensus runs again
// Names compared as text: a subset may be called 123, which YAML reads as a number
def programmesSelectedK(subset) {
    (params.programmes_selected_k ?: [:]).find { name, _k -> name.toString() == subset.toString() }?.value ?: 0
}

// stop before any factorisation if a scope's programmes_selected_k is not in its k grid (prepare's grid.json)
def checkSelectedKInGrid(Map meta, prepared) {
    def k = programmesSelectedK(meta.subset)
    def grid = new groovy.json.JsonSlurper().parse(prepared.resolve('grid.json')).k    // null in a stub run
    if( k && grid != null && !(k in grid) )
        error "programmes_selected_k ${k} for ${meta.subset} is not in its k grid ${grid}: change it, or add it to " +
              "programmes_k"
}

/*
* programmes_selected_k, checked at launch with the rules of its schema entry (nf-schema skips it, as it skips subsets:
* nextflow.config): a map of scope name ('all' or a subset name) to a k of at least 2.
*/
def checkProgrammesSelectedK() {
    def chosen = params.programmes_selected_k
    if( chosen == null ) return
    if( !(chosen instanceof Map) )
        error "programmes_selected_k: expected a k per scope, e.g. {all: 40, neurons: 20}; got '${chosen}'"
    def names = clusterScopes()*.subset*.toString()
    def unknown = chosen.keySet()*.toString() - names
    if( unknown )
        error "programmes_selected_k names ${unknown.join(', ')}, which are not scopes. Use 'all' for the whole data " +
              "or a subset name: ${names.join(', ')}"
    def bad = chosen.findAll { _name, k -> !(k instanceof Integer) || k < 2 }
    if( bad )
        error "programmes_selected_k: each k must be a whole number of at least 2: ${bad}"
}

// the number of k values in the grid: the k setting, else k_steps (bin/programme_rules/k_rule.py default_grid)
def programmesKCount() { params.programmes_k ? params.programmes_k.unique().size() : params.programmes_k_steps }

// cNMF workers per scope: every factorisation of every k, stride factorisations per worker
def programmesWorkers() {
    Math.max(1, Math.ceil(params.programmes_n_iters * programmesKCount() / params.programmes_stride) as int)
}

// the programmes stage: the grid and the factorisations (bin/programmes.py prepare)
def programmesPrepareArgs() {
    def named = ['k-step': params.programmes_k_step, 'k-steps': params.programmes_k_steps,
                 'n-iters': params.programmes_n_iters]
    def args = opts(named)
    return params.programmes_k ? "${args} --k ${params.programmes_k.join(' ')}" : args
}

// the programmes stage: the k rule and the consensus (bin/programmes.py consensus)
def programmesConsensusArgs() {
    def named = [cosine: plain(params.programmes_k_rule_cosine),
                 threshold: plain(params.programmes_threshold ?: 0)]
    return "${opts(named)} --r ${params.programmes_k_rule_reproducibility.collect { r -> plain(r) }.join(' ')}"
}

// the programmes stage: the GEP analysis (bin/programmes.py finish). `resources`: programmesResources(); each file is
// passed by its role, under the name it is staged as (modules/local/programmes_finish: resources/<file>)
def programmesFinishArgs(Map resources) {
    def flag = [go_gmt: 'gmt', progeny: 'progeny', collectri: 'collectri']
    opts([order: params.programmes_order ?: '', 'min-cells': params.programmes_min_cells_group,
          'membership-genes': params.programmes_membership_genes, 'membership-r2': plain(params.programmes_membership_r2),
          'membership-rho': plain(params.programmes_membership_rho),
          'programme-rho': plain(params.programmes_programme_rho)] +
         resources.collectEntries { role, f -> [flag[role], "resources/${f.name}"] })
}

// the programmes report (bin/programmes_report.py)
def programmesReportArgs() {
    opts(group: params.programmes_group ?: '')     // cluster names: the clusters stage's record (clusters_describe)
}

// the gene-set resources of the GEP analysis that are present, by role: [go_gmt: file, progeny: file, collectri: file]
def programmesResources() {
    def without = 'the GEP analysis runs without this database'
    ['go_gmt', 'progeny', 'collectri'].collectEntries { k -> [k, speciesResource(k, without)] }
        .findAll { _k, f -> f != null }
}

// every programmes setting and the seed, as JSON, for the stage record (uns) and the workbook's info tab
def programmesSettings() {
    groovy.json.JsonOutput.toJson(params.findAll { k, _v -> k.startsWith('programmes_') || k == 'seed' }.sort())
}

// the obs columns the programmes settings name (checked at a start from programmes)
def programmesObs() {
    def cols = [:]
    if( params.programmes_order ) cols['order column'] = params.programmes_order
    if( params.programmes_group ) cols['group column'] = params.programmes_group
    return cols
}

// the outlier rule's settings (bin/outliers_flag.py)
def outlierArgs() {
    opts(clusters: qcClusters(), 'doublet-column': doubletColumn(), metrics: metricsJson(),
         nmads: params.outliers_nmads, transform: params.outliers_transform, 'reads-max': params.outliers_reads_max,
         'mito-max': params.outliers_mito_max, 'rrna-max': params.outliers_rrna_max,
         'ambient-column': params.outliers_ambient_column ?: '', 'ambient-max': params.outliers_ambient_max,
         'min-nuclei': params.outliers_min_nuclei)
}

// the QC report's names (bin/qc_report.py); a well column (report_well, else the doublet unit) other than the batch is
// drawn as a grid of doublet rates
def reportArgs() {
    def named = [metrics: metricsJson()]
    def well = params.report_well ?: params.doublets_unit
    if( well ) named['well'] = well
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

/*
* The scopes of the communication stage: those of the clusters stage that have labels, with communication record and
* folder names. The whole data takes `labels`; a subset its own labels, else `labels` (own: false: a CSV's clusters are
* then the whole data's, and an obs column <labels>_<subset> is used first when present). Extra members:
*   labels  the setting (column name or CSV path)    labels_csv  true for a CSV    own  the subset's own labels
*/
def communicationScopes() {
    def own = (params.subsets ?: []).findAll { s -> s instanceof Map }.collectEntries { s -> [s.name.toString(), s.labels] }
    clusterScopes().collect { s ->
        def given = s.scope ? own[s.scope] : null
        def labels = (given ?: params.labels)?.toString()
        labels ? s + [record: s.scope ? "communication_${s.scope}" : 'communication',
                      folder: s.scope ? "communication_${s.scope}" : 'communication',
                      labels: labels, labels_csv: isTable(labels), own: given as boolean] : null
    }.findAll { s -> s != null }
}

// the contract's labels check at a start from communication: {scope: [obs columns]} for the scopes labelled by a column
// (the subsets that take the whole data's labels: labelsInherited)
def labelColumns() {
    communicationScopes().findAll { s -> !s.labels_csv }.collectEntries { s ->
        def cols = s.scope && !s.own ? ["${s.labels}_${s.scope}".toString(), s.labels] : [s.labels]
        [(s.scope ?: 'whole data'): cols]
    }
}

// the subsets labelled by a column that take the whole data's labels: the contract only warns when they have none
// (the stage skips such a subset)
def labelsInherited() {
    communicationScopes().findAll { s -> s.scope && !s.own && !s.labels_csv }.collect { s -> s.scope }
}

// the ligand-receptor resource: communication_resource, else the species file's (resourcesDir()); stops without one
def communicationResource() {
    if( params.communication_resource ) {
        def given = file(params.communication_resource)
        if( !workflow.stubRun && !given.exists() ) error "communication_resource ${params.communication_resource} was not found"
        return given
    }
    def f = speciesResource('liana', 'the communication stage cannot run')
    if( f ) return f
    if( workflow.stubRun ) return speciesFile()      // stub runs stage a file but never read it
    def name = new org.yaml.snakeyaml.Yaml().load(speciesFile().text)?.resources?.get('liana')
    error "The communication stage needs a ligand-receptor resource. Build it once, with internet access: " +
          "${resourceCommand('liana', name)} (see https://lipovseklab.github.io/scstages/reference/resources/). Or set communication_resource to a CSV " +
          "with ligand and receptor columns"
}

// the obs column a scope's replicates are compared within: the subset's own compare_within when its entry has one
// (null: none), else communication_compare_within; '' = every replicate of the scope
def compareWithin(String scope) {
    def entry = scope ? (params.subsets ?: []).find { s -> s instanceof Map && s.name?.toString() == scope } : null
    def value = entry != null && entry.containsKey('compare_within') ? entry.compare_within
                                                                    : params.communication_compare_within
    return value ? value.toString() : ''
}

// the communication stage: one scope's labelled nuclei and replicates (bin/communication.py prepare)
def communicationPrepareArgs(Map meta) {
    def named = [scope: meta.scope, where: meta.scope ? groovy.json.JsonOutput.toJson(meta.where) : '',
                 replicate: meta.replicate ?: '', 'compare-within': compareWithin(meta.scope),
                 'min-nuclei': params.communication_min_nuclei]
    named[meta.labels_csv ? 'labels-csv' : 'labels-column'] = meta.labels_csv ? "labels/${file(meta.labels).name}" : meta.labels
    def args = opts(named)
    return meta.own ? "${args} --own-labels" : args
}

// the communication stage: LIANA+ on one replicate (bin/communication.py run)
def communicationRunArgs(Map meta) {
    opts('gene-symbols': meta.gene_symbols ?: '', 'expr-prop': plain(params.communication_expr_prop),
         'min-nuclei': params.communication_min_nuclei, 'n-perms': params.communication_n_perms, seed: params.seed)
}

// the communication stage: edges, labels, agreement and tables (bin/communication.py finish)
def communicationFinishArgs(Map meta) {
    opts(edges: params.communication_edges, 'top-n': params.communication_top_n,
         'compare-within': compareWithin(meta.scope), 'subset-name': meta.subset, record: meta.record,
         seed: params.seed)
}

// every communication setting, the labels and the seed, as JSON, for the stage record (uns) and the workbook's info tab
def communicationSettings() {
    groovy.json.JsonOutput.toJson(params.findAll { k, _v -> k.startsWith('communication_') || k in ['seed', 'labels'] }.sort())
}
