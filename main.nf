#!/usr/bin/env nextflow
/*
* lipovseklab/scstages: single-nucleus RNA-seq in stages.
*
*   cellbender (optional) → qc → doublets → outliers → clusters → programmes ──(cell-type labels)──→ communication
*
* Each stage reads one AnnData and writes one, so a run can start at any stage from an AnnData written by an earlier
* run or elsewhere: the first stage's input is checked against its contract (bin/core/contracts.py) before anything
* runs. Without labels a run stops after programmes; add labels and run again from communication.
*
*   nextflow run lipovseklab/scstages -r <version> -profile <local|slurm|ucl_myriad> -params-file params.yaml
*
* Every setting, with its default and meaning: docs/reference/settings.md (built from assets/settings.yaml).
*/

include { validateParameters } from 'plugin/nf-schema'
include { stagesToRun; checkRenamedSettings; checkOutdir; readSamplesheet; contractArgs; speciesFile; referenceFiles; checkImages; checkTextSettings; checkSubsets; checkProgrammesSelectedK; reportArgs } from './subworkflows/local/utils_pipeline/main.nf'
include { checkCodeState; warnIfNotRelease; warnIfResumeChangedCode; writeProvenance; containerHashes; referenceHashes } from './subworkflows/local/provenance/main.nf'
include { check_contract } from './modules/local/check_contract/main.nf'
include { STAGE_CELLBENDER } from './subworkflows/local/stage_cellbender/main.nf'
include { STAGE_QC }       from './subworkflows/local/stage_qc/main.nf'
include { STAGE_DOUBLETS } from './subworkflows/local/stage_doublets/main.nf'
include { STAGE_OUTLIERS } from './subworkflows/local/stage_outliers/main.nf'
include { STAGE_CLUSTERS } from './subworkflows/local/stage_clusters/main.nf'
include { STAGE_PROGRAMMES } from './subworkflows/local/stage_programmes/main.nf'
include { qc_report }      from './modules/local/qc_report/main.nf'
include { STAGE_COMMUNICATION } from './subworkflows/local/stage_communication/main.nf'

workflow {

    main:
    // Nextflow ignores a stray word without complaint, so a typo such as `seed 1` (no --) would run with the default.
    // (Not checked in stub runs: Nextflow 25.10 passes `-stub-run` on as a stray `true`.)
    if( args && !workflow.stubRun )
        error "Unexpected argument(s): ${args.join(' ')}\n" +
              "Pipeline options need two dashes (--outdir x). Nextflow options take one, and -resume only accepts a full session id (-resume 1f50da21-...), not a run name."

    // ---- before anything runs: settings, code state, stages, input and images ----
    checkRenamedSettings()                  // old setting names (v1) get the new name, not "unknown setting"
    validateParameters()                    // every setting against nextflow_schema.json
    checkOutdir()                           // no new run over an earlier run's results unless -resume or overwrite
    checkTextSettings()                     // no spaces or shell characters in text that goes into task scripts
    checkSubsets()                          // the subsets' rules (nf-schema skips this setting)
    checkProgrammesSelectedK()              // its keys must be scopes
    def code   = checkCodeState()           // stops on uncommitted pipeline code unless allow_dirty
    def stages = stagesToRun()              // start .. stop, with the labels check
    def (meta, adata_file) = readSamplesheet(stages)
    checkImages(stages)                     // every container image the stages need
    warnIfNotRelease(code)
    warnIfResumeChangedCode(code)           // -resume with other code: results can mix two versions

    // ---- provenance: written now (status running) and again when the run ends ----
    def range = "${stages.first()}-${stages.last()}"
    def record = [name: meta.id, adata: adata_file.toString(), stages: stages] + meta
    writeProvenance(code, record, range, [status: 'running'])
    def wf = workflow                       // `workflow` and `params` are not visible inside the handler closure
    def container_dir = params.container_dir
    def references = referenceFiles()      // hashed when the run ends (cheap: no AnnData)
    wf.onComplete {
        writeProvenance(code, record, range, [
            status    : wf.success ? 'completed' : 'failed',
            completed : wf.complete?.toString(),
            duration  : wf.duration?.toString(),
            error     : wf.errorMessage,
            containers: [dir: container_dir, sha256: containerHashes()],
            references: referenceHashes(references),
        ])
    }

    // ---- the contract check of the first stage: the stages wait for it ----
    def first = stages.first()
    def gtf = params.genes_gtf ? file(params.genes_gtf) : []
    check_contract(channel.of([meta, adata_file]), first, contractArgs(first, meta, stages), speciesFile(), gtf)
    def adata = check_contract.out.adata

    // ---- the stages, in order; each takes the AnnData of the one before ----
    def published = channel.empty()

    if( 'cellbender' in stages ) {
        STAGE_CELLBENDER(adata)
        adata = STAGE_CELLBENDER.out.adata
        published = published.mix(STAGE_CELLBENDER.out.published)
    }
    if( 'qc' in stages ) {
        STAGE_QC(adata, meta)
        adata = STAGE_QC.out.adata
        published = published.mix(STAGE_QC.out.published)
    }
    if( 'doublets' in stages ) {
        STAGE_DOUBLETS(adata, meta)
        adata = STAGE_DOUBLETS.out.adata
        published = published.mix(STAGE_DOUBLETS.out.published)
    }
    if( 'outliers' in stages ) {
        STAGE_OUTLIERS(adata)
        adata = STAGE_OUTLIERS.out.adata
        published = published.mix(STAGE_OUTLIERS.out.published)
    }
    // the QC report, from the outliers stage's AnnData (every QC step's records are in it)
    if( 'outliers' in stages ) {
        qc_report(adata, reportArgs())
        published = published.mix(qc_report.out.html.map { f -> ['qc/reports', f] })
    }
    // one AnnData per scope from here on: the whole data, and each subset
    if( 'clusters' in stages ) {
        STAGE_CLUSTERS(adata, meta)
        adata = STAGE_CLUSTERS.out.adata
        published = published.mix(STAGE_CLUSTERS.out.published)
    }
    if( 'programmes' in stages ) {
        STAGE_PROGRAMMES(adata)
        adata = STAGE_PROGRAMMES.out.adata
        published = published.mix(STAGE_PROGRAMMES.out.published)
    }
    if( 'communication' in stages ) {
        STAGE_COMMUNICATION(adata)
        published = published.mix(STAGE_COMMUNICATION.out.published)
    }

    publish:
    results = published
}

output {
    // every stage's files, each as [folder under outdir, files] (see the stage subworkflows)
    results {
        path { folder, _files -> folder }
    }
}
