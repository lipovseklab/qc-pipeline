/*
* Provenance: refuse to run uncommitted code, and record exactly what ran.
*
*   checkCodeState()           call first in the entry workflow; stops on uncommitted changes unless --allow_dirty
*   warnIfNotRelease(code)     warns when the code is not a release tag (results meant to be kept should be)
*   writeProvenance(...)       writes <outdir>/pipeline_info/provenance.json (at the start, and again on completion),
*                              plus a copy for this run, provenance_<trace_report_suffix>_<first>-<last stage>.json,
*                              so that several runs into one outdir (e.g. up to programmes, then communication) each
*                              keep their own record; the suffix is the one on this run's execution trace and report
*
* With `nextflow run lipovseklab/scstages -r <tag>` the code is a clean checkout of that tag, so the check passes and
* provenance.json names the tag and commit. Running a local folder with edits needs --allow_dirty, and the edited
* files are listed in provenance.json.
*/

def git(List args) {
    try {
        def proc = (['git', '-C', projectDir.toString()] + args).execute()
        def out = new StringBuilder()
        def err = new StringBuilder()
        proc.waitForProcessOutput(out, err)
        return proc.exitValue() == 0 ? out.toString().trim() : null
    } catch( Exception _e ) {
        return null   // git not installed
    }
}

// commit, tag and uncommitted (tracked) files of the pipeline code.
// `unknown` is set when git can't tell whether the code is clean: then the results can't be tied to a commit either.
def codeState() {
    def commit = git(['rev-parse', 'HEAD'])
    def unknown = null
    // a copy of the pipeline unpacked inside some other repository would resolve to that repository's commit
    if( commit && git(['ls-files', '--error-unmatch', '--', workflow.scriptFile.name]) == null ) {
        unknown = "${workflow.scriptFile.name} is not tracked by the git repository that holds ${projectDir}"
        commit = null
    }
    def status = commit ? git(['status', '--porcelain', '--untracked-files=no']) : null
    if( commit && status == null )
        unknown = "`git status` failed in ${projectDir}"
    [
        commit   : commit ?: workflow.commitId,
        revision : workflow.revision ?: (commit ? git(['rev-parse', '--abbrev-ref', 'HEAD']) : null),
        describe : commit ? git(['describe', '--tags', '--always', '--dirty']) : null,
        remote   : workflow.repository ?: (commit ? git(['config', '--get', 'remote.origin.url']) : null),
        changed  : status ? status.readLines()*.trim().findAll() : [],
        unknown  : unknown,
    ]
}

def checkCodeState() {
    def code = codeState()
    // clean means: a commit that git itself confirmed (workflow.commitId alone is not checked against the files)
    def confirmed = code.commit && !code.unknown && code.describe != null
    if( workflow.stubRun || params.allow_dirty ) {
        if( params.allow_dirty && !workflow.stubRun && (code.changed || !confirmed) )
            log.warn "Running with --allow_dirty: these results can't be tied to a commit (${code.unknown ?: 'edited files are listed in provenance.json'})"
        return code
    }
    if( code.unknown )
        error "The state of the pipeline code can't be checked: ${code.unknown}.\n" +
              "Run from git (`nextflow run lipovseklab/scstages -r <tag>`), or add --allow_dirty true for a test run."
    if( !confirmed )
        error "The pipeline code in ${projectDir} is not a git checkout, so these results could not be tied to a commit.\n" +
              "Run from git (`nextflow run lipovseklab/scstages -r <tag>`), or add --allow_dirty true for a test run."
    if( code.changed )
        error "The pipeline code has uncommitted changes:\n  ${code.changed.join('\n  ')}\n" +
              "Commit them (and tag the commit if the results may be used), or add --allow_dirty true for a test run."
    return code
}

// sha256 of a container image; cached next to the image as <image>.sha256 (keyed on size and modification time)
def imageSha256(path) {
    def f = path.toFile()
    def cache = new File("${f}.sha256")
    def key = "${f.length()} ${f.lastModified()}"
    try {
        if( cache.exists() ) {
            def lines = cache.text.readLines()
            if( lines.size() == 2 && lines[0] == key ) return lines[1]
        }
    } catch( Exception e ) {
        log.debug "Can't read ${cache.name}, hashing the image instead: ${e.message}"
    }
    def proc = ['sha256sum', f.toString()].execute()
    def out = new StringBuilder()
    def err = new StringBuilder()
    proc.waitForProcessOutput(out, err)
    if( proc.exitValue() != 0 ) return null
    def sha = out.toString().tokenize(' ')[0]
    try { cache.text = "${key}\n${sha}\n" } catch( Exception e ) { log.debug "Can't cache ${f.name} hash: ${e.message}" }
    return sha
}

// the reference files of the run (utils_pipeline referenceFiles): role -> [path, sha256]. Skipped for stub runs. Never
// stops the final provenance.json: a file that can't be hashed gets sha256 null.
def referenceHashes(Map files) {
    if( workflow.stubRun ) return [:]
    return files.collectEntries { role, f -> [(role): [path: f.toString(), sha256: fileSha256(f)]] }
}

def fileSha256(path) {
    try {
        def proc = ['sha256sum', path.toString()].execute()
        def out = new StringBuilder()
        def err = new StringBuilder()
        proc.waitForProcessOutput(out, err)
        return proc.exitValue() == 0 ? out.toString().tokenize(' ')[0] : null
    } catch( Exception e ) {
        log.warn "Couldn't hash ${path}: ${e.message}"
        return null
    }
}

// make params JSON-friendly (paths, GStrings and other objects -> text)
def plain(v) {
    if( v instanceof Map )        return v.collectEntries { k, x -> [(k.toString()): plain(x)] }
    if( v instanceof Collection ) return v.collect { x -> plain(x) }
    if( v == null || v instanceof Number || v instanceof Boolean ) return v
    return v.toString()
}

// -resume reuses the cached tasks of earlier runs. If the pipeline code changed since then, a task whose script did
// not change keeps its result from the earlier code, so the results can mix code versions. provenance.json keeps the
// code of every launch into this outdir since the last fresh run (pipeline.code_history), so a second -resume on the
// new code still warns. Called before writeProvenance, which replaces the earlier provenance.json. Returns the history
// for this run's record.
def codeHistory(Map code) {
    def now = codeEntry(code)
    def earlier = file("${params.outdir}/pipeline_info/provenance.json")
    if( !workflow.resume || !earlier.exists() )
        return [now]
    def before = null
    try {
        before = new groovy.json.JsonSlurper().parseText(earlier.text)?.pipeline
    } catch( Exception e ) {
        log.debug "could not read ${earlier}: ${e.message}"
    }
    // an entry that is not a map (an older record) has no commit on record
    def history = (before?.code_history ?: [codeEntry(before)]).collect { h -> historyEntry(h) }
    // one entry per change of code: a run resumed many times on the same clean commit adds nothing
    if( !sameCode(history.last(), now) )
        history = history + [now]
    def text = resumeCodeWarning(history)
    if( text )
        log.warn text
    return history
}

// one entry of pipeline.code_history: the commit, whether files were edited, and a label for people (git describe).
// Launches are compared on commit and edits, not on the label: a tag moved to another commit keeps its label.
def codeEntry(Map c) {
    [commit: c?.commit ?: null, changed: c?.changed ? true : false, label: codeName(c)]
}

// an entry of an older record (a label only): no commit on record
def historyEntry(h) {
    if( h instanceof Map )
        return h
    return [commit: null, changed: false, label: h.toString()]
}

// the same clean commit. Edited files or an unknown commit never count as the same: two launches "with edited files"
// can hold different edits.
def sameCode(Map a, Map b) {
    a.commit && a.commit == b.commit && !a.changed && !b.changed
}

// the warning text for the code history of an outdir (oldest first, codeEntry maps), or null when every launch used
// the same clean commit
def resumeCodeWarning(List history) {
    if( history.size() < 2 || history.every { h -> sameCode(h, history[0]) } )
        return null
    def names = history.collect { h -> h.commit && !h.label.contains(h.commit.take(12)) ? "${h.label} @ ${h.commit.take(12)}" : h.label }
    "-resume with different pipeline code: this outdir holds results from ${names.unique(false).join(', ')}. " +
        "Cached tasks whose scripts did not change keep the earlier code's results, so the results can mix code " +
        "versions. For results you may use, start a new run in a new outdir."
}

def codeName(Map c) {
    if( !c?.commit )
        return 'an unknown commit'
    return "${c.describe ?: c.commit.take(12)}${c.changed ? ' with edited files' : ''}"
}

def writeProvenance(Map code, Map dataset, String range, Map extra = [:]) {
    def info = [
        pipeline   : [name: workflow.manifest.name, version: workflow.manifest.version] + code,
        run        : [
            name        : workflow.runName,
            record      : runProvenanceFile(range).name,
            session_id  : workflow.sessionId?.toString(),
            started     : workflow.start?.toString(),
            command_line: workflow.commandLine,
            profile     : workflow.profile,
            launch_dir  : workflow.launchDir?.toString(),
            work_dir    : workflow.workDir?.toString(),
            user        : workflow.userName,
            stub_run    : workflow.stubRun,
            resumed     : workflow.resume,
            allow_dirty : params.allow_dirty,
        ],
        nextflow   : [version: nextflow.version.toString(), build: nextflow.build],
        dataset    : plain(dataset),
        params     : plain(params),
    ] + plain(extra)
    def text = groovy.json.JsonOutput.prettyPrint(groovy.json.JsonOutput.toJson(info)) + '\n'
    def out = file("${params.outdir}/pipeline_info/provenance.json")              // the latest run
    out.parent.mkdirs()
    replaceText(out, text)
    replaceText(runProvenanceFile(range), text)                                        // this run (a copy, not a link)
    return out
}

// write to a temporary file beside the target, then move it over the target, so a reader never sees half a record
def replaceText(target, String text) {
    def tmp = target.resolveSibling(".${target.name}.${workflow.sessionId}.tmp")       // one per launch
    tmp.text = text
    java.nio.file.Files.move(tmp, target, java.nio.file.StandardCopyOption.REPLACE_EXISTING,
                             java.nio.file.StandardCopyOption.ATOMIC_MOVE)
}

// this run's own provenance file: same suffix as its execution trace/report/timeline, then the stages it ran
def runProvenanceFile(String range) {
    return file("${params.outdir}/pipeline_info/provenance_${params.trace_report_suffix}_${range}.json")
}

// Results meant to be kept should come from a release tag (vX.Y.Z), so they can be tied to a version
def warnIfNotRelease(Map code) {
    if( workflow.stubRun || params.allow_dirty ) return
    // a clean checkout of a commit that carries a release tag (it can carry other tags as well), or -r with a release
    // tag that points at this commit. A name alone is not enough: a branch can be named like a release
    def release = ~/v\d+\.\d+\.\d+/
    def clean = code.commit && !code.changed
    def tags = clean ? (git(['tag', '--points-at', 'HEAD']) ?: '').readLines()*.trim() : []
    def revisionIsTag = clean && workflow.revision ==~ release &&
                        git(['rev-parse', '-q', '--verify', "refs/tags/${workflow.revision}^{commit}"]) == code.commit
    if( !revisionIsTag && !tags.any { t -> t ==~ release } )
        log.warn "This run is not from a release tag (code: ${code.describe ?: code.commit}). For results you will keep, " +
                 "run a release: nextflow run lipovseklab/scstages -r <version, e.g. v2.0.0>"
}

// container images in params.container_dir with their sha256 (skipped for stub runs)
def containerHashes() {
    if( workflow.stubRun ) return [:]
    // the hashes are extra information: never let them stop the final provenance.json being written
    def dir = null
    try {
        dir = file(params.container_dir)
        if( !dir.exists() ) return [:]
        return dir.listFiles().findAll { f -> f.name.endsWith('.sif') }.sort { f -> f.name }.collectEntries { f -> [(f.name): imageSha256(f)] }
    } catch( Exception e ) {
        log.warn "Couldn't hash the container images in ${dir ?: params.container_dir}: ${e.message}"
        return [error: e.message]
    }
}
