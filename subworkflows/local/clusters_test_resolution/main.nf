/*
* Clusters stage, one start resolution: the edgeR merge tests of every split of the scopes still without a start
* resolution, then the gate (is this the start resolution?). stage_clusters includes it once per resolution, under
* an alias for each (a resolution waits for the gate of the one before; Nextflow has no loop back into a process).
*/

include { clusters_test } from '../../../modules/local/clusters_test/main.nf'
include { clusters_gate } from '../../../modules/local/clusters_gate/main.nf'

workflow CLUSTERS_TEST_RESOLUTION {

    take:
    splits      // channel: [meta, seed, split folder], every split of every scope
    todo        // channel: [subset], the scopes to test at this resolution
    resolution  // the resolution (a number)
    res         // its name in file names (resKey)
    n           // splits per scope

    main:
    def input = splits.map { m, seed, dir -> [m.subset, m, seed, dir] }
        .combine(todo, by: 0)
        .map { _subset, m, seed, dir -> [m, seed, dir, res] }
    clusters_test(input)
    // [subset, [folders]] once all n splits of a scope are in
    def tests = clusters_test.out.tests.map { m, _seed, dir -> [m.subset, dir] }.groupTuple(size: n)
    clusters_gate(tests.map { subset, dirs -> [subset, res, resolution, dirs] })

    emit:
    // [subset, [folders], found]: found = this is the scope's start resolution
    result = tests.join(clusters_gate.out.found).map { subset, dirs, found -> [subset, dirs, found == 'true'] }
}
