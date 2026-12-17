"""Tests of bin/clusters.py (the clusters stage: the split, the rules, the test samples and the AnnData it writes):
`pytest tests/python`. Data are made up here."""
import gzip
import os
import shlex
import subprocess
from pathlib import Path

import numpy as np
import pandas as pd
import pytest
import scipy.sparse as sp


import anndata as ad

import clusters as cs


def test_res_key_names_a_start_resolution():
    assert cs.res_key(0.6) == 'res0.6'
    assert cs.res_key(1.0) == cs.res_key(1) == 'res1'


@pytest.mark.parametrize('a, b, same', [(0.100001, 0.1000015, False), (0.1000014, 0.100001, True),
                                        (0.6, 0.6000001, True), (2.5, 2.4999949, False)])
def test_res_key_rounds_half_up_to_6_digits_as_the_launch_check(a, b, same):
    """clustersCombineArgs (utils_pipeline) refuses two resolutions with one name; it rounds the same way."""
    assert (cs.res_key(a) == cs.res_key(b)) == same


@pytest.mark.parametrize('theta', [0.5, 5.0, np.inf])
def test_nb_split_keeps_every_count_and_has_the_beta_binomial_variance(theta):
    rng = np.random.default_rng(0)
    x, n = 20, 40_000
    X = sp.csr_matrix(np.full((n, 1), x))
    A, B = cs.nb_split(X, np.array([theta]), rng)
    a = A.toarray().ravel()
    assert np.array_equal(a + B.toarray().ravel(), np.full(n, x))
    expected_var = x / 4 * (1 + (x - 1) / (theta + 1)) if np.isfinite(theta) else x / 4
    assert abs(a.mean() - x / 2) < 0.05 * x / 2
    assert abs(a.var() / expected_var - 1) < 0.05


def test_theta_within_is_inf_for_poisson_and_finite_for_overdispersed_genes():
    rng = np.random.default_rng(1)
    n = 4000
    codes = np.repeat([0, 1], n // 2)
    size = np.ones(n)
    poisson = rng.poisson(np.where(codes == 0, 2.0, 6.0))
    nb = rng.negative_binomial(2, 2 / (2 + np.where(codes == 0, 2.0, 6.0)))     # theta = 2
    theta = cs.theta_within(sp.csr_matrix(np.c_[poisson, nb]), codes, size)
    assert theta[0] > 20                       # no excess variance: Poisson-like (inf or very large)
    assert 1.5 < theta[1] < 2.7


def _two_types(n=1500, genes=300, fold=8, theta=5, seed=0):
    """Counts of two cell types (n nuclei each): the first 60 genes are `fold` times higher in type 1."""
    rng = np.random.default_rng(seed)
    base = rng.gamma(2, 1, genes) * 0.5
    other = base.copy()
    other[:60] *= fold
    typ = np.repeat([0, 1], n)
    mu = np.where(typ[:, None] == 0, base, other) * rng.lognormal(0, 0.3, 2 * n)[:, None]
    return sp.csr_matrix(rng.negative_binomial(theta, theta / (theta + mu))), typ.astype(str)


def test_split_check_flags_a_dispersion_group_that_holds_two_cell_types():
    """One dispersion group for two cell types: theta is too low for the genes that differ, and their halves are
    negatively correlated within the cell types, so the group is flagged. One group per type: nothing is flagged.
    (The reference groups are the true types here; the pipeline uses half-A clusters.)"""
    X, typ = _two_types()
    one = np.zeros(len(typ), dtype=int)
    A, B, theta = cs.split_counts(X, one, 1, with_theta=True)
    check = cs.split_check(A, B, np.full(len(typ), 'g0'), typ, 1)
    assert check['g0']['coarse']                                     # 60 of 300 genes differ
    assert set(cs.theta_summary(theta)) == {'poisson-like genes', 'median theta'}
    A, B = cs.split_counts(X, typ.astype(int), 1)
    check = cs.split_check(A, B, typ, typ, 1)
    assert not any(v['coarse'] for v in check.values())
    assert all(v['negative share'] < 0.01 for v in check.values())
    # a gene with many counts in under 10% of the nuclei is not checked (detection, not mean count)
    X = X.tolil()
    X[:5, 0] = 1000
    X[5:, 0] = 0
    A, B = cs.split_counts(X.tocsr(), typ.astype(int), 1)
    genes = {g: v['genes'] for g, v in cs.split_check(A, B, typ, typ, 1).items()}
    A[:, 0] = 0
    B[:, 0] = 0
    assert genes == {g: v['genes'] for g, v in cs.split_check(A, B, typ, typ, 1).items()}


def test_split_check_summary_keeps_groups_flagged_in_half_the_splits(tmp_path):
    """A group counts as too coarse when at least half of the splits flag it. The record is flat (uns holds it)."""
    import json
    folders = {}
    for seed, coarse in ((1, True), (2, True), (3, False), (4, False)):
        f = tmp_path / f'split_{seed}'
        f.mkdir()
        groups = {'0': {'nuclei': 100, 'genes': 50, 'negative share': 0.2 if coarse else 0.01, 'coarse': coarse},
                  '1': {'nuclei': 100, 'genes': 50, 'negative share': 0.0, 'coarse': seed == 1}}
        (f / 'split_check.json').write_text(json.dumps({'seed': seed, 'poisson-like genes': 0.1,
                                                        'half A min nuclei per gene': 3,
                                                        'median theta': 2.5, 'groups': groups}))
        folders[seed] = f
    out = cs.split_check_summary(folders)
    assert out['coarse groups'] == ['0'] and out['coarse splits'] == [2] and out['coarse negative share'] == [0.105]
    assert out['groups checked'] == 2 and out['splits checked'] == 4 and out['median theta'] == 2.5
    assert out['half A min nuclei per gene'] == 3                      # the half-A gene filter, for the Methods
    assert cs.split_check_summary({1: tmp_path}) == {}                  # splits from before the check: nothing
    # every gene Poisson-like: no median theta, so the key is left out (uns holds no None, the report's JSON no NaN)
    for f in folders.values():
        d = json.loads((f / 'split_check.json').read_text())
        (f / 'split_check.json').write_text(json.dumps({**d, 'median theta': None}))
    assert 'median theta' not in cs.split_check_summary(folders)


def test_union_find_keeps_the_lowest_number_and_chains():
    m = cs.union_find(['0', '1', '2', '3', '10'], [('3', '10'), ('1', '3'), ('2', '2')])
    assert m == {'0': '0', '1': '1', '2': '2', '3': '1', '10': '1'}


def test_merge_split_merges_only_tested_pairs_with_no_genes():
    labels = pd.Series(['0', '1', '2', '3'] * 3)
    tested = pd.DataFrame({'a': ['0', '1', '2'], 'b': ['1', '2', '3'], 'de_treat': [0, 5, np.nan]})
    merged, weak = cs.merge_split(labels, tested)
    assert set(merged.unique()) == {'0', '2', '3'}        # 0-1 merged; 1-2 differ; 2-3 untested, never merged
    assert len(weak) == 1


def test_choose_start_moves_up_only_while_nothing_merges():
    assert cs.choose_start({0.6: [3, 0, 2], 0.8: [5, 5, 5]}) == (0.6, True)
    assert cs.choose_start({0.6: [0, 0, 1], 0.8: [0, 2, 3], 1: [4, 4, 4]}) == (0.8, True)
    assert cs.choose_start({0.6: [0, 0], 0.8: [0, 0]}) == (0.8, False)


def _edger(folder, rk, de_treat):
    folder.mkdir(parents=True, exist_ok=True)
    pd.DataFrame({'a': ['0'] * len(de_treat), 'b': ['1'] * len(de_treat), 'de_treat': de_treat}).to_csv(
        folder / f'{rk}_edger.csv', index=False)
    return folder


def test_test_folders_by_seed_read_one_resolution_per_folder_or_all_in_one(tmp_path):
    """Lazy tests write tests_<seed>_<res>; an older run wrote tests_<seed> with every resolution."""
    lazy = [_edger(tmp_path / 'tests_444_res0.6', 'res0.6', [0, 3]),
            _edger(tmp_path / 'tests_444_res0.8', 'res0.8', [1])]
    old = _edger(tmp_path / 'tests_445', 'res0.6', [2])
    _edger(old, 'res0.8', [0])
    by_seed = cs.test_folders_by_seed(lazy + [old])
    assert sorted(by_seed) == [444, 445] and len(by_seed[444]) == 2
    assert cs.merged_count(cs.read_tests(by_seed[444], 'res0.6')) == 1
    assert cs.read_tests(by_seed[444], 'res1') is None                     # not tested
    assert cs.merged_count(cs.read_tests(by_seed[445], 'res0.8')) == 1


@pytest.mark.parametrize('merged, found', [([[0, 1], [2], [0]], 'true'), ([[1], [3], [0, 0]], 'false')])
def test_gate_says_whether_half_the_splits_merge_a_pair(tmp_path, capsys, merged, found):
    """The gate's rule is choose_start's: the median merged pairs across the splits is above 0."""
    dirs = [_edger(tmp_path / f'tests_{444 + i}_res0.6', 'res0.6', d) for i, d in enumerate(merged)]
    cs.main(['gate', '--resolution', '0.6', '--tests', *map(str, dirs)])
    assert capsys.readouterr().out.strip() == found


def test_gate_refuses_a_split_without_tests(tmp_path):
    dirs = [_edger(tmp_path / 'tests_444_res0.6', 'res0.6', [0]), tmp_path / 'tests_445_res0.6']
    dirs[1].mkdir()
    with pytest.raises(SystemExit, match='a split has no tests'):
        cs.main(['gate', '--resolution', '0.6', '--tests', *map(str, dirs)])


def test_reproducible_keeps_found_clusters_and_merges_the_rest_by_votes():
    # medoid: 0 (10 cells), 1 (10 cells), 2 (a 3-cell fragment of 1); the other splits don't separate 2 from 1
    idx = [f'n{i}' for i in range(23)]
    med = pd.Series(['0'] * 10 + ['1'] * 10 + ['2'] * 3, index=idx)
    other = pd.Series(['0'] * 10 + ['1'] * 13, index=idx)
    lab = {0: med, 1: other, 2: other.copy()}
    js, found, target = cs.reproducible(lab, 0, min_jaccard=0.6, min_found=2)
    assert found.to_dict() == {'0': 3, '1': 3, '2': 1}       # 1: Jaccard 10/13; 2: 3/13
    assert target == {'0': '0', '1': '1', '2': '1'}


def test_reproducible_stops_when_no_cluster_is_found_enough():
    idx = [f'n{i}' for i in range(20)]
    lab = {0: pd.Series(['0'] * 10 + ['1'] * 10, index=idx), 1: pd.Series(['0'] * 20, index=idx)}
    with pytest.raises(SystemExit):
        cs.reproducible(lab, 0, min_jaccard=0.9, min_found=2)


def test_neighbour_pairs_by_graph_share():
    labels = np.array(['0'] * 3 + ['1'] * 3 + ['2'] * 3)
    G = sp.lil_matrix((9, 9))
    for i in range(9):                         # strong within-cluster edges
        for j in range(9):
            if labels[i] == labels[j] and i != j:
                G[i, j] = 1
    G[0, 3] = G[3, 0] = 1                      # one edge between 0 and 1, none to 2
    pairs = cs.neighbour_pairs(labels, sp.csr_matrix(G), min_share=0.02)
    assert list(map(tuple, pairs[['a', 'b']].to_numpy())) == [('0', '1')]


def test_test_samples_pseudobulk_sums_cluster_by_replicate():
    B = sp.csr_matrix(np.array([[1, 0], [2, 1], [0, 3], [4, 4]]))
    counts, table = cs.test_samples(B, ['0', '0', '1', '1'], np.array(['r1', 'r2', 'r1', 'r1']), 1000, 0)
    assert list(table['sample']) == ['0|r1', '0|r2', '1|r1']
    assert list(table['nuclei']) == [1, 1, 2]
    assert counts.shape == (2, 3)                                   # genes x samples
    assert counts.toarray()[:, 2].tolist() == [4, 7]


def test_test_samples_per_nucleus_caps_each_cluster_and_repeats():
    B = sp.csr_matrix(np.ones((30, 2)))
    labels = ['0'] * 25 + ['1'] * 5
    c1, t1 = cs.test_samples(B, labels, None, 10, seed=7)
    c2, t2 = cs.test_samples(B, labels, None, 10, seed=7)
    assert t1['cluster'].value_counts().to_dict() == {'0': 10, '1': 5}   # capped at 10; a small cluster keeps all
    assert t1['sample'].tolist() == t2['sample'].tolist()               # the same nuclei with the same seed
    assert (t1['replicate'] == '').all() and c1.shape == (2, 15)


def test_dispersion_codes_are_group_by_replicate_or_the_group_alone():
    obs = pd.DataFrame({'dispersion_group_young': ['a', 'a', 'b'], 'r': ['x', 'y', 'x']})
    assert len(set(cs.dispersion_codes(obs, 'young', 'r'))) == 3
    assert len(set(cs.dispersion_codes(obs, 'young', ''))) == 2
    with pytest.raises(KeyError):
        cs.dispersion_codes(obs, '', 'r')                 # the whole data's column is dispersion_group


def _two_blocks(tmp_path, n=40):
    """A scope AnnData as topometry.py leaves it: two cliques with no edge between them, and a replicate."""
    block = np.ones((n // 2, n // 2)) - np.eye(n // 2)
    graph = sp.csr_matrix(sp.block_diag([block, block]))
    obs = pd.DataFrame({'pool': ['p1', 'p2'] * (n // 2), 'label': ['x'] * (n // 2) + ['y'] * (n // 2)},
                       index=[f'n{i}' for i in range(n)])
    a = ad.AnnData(X=sp.csr_matrix(np.ones((n, 3), dtype=np.float32)), obs=obs, var=pd.DataFrame(index=list('abc')))
    a.obsp['connectivities_young'] = graph
    a.uns['clusters_young'] = {'scope': 'young'}
    a.write_h5ad(tmp_path / 'in.h5ad')
    return tmp_path / 'in.h5ad'


def test_groups_leiden_on_the_scope_graph_with_sizes_in_the_record(tmp_path):
    path = _two_blocks(tmp_path)
    cs.main(['groups', '--adata', str(path), '--scope', 'young', '--replicate', 'pool', '--resolution', '0.4',
             '--out', str(tmp_path / 'out.h5ad')])
    out = ad.read_h5ad(tmp_path / 'out.h5ad')
    groups = out.obs['dispersion_group_young']
    assert groups.nunique() == 2 and (groups.iloc[:20] == groups.iloc[0]).all()    # one group per clique
    rec = out.uns['clusters_young']
    assert rec['scope'] == 'young'                         # the record prepare started is kept
    d = rec['dispersion']
    assert d['source'] == 'Leiden' and d['groups'] == 2 and float(d['resolution']) == 0.4
    assert list(d['group names']) == ['0', '1'] and [int(v) for v in d['nuclei per group']] == [20, 20]
    assert d['group x replicate (with nuclei)'] == 4 and d['smallest group x replicate'] == 10


def test_groups_from_a_column_and_refuse_missing_values(tmp_path):
    path = _two_blocks(tmp_path)
    cs.main(['groups', '--adata', str(path), '--scope', 'young', '--column', 'label',
             '--out', str(tmp_path / 'out.h5ad')])
    out = ad.read_h5ad(tmp_path / 'out.h5ad')
    assert out.obs['dispersion_group_young'].astype(str).tolist() == out.obs['label'].tolist()
    d = out.uns['clusters_young']['dispersion']
    assert d['source'] == 'obs column' and d['column'] == 'label' and 'smallest group x replicate' not in d
    a = ad.read_h5ad(path)
    a.obs.loc['n0', 'label'] = None
    a.write_h5ad(path)
    with pytest.raises(SystemExit, match='missing values'):
        cs.main(['groups', '--adata', str(path), '--scope', 'young', '--column', 'label',
                 '--out', str(tmp_path / 'out.h5ad')])


def test_groups_keep_any_group_name_and_name_a_missing_replicate(tmp_path):
    """Names and sizes are two lists in the record: a name with '/' cannot be an h5ad key. An empty name is a
    missing value (core.contracts.BLANK, as the stage contract has it): refused."""
    path = _two_blocks(tmp_path)
    a = ad.read_h5ad(path)
    a.obs['label'] = ['HC/SC'] * 20 + ['SC 2'] * 20
    a.write_h5ad(path)
    cs.main(['groups', '--adata', str(path), '--scope', 'young', '--column', 'label', '--replicate', 'pool',
             '--out', str(tmp_path / 'out.h5ad')])
    d = ad.read_h5ad(tmp_path / 'out.h5ad').uns['clusters_young']['dispersion']
    assert sorted(d['group names']) == ['HC/SC', 'SC 2'] and [int(v) for v in d['nuclei per group']] == [20, 20]
    a.obs['label'] = ['HC/SC'] * 20 + [''] * 20
    a.write_h5ad(path)
    with pytest.raises(SystemExit, match='has 20 missing values in scope young'):
        cs.main(['groups', '--adata', str(path), '--scope', 'young', '--column', 'label', '--replicate', 'pool',
                 '--out', str(tmp_path / 'out.h5ad')])
    a.obs['dispersion_group_young'] = a.obs['pool']
    a.write_h5ad(path)
    with pytest.raises(SystemExit, match='rename the replicate column'):
        cs.main(['groups', '--adata', str(path), '--scope', 'young', '--replicate', 'dispersion_group_young',
                 '--out', str(tmp_path / 'out.h5ad')])
    with pytest.raises(SystemExit, match="'animal'"):
        cs.main(['groups', '--adata', str(path), '--scope', 'young', '--replicate', 'animal',
                 '--out', str(tmp_path / 'out.h5ad')])


def test_renumber_by_size():
    final = pd.Series(['7', '7', '7', '2', '9', '9'])
    assert cs.renumber(final) == {'7': '0', '9': '1', '2': '2'}


def test_stable_signs_keep_distances_and_fix_signs():
    M = np.array([[1.0, -3.0], [-2.0, 1.0]])
    S = cs.stable_signs(M)
    assert np.allclose(np.abs(S), np.abs(M))
    assert np.allclose(cs.stable_signs(-M), S)                     # a flipped basis gives the same result


def test_log_normalise_is_natural_log_of_equal_totals():
    X = cs.log_normalise(sp.csr_matrix(np.array([[1, 3], [10, 0]])))
    assert np.allclose(np.expm1(X.toarray()).sum(1), 1e4)


def test_markers_with_detection_shares():
    detected = pd.DataFrame({'0': [5, 0], '1': [1, 4]}, index=['g1', 'g2'])
    sizes = pd.Series({'0': 10.0, '1': 5.0})
    markers = pd.DataFrame({'cluster': ['0', '1'], 'gene': ['g1', 'g2']})
    out = cs.markers_with_detection(markers, detected, sizes)
    assert out['pct_in'].tolist() == [0.5, 0.8]
    assert out['pct_out'].tolist() == [0.2, 0.0]


def test_prepare_keeps_qc_pass_and_the_subset_and_refilters_genes(tmp_path):
    X = sp.csr_matrix(np.array([[1, 0, 2], [3, 0, 0], [0, 0, 5], [2, 1, 1]], dtype=np.float32))
    a = ad.AnnData(X=X, obs=pd.DataFrame({'qc_pass': [True, True, True, False], 'age': ['a', 'a', 'b', 'a']},
                                         index=[f'n{i}' for i in range(4)]),
                   var=pd.DataFrame(index=['g0', 'g1', 'g2']))
    a.write_h5ad(tmp_path / 'in.h5ad')
    cs.main(['prepare', '--adata', str(tmp_path / 'in.h5ad'), '--scope', 'young', '--where', '{"age": ["a"]}',
             '--min-cells', '1', '--out', str(tmp_path / 'out.h5ad')])
    out = ad.read_h5ad(tmp_path / 'out.h5ad')
    assert list(out.obs_names) == ['n0', 'n1']             # n2 outside the subset, n3 not qc_pass
    assert list(out.var_names) == ['g0', 'g2']             # g1 is seen only in n3
    assert out.uns['clusters_young']['nuclei'] == {'input': 4, 'qc_pass': 3, 'scope': 2}


@pytest.mark.parametrize('qc_pass', [[1.0, np.nan, 0.0, 1.0], pd.array([True, None, False, True], dtype='boolean')])
def test_prepare_counts_a_missing_qc_pass_as_failed(tmp_path, qc_pass):
    """One rule with programmes and communication (core.subsets.qc_pass): a missing qc_pass (NaN, or pandas NA)
    is a nucleus that failed QC, not one that passed (NaN) or a crash (NA)."""
    X = sp.csr_matrix(np.ones((4, 2), dtype=np.float32))
    a = ad.AnnData(X=X, obs=pd.DataFrame({'qc_pass': qc_pass}, index=[f'n{i}' for i in range(4)]),
                   var=pd.DataFrame(index=['g0', 'g1']))
    a.write_h5ad(tmp_path / 'in.h5ad')
    cs.main(['prepare', '--adata', str(tmp_path / 'in.h5ad'), '--min-cells', '1', '--out', str(tmp_path / 'out.h5ad')])
    assert list(ad.read_h5ad(tmp_path / 'out.h5ad').obs_names) == ['n0', 'n3']


def test_prepare_checks_the_dispersion_column_in_the_scope_before_topometry(tmp_path):
    X = sp.csr_matrix(np.ones((3, 2), dtype=np.float32))
    a = ad.AnnData(X=X, obs=pd.DataFrame({'age': ['a', 'a', 'b'], 'label': ['x', 'y', None]},
                                         index=['n0', 'n1', 'n2']), var=pd.DataFrame(index=['g0', 'g1']))
    a.write_h5ad(tmp_path / 'in.h5ad')
    run = ['prepare', '--adata', str(tmp_path / 'in.h5ad'), '--min-cells', '1', '--out', str(tmp_path / 'out.h5ad')]
    cs.main(run + ['--where', '{"age": "a"}', '--dispersion-groups', 'label'])     # the missing value is outside
    with pytest.raises(SystemExit, match='missing values'):
        cs.main(run + ['--dispersion-groups', 'label'])
    with pytest.raises(SystemExit, match='no obs column'):
        cs.main(run + ['--dispersion-groups', 'cell_type'])


def test_prepare_refuses_missing_replicate_values_in_the_scope(tmp_path):
    """A missing replicate stops prepare with the column, the scope and the count: pandas 2 would make it a replicate
    named 'nan', pandas 3 would drop it from the tests. Outside the scope it does not matter."""
    X = sp.csr_matrix(np.ones((4, 2), dtype=np.float32))
    a = ad.AnnData(X=X, obs=pd.DataFrame({'age': ['a', 'a', 'b', 'b'], 'pool': ['p1', 'p2', None, np.nan]},
                                         index=['n0', 'n1', 'n2', 'n3']), var=pd.DataFrame(index=['g0', 'g1']))
    a.write_h5ad(tmp_path / 'in.h5ad')
    run = ['prepare', '--adata', str(tmp_path / 'in.h5ad'), '--min-cells', '1', '--out', str(tmp_path / 'out.h5ad')]
    cs.main(run + ['--scope', 'young', '--where', '{"age": "a"}', '--replicate', 'pool'])   # missing ones are outside
    with pytest.raises(SystemExit, match=r"'pool' \(the replicate\) has 2 missing values in scope old"):
        cs.main(run + ['--scope', 'old', '--where', '{"age": "b"}', '--replicate', 'pool'])
    with pytest.raises(SystemExit, match='missing values in scope whole data'):
        cs.main(run + ['--replicate', 'pool'])
    with pytest.raises(SystemExit, match=r"no obs column 'donor' \(the replicate\)"):
        cs.main(run + ['--replicate', 'donor'])
    cs.main(run)                                                 # no replicate column: nothing to check


def test_test_labels_match_the_r_script():
    """The report reads the test labels from reports.clusters_tables.TESTS; clusters_edger.R writes them: the same
    strings."""
    from reports.clusters_tables import REST, TESTS
    r = (Path(__file__).resolve().parents[2] / 'bin' / 'clusters_edger.R').read_text()
    for name, label in zip(('PAIRED', 'ACROSS', 'NUCLEUS', 'NO_SHARED'),
                           (TESTS['paired'], TESTS['across'], TESTS['nucleus'], TESTS['none']), strict=True):
        assert f'{name} <- "{label}"' in r
    assert f'"{REST}"' in r and cs.NUCLEUS == TESTS['nucleus']
    assert 'paste("GO BP sets in the GMT", if (is.null(sets)) 0' in r and cs.NO_GMT == 'GO BP sets in the GMT 0'


def _rscript():
    """The Rscript command with edgeR: $RSCRIPT (e.g. 'apptainer exec clusters.sif Rscript'), else Rscript on PATH."""
    cmd = shlex.split(os.environ.get('RSCRIPT', 'Rscript'))
    try:
        ok = subprocess.run(cmd + ['-e', 'library(edgeR)'], capture_output=True).returncode == 0
    except OSError:
        ok = False
    return cmd if ok else None


@pytest.mark.skipif(_rscript() is None, reason='no Rscript with edgeR (set RSCRIPT)')
@pytest.mark.parametrize('replicate', ['', 'r1'])
def test_edger_script_writes_its_tables_when_every_sample_is_below_min_nuclei(tmp_path, replicate):
    """min_nuclei leaves out every sample: both modes write their tables (no fit, nothing merged), and exit 0."""
    rng = np.random.default_rng(0)
    n = 4                                                   # 2 clusters of 2 samples, each below min_nuclei 50
    table = pd.DataFrame({'sample': [f's{i}' for i in range(n)], 'cluster': ['0', '0', '1', '1'],
                          'replicate': replicate, 'nuclei': 1})
    counts = rng.poisson(5, (20, n))
    (tmp_path / 'genes.txt').write_text('\n'.join(f'g{i}' for i in range(20)) + '\n')
    for prefix in ('res0.6', 'dge'):
        cs.write_test_input(str(tmp_path / prefix), counts, table)
    pd.DataFrame({'a': ['0'], 'b': ['1'], 'graph_share': [0.5]}).to_csv(tmp_path / 'res0.6_pairs.csv', index=False)
    script = str(Path(__file__).resolve().parents[2] / 'bin' / 'clusters_edger.R')
    for args in (['pairs', '1', '0.05', '3', '50'], ['dge', '1', '0.05', '3', '50', '100', '1']):
        r = subprocess.run(_rscript() + [script] + args, cwd=tmp_path, capture_output=True, text=True)
        assert r.returncode == 0, r.stderr
    edger = pd.read_csv(tmp_path / 'res0.6_edger.csv')
    assert len(edger) == 1 and edger[['de_treat', 'de_treat_unpaired']].isna().all().all()   # not tested
    assert pd.read_csv(tmp_path / 'pair_summary.csv').empty
    assert pd.read_csv(tmp_path / 'logcpm.csv', index_col=0).shape == (20, 0)
    for name in ('dge_pairs', 'dge_markers', 'camera_go'):
        assert pd.read_csv(tmp_path / f'{name}.csv.gz').empty
    # the fixed settings, for the Methods
    dge = cs.dge_settings((tmp_path / 'fit_info.txt').read_text())
    assert dge['camera set size'] == [15, 500]
    per_nucleus = 'filterByExpr, min.count = 1, min.total.count = 15, large.n = 10, min.prop = 0.1'
    assert dge['expression filter'] == ('filterByExpr, edgeR defaults' if replicate else per_nucleus)


def test_dge_settings_are_empty_for_an_older_fit_info():
    assert cs.dge_settings('edgeR 4.8.2 limma 3.66.0 R version 4.5\nGO BP sets in the GMT 0\n') == {}


@pytest.mark.skipif(_rscript() is None, reason='no Rscript with edgeR (set RSCRIPT)')
def test_edger_rest_without_replicates_takes_an_equal_share_of_each_other_cluster(tmp_path):
    """Nucleus-level markers: 'the rest' of cluster 0, capped at 300 nuclei, takes 100 from each of clusters 1, 2
    and 3 (3000, 500 and 200 nuclei), not a pooled sample that the 3000-nucleus cluster would dominate. A cluster
    smaller than its share gives all its nuclei; under the cap, the rest is every other nucleus. The sample is seeded
    per cluster: the same seed gives the same nuclei."""
    script = (Path(__file__).resolve().parents[2] / 'bin' / 'clusters_edger.R').as_posix()
    code = """
    for (e in parse("{script}")) if (is.call(e) && identical(e[[1]], as.name("<-")) &&
                                     as.character(e[[2]]) %in% c("cluster_order", "nucleus_cols")) eval(e)
    sizes <- c("0" = 50, "1" = 3000, "2" = 500, "3" = {small})
    cl <- rep(names(sizes), sizes)
    d <- list(samples = data.frame(sample = paste0("n", seq_along(cl)), cluster = cl))
    count <- function(nc) {{ t <- table(nc$group, d$samples$cluster[match(nc$cols, d$samples$sample)]);
                             cat(paste(t["rest", ], collapse = " "), "\\n") }}
    a <- nucleus_cols(d, "0", NULL, {cap}, 7L); b <- nucleus_cols(d, "0", NULL, {cap}, 7L)
    count(a); cat(identical(a$cols, b$cols), "\\n")
    """
    def run(small, cap):
        r = subprocess.run(_rscript() + ['-e', code.format(script=script, small=small, cap=cap)],
                           capture_output=True, text=True)
        assert r.returncode == 0, r.stderr
        return r.stdout.split('\n')[:2]
    counts, same = run(200, 300)
    assert counts.split() == ['0', '100', '100', '100'] and same.strip() == 'TRUE'
    counts, _ = run(40, 300)                                       # cluster 3 has fewer than its share: all of it
    assert counts.split() == ['0', '100', '100', '40']
    counts, _ = run(200, 10_000)                                   # under the cap: every other nucleus
    assert counts.split() == ['0', '3000', '500', '200']


@pytest.mark.skipif(_rscript() is None, reason='no Rscript with edgeR (set RSCRIPT)')
def test_edger_pairs_reports_across_replicates_pairs_only_as_de_treat_unpaired(tmp_path):
    """Clusters 0 and 1 share 4 replicates (paired). Cluster 2 is in r4 and r5: it shares 1 replicate with each
    (across replicates). Cluster 3 is in r6 alone: it shares none. The across pairs get no de_treat (rule 1 never
    merges them). With a shared replicate they get a gene count in de_treat_unpaired, from the same fit: 0 for cluster
    2 against cluster 0 (same expression), more against cluster 1. With none shared, there is no test (NA)."""
    rng = np.random.default_rng(1)
    rows = [(c, f'r{i}') for c in '01' for i in range(1, 5)] + [('2', 'r4'), ('2', 'r5'), ('3', 'r6')]
    table = pd.DataFrame({'sample': [f'{c}|{r}' for c, r in rows], 'cluster': [c for c, _ in rows],
                          'replicate': [r for _, r in rows], 'nuclei': 100})
    n_genes = 300
    mean = np.full(n_genes, 200.0)
    up = mean.copy()
    up[:40] *= 16                                                                    # cluster 1: 40 genes 16-fold up
    counts = np.column_stack([rng.negative_binomial(20, 20 / (20 + (up if c == '1' else mean)))
                              for c in table['cluster']])
    (tmp_path / 'genes.txt').write_text('\n'.join(f'g{i}' for i in range(n_genes)) + '\n')
    cs.write_test_input(str(tmp_path / 'res0.6'), counts, table)
    pd.DataFrame({'a': ['0', '0', '1', '0'], 'b': ['1', '2', '2', '3'], 'graph_share': 0.5}).to_csv(
        tmp_path / 'res0.6_pairs.csv', index=False)
    script = str(Path(__file__).resolve().parents[2] / 'bin' / 'clusters_edger.R')
    r = subprocess.run(_rscript() + [script, 'pairs', '1', '0.05', '3', '50'], cwd=tmp_path, capture_output=True,
                       text=True)
    assert r.returncode == 0, r.stderr
    e = pd.read_csv(tmp_path / 'res0.6_edger.csv', dtype={'a': str, 'b': str}).set_index(['a', 'b'])
    assert 'de_qlf_lfc' not in e.columns                                           # glmTreat only
    assert list(e['test']) == ['paired'] + ['across replicates'] * 3
    assert list(e['replicates']) == [4, 1, 1, 0]
    assert e.loc[('0', '1'), 'de_treat'] > 0 and pd.isna(e.loc[('0', '1'), 'de_treat_unpaired'])
    across = e.loc[[('0', '2'), ('1', '2'), ('0', '3')]]
    assert across[['de_treat', 'genes_tested']].isna().all().all()    # rule 1 never merges them
    assert across.loc[('0', '2'), 'de_treat_unpaired'] == 0 and across.loc[('1', '2'), 'de_treat_unpaired'] > 0
    assert pd.isna(across.loc[('0', '3'), 'de_treat_unpaired'])                    # no shared replicate: no test


@pytest.mark.skipif(_rscript() is None, reason='no Rscript with edgeR (set RSCRIPT)')
def test_edger_dge_does_not_test_pairs_that_share_no_replicate(tmp_path):
    """Mode dge, the design of the test above. Cluster 3 (r6 alone) shares no replicate with any cluster: its pairs
    get the label 'sharing no replicate (cannot be tested)', NA counts and no gene or GO rows. Pairs with 1 or more
    shared replicates are tested as before. Cluster 3 still has markers against the rest, and a cluster's unique
    genes are up against every cluster it was tested against."""
    from reports.clusters_tables import TESTS
    rng = np.random.default_rng(1)
    rows = [(c, f'r{i}') for c in '01' for i in range(1, 5)] + [('2', 'r4'), ('2', 'r5'), ('3', 'r6')]
    table = pd.DataFrame({'sample': [f'{c}|{r}' for c, r in rows], 'cluster': [c for c, _ in rows],
                          'replicate': [r for _, r in rows], 'nuclei': 100})
    n_genes = 300
    mean = np.full(n_genes, 200.0)
    up = mean.copy()
    up[:40] *= 16                                                                    # cluster 1: 40 genes 16-fold up
    counts = np.column_stack([rng.negative_binomial(20, 20 / (20 + (up if c == '1' else mean)))
                              for c in table['cluster']])
    (tmp_path / 'genes.txt').write_text('\n'.join(f'g{i}' for i in range(n_genes)) + '\n')
    cs.write_test_input(str(tmp_path / 'dge'), counts, table)
    script = str(Path(__file__).resolve().parents[2] / 'bin' / 'clusters_edger.R')
    r = subprocess.run(_rscript() + [script, 'dge', '1', '0.05', '3', '50', '100', '1'], cwd=tmp_path,
                       capture_output=True, text=True)
    assert r.returncode == 0, r.stderr
    ps = pd.read_csv(tmp_path / 'pair_summary.csv', dtype={'group1': str, 'group2': str})
    ps = ps.set_index(['group1', 'group2'])
    none = [p for p in ps.index if '3' in p]
    assert (ps.loc[none, 'test'] == TESTS['none']).all() and (ps.loc[none, 'replicates_shared'] == 0).all()
    assert ps.loc[none, ['up_in_group1', 'up_in_group2', 'total']].isna().all().all()
    assert ps.loc[('0', '1'), 'test'] == 'paired' and ps.loc[('0', '1'), 'total'] > 0
    assert ps.loc[('0', '2'), 'test'] == 'across replicates' and ps.loc[('1', '2'), 'total'] > 0   # 1 shared: tested
    de = pd.read_csv(tmp_path / 'dge_pairs.csv.gz', dtype={'group1': str, 'group2': str})
    assert not ((de['group1'] == '3') | (de['group2'] == '3')).any()
    assert {('0', '1'), ('0', '2'), ('1', '2')} == set(zip(de['group1'], de['group2'], strict=True))
    mk = pd.read_csv(tmp_path / 'dge_markers.csv.gz', dtype={'cluster': str})
    assert set(mk['cluster']) == {'0', '1', '2', '3'}
    assert not mk.loc[mk['cluster'] == '3', 'unique'].any()          # tested against no cluster: no unique genes
    # cluster 1's 40 up genes are up against 0 and 2 (the clusters it was tested against): unique
    assert mk[(mk['cluster'] == '1') & mk['unique']]['gene'].isin([f'g{i}' for i in range(40)]).sum() > 20


@pytest.mark.skipif(_rscript() is None, reason='no Rscript with edgeR (set RSCRIPT)')
@pytest.mark.parametrize('case', ['pseudobulk', 'nucleus', 'one cluster'])
def test_edger_dge_in_chunks_writes_the_same_files_as_one_task(tmp_path, case):
    """dge_fit, dge_chunk (2 contrasts each, each in its own folder, as in the pipeline) and dge_combine write the
    same files as mode dge, byte for byte, with camera GO sets. One cluster has no contrasts: one empty chunk."""
    rng = np.random.default_rng(2)
    clusters = '0' if case == 'one cluster' else '012'
    if case == 'nucleus':
        rows = [(c, '', 1) for c in clusters for _ in range(30)]
    else:
        rows = [(c, f'r{i}', 100) for c in clusters for i in range(1, 5)]
    table = pd.DataFrame({'sample': [f's{i}' for i in range(len(rows))], 'cluster': [c for c, _, _ in rows],
                          'replicate': [r for _, r, _ in rows], 'nuclei': [n for _, _, n in rows]})
    n_genes = 200
    mean = np.full(n_genes, 50.0 if case == 'nucleus' else 200.0)
    up = mean.copy()
    up[:30] *= 8
    counts = np.column_stack([rng.negative_binomial(20, 20 / (20 + (up if c == '1' else mean)))
                              for c in table['cluster']])
    genes = [f'g{i}' for i in range(n_genes)]
    gmt = tmp_path / 'sets.gmt'
    gmt.write_text(''.join(f'set{k}\tna\t' + '\t'.join(genes[k * 20:k * 20 + 20]) + '\n' for k in range(10)))
    one, fit, comb = (tmp_path / x for x in ('one', 'fit', 'combine'))
    for folder in (one, fit):
        folder.mkdir()
        (folder / 'genes.txt').write_text('\n'.join(genes) + '\n')
        cs.write_test_input(str(folder / 'dge'), counts, table)
    script = str(Path(__file__).resolve().parents[2] / 'bin' / 'clusters_edger.R')
    head = ['1', '0.05', '3', '5']

    def run(folder, *args):
        r = subprocess.run(_rscript() + [script, *args], cwd=folder, capture_output=True, text=True,
                           env={**os.environ, 'NXF_TASK_CPUS': '2'})
        assert r.returncode == 0, r.stderr

    run(one, 'dge', *head, '100', '1', str(gmt))
    run(fit, 'dge_fit', *head, '100', '1', str(gmt))
    n_jobs = int((fit / 'jobs.txt').read_text())
    assert n_jobs == (0 if case == 'one cluster' else 3 + 3)
    comb.mkdir()
    (comb / 'dge_fit.rds').symlink_to(fit / 'dge_fit.rds')
    for first in range(1, n_jobs + 1, 2) if n_jobs else [1]:
        chunk = tmp_path / f'chunk_{first}'
        chunk.mkdir()
        (chunk / 'dge_fit.rds').symlink_to(fit / 'dge_fit.rds')
        run(chunk, 'dge_chunk', *head, str(first), str(min(first + 1, n_jobs)))
        (comb / f'dge_chunk_{first:08d}.rds').symlink_to(chunk / f'dge_chunk_{first:08d}.rds')
    run(comb, 'dge_combine', *head)
    for name in ('dge_pairs.csv.gz', 'dge_markers.csv.gz', 'camera_go.csv.gz', 'pair_summary.csv', 'logcpm.csv',
                 'fit_info.txt'):
        a, b = one / name, comb / name
        if name.endswith('.gz'):
            assert gzip.decompress(a.read_bytes()) == gzip.decompress(b.read_bytes()), name
        else:
            assert a.read_bytes() == b.read_bytes(), name
    if case == 'pseudobulk':
        assert not pd.read_csv(one / 'camera_go.csv.gz').empty                  # the GO sets were tested
