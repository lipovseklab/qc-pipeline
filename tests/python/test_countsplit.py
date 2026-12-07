"""Tests of bin/countsplit.py (the split and the cluster rules): `pytest tests/python`. Data are made up here."""
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pytest
import scipy.sparse as sp
from scipy import stats

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / 'bin'))

import countsplit as cs   # noqa: E402


def test_key_matches_topometry_column_names():
    assert cs.key(0.6) == 'topo_clusters_ms_res0.6'
    assert cs.key(1.0) == 'topo_clusters_ms_res1'
    assert cs.key(1) == 'topo_clusters_ms_res1'


def test_candidates_are_topometry_resolutions_in_range():
    assert cs.candidates(0.6, 1.0) == [0.6, 0.8, 1]
    assert cs.candidates(0.6, 0.6) == [0.6]
    with pytest.raises(SystemExit):
        cs.candidates(1.3, 1.5)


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
