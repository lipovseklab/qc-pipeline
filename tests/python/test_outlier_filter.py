"""Tests of the mitochondrial % rule in bin/outlier_filter.py: `pytest tests/python`. Data are made up here."""
import sys
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / 'bin'))

from outlier_filter import get_outliers, mito_zoom   # noqa: E402

FILTERS = ['tscp_count', 'mread_count', 'gene_count']


def make_adata():
    """Two clusters of singlets: A with low mito % (median ~0.2), B with high mito % (median ~2.5); named test nuclei."""
    rng = np.random.default_rng(0)
    n = 200
    mito = np.r_[rng.normal(0.2, 0.03, n), rng.normal(2.5, 0.3, n)].clip(0.01)
    obs = pd.DataFrame({
        'cluster': pd.Categorical(['A'] * n + ['B'] * n),
        'calls': 'singlet',
        'tscp_count': rng.normal(2000, 100, 2 * n).round(),
        'mread_count': rng.normal(3000, 100, 2 * n).round(),
        'gene_count': rng.normal(1000, 50, 2 * n).round(),
        'pct_counts_mito': mito,
    }, index=[f'n{i}' for i in range(2 * n)])
    named = {'A_0.8': ('A', 0.8),      # > 5 MADs above A's median, below 1%
             'A_1.5': ('A', 1.5),      # > 5 MADs above A's median, above 1%
             'B_3': ('B', 3.0),        # within B's spread, above 1%
             'B_6': ('B', 6.0),        # above 5%
             'dbl_7': ('A', 7.0)}      # a doublet: only the doublet rule flags it
    for name, (cl, m) in named.items():
        obs.loc[name] = obs.iloc[0]
        obs.loc[name, ['cluster', 'pct_counts_mito']] = [cl, m]
    obs.loc['dbl_7', 'calls'] = 'doublet'
    obs['cluster'] = pd.Categorical(obs['cluster'])
    return ad.AnnData(X=np.zeros((len(obs), 1), dtype=np.float32), obs=obs)


@pytest.fixture(autouse=True)
def in_tmp(tmp_path, monkeypatch):
    """get_outliers writes its outlier table to the working folder."""
    monkeypatch.chdir(tmp_path)


def mito_outliers(**kw):
    a = make_adata()
    get_outliers(a, FILTERS, 'cluster', 'calls', 'test', **kw)
    flagged = a.obs.index[a.obs['outlier_pct_counts_mito'].astype(bool)]
    return {n for n in flagged if not n.startswith('n')}, a


def test_default_flags_every_nucleus_above_1_percent():
    named, a = mito_outliers()
    assert named == {'A_1.5', 'B_3', 'B_6'}
    singlets = a.obs[a.obs['calls'] == 'singlet']
    assert (singlets['outlier_pct_counts_mito'].astype(bool) == (singlets['pct_counts_mito'] > 1)).all()


def test_mito_max_5_is_the_paper_rule():
    """> 5 MADs above the cluster median and > 1%, or > 5%: B_3 is kept (normal for its cluster), A_0.8 is below 1%."""
    named, _ = mito_outliers(mito_max=5, mito_mad_floor=1)
    assert named == {'A_1.5', 'B_6'}


@pytest.mark.parametrize('floor, expected', [(0.5, {'A_0.8', 'A_1.5', 'B_6'}), (2, {'B_6'})])
def test_mad_floor(floor, expected):
    named, _ = mito_outliers(mito_max=5, mito_mad_floor=floor)
    assert named == expected


def test_doublets_are_not_counted_as_mito_outliers():
    _, a = mito_outliers()
    assert not a.obs.loc['dbl_7', 'outlier_pct_counts_mito']
    assert a.obs.loc['dbl_7', 'outlier_doublet']


@pytest.mark.parametrize('mito_max, floor, expected', [(1, 1, 2), (5, 1, 2), (0, 1, 2), (0, 0, 1), (300, 200, 100)])
def test_mito_zoom_is_positive_and_bounded(mito_max, floor, expected):
    assert mito_zoom(mito_max, floor) == expected


def test_missing_doublet_column_stops_with_a_clear_message():
    a = make_adata()
    with pytest.raises(SystemExit, match="no obs column 'scDblFinder_calls'"):
        get_outliers(a, FILTERS, 'cluster', 'scDblFinder_calls', 'test')
