"""Tests of bin/gep_lib and bin/gep_analysis.py: `pytest tests/python`.

Data: the public test set test/adata_test.h5ad (mouse lymph node, see test/README.md). Ages, replicates, clusters and
GEP usages are made up here, only to exercise the code.
"""
import base64
import gzip
import json
import subprocess
import os
import sys
from pathlib import Path

import anndata as ad
import matplotlib
import numpy as np
import pandas as pd
import pytest
import scanpy as sc
import scipy.sparse as sp

matplotlib.use('Agg')
ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / 'bin'))

import matplotlib.pyplot as plt   # noqa: E402
from matplotlib.collections import LineCollection, PathCollection   # noqa: E402
from gep_lib import blocks, dotplot, enrich, figures, io, membership, panels, report, style, superplot   # noqa: E402


def test_age_colours_unchanged():
    assert style.age_palette(['E14', 'P0', 'P4']) == {'E14': '#f77189', 'P0': '#50b131', 'P4': '#3ba3ec'}


def test_ramp_goes_light_to_dark():
    cmap = style.expression_cmap()
    brightness = [sum(cmap(x)[:3]) for x in np.linspace(0, 1, 6)]
    assert brightness == sorted(brightness, reverse=True)


def frame(rows):
    """rows: (group, replicate, batch, value, number of cells)."""
    out = [(g, r, b, v) for g, r, b, v, n in rows for _ in range(n)]
    table = pd.DataFrame(out, columns=['group', 'replicate', 'batch', 'value'])
    return table['value'].to_numpy(), table[['group', 'replicate', 'batch']]


def test_means_are_taken_over_replicates_not_cells_or_batches():
    # replicate r1 is measured in two batches (technical), r2 in one; cell numbers are very unequal
    values, design = frame([('a', 'r1', 'x', 1.0, 100), ('a', 'r1', 'y', 3.0, 10), ('a', 'r2', 'x', 6.0, 10)])
    s = superplot.summarise(values, design, ['a'], min_cells=10)
    assert len(s.points) == 3
    assert s.groups.loc['a', 'n'] == 2
    assert s.groups.loc['a', 'mean'] == pytest.approx((2.0 + 6.0) / 2)
    assert np.isnan(s.groups.loc['a', 'sd'])                       # below three replicates


@pytest.mark.parametrize('design_name, rows, n, mean', [
    ('batch nested in replicate', [('a', 'r1', 'b1', 1, 20), ('a', 'r1', 'b2', 2, 20), ('a', 'r2', 'b3', 3, 20),
                                   ('a', 'r3', 'b4', 5, 20)], 3, (1.5 + 3 + 5) / 3),
    ('batch crossed with replicate', [('a', r, b, v, 20) for r, v in (('r1', 1), ('r2', 2), ('r3', 6)) for b in ('x', 'y')],
     3, 3.0),
    ('batch is the replicate', [('a', 'r1', 'r1', 1, 20), ('a', 'r2', 'r2', 3, 50), ('a', 'r3', 'r3', 8, 20)], 3, 4.0),
    ('no batch', [('a', 'r1', '', 1, 20), ('a', 'r2', '', 3, 50), ('a', 'r3', '', 8, 20)], 3, 4.0),
])
def test_designs(design_name, rows, n, mean):
    s = superplot.summarise(*frame(rows), ['a'])
    assert (s.groups.loc['a', 'n'], s.groups.loc['a', 'mean']) == (n, pytest.approx(mean)), design_name
    assert np.isfinite(s.groups.loc['a', 'sd'])


def test_without_replicates_there_is_no_n_or_mean():
    s = superplot.summarise(*frame([('a', '', 'x', 1, 20), ('a', '', 'y', 2, 20)]), ['a'])
    assert len(s.points) == 2 and s.replicates.empty
    assert np.isnan(s.groups.loc['a', 'mean']) and pd.isna(s.groups.loc['a', 'n'])


def test_small_groups_are_dropped_and_listed():
    s = superplot.summarise(*frame([('a', 'r1', 'x', 1, 20), ('a', 'r2', 'x', 9, 3)]), ['a'], min_cells=10)
    assert s.groups.loc['a', 'mean'] == 1 and list(s.dropped['replicate']) == ['r2']


def test_marker_shapes():
    nested = pd.DataFrame({'group': ['a', 'a', 'b'], 'replicate': ['a1', 'a2', 'b1']})
    assert superplot.replicate_markers(nested) == {('a', 'a1'): 'o', ('a', 'a2'): '^', ('b', 'b1'): 'o'}
    crossed = pd.DataFrame({'group': ['a', 'a', 'b', 'b'], 'replicate': ['d1', 'd2', 'd1', 'd2']})
    shapes = superplot.replicate_markers(crossed)
    assert shapes[('a', 'd2')] == shapes[('b', 'd2')] != shapes[('a', 'd1')]


@pytest.mark.parametrize('max_points, violins', [(300, False), (299, True)])
def test_point_limit(tmp_path, monkeypatch, max_points, violins):
    values, design = frame([('a', 'r1', 'x', 1, 100), ('a', 'r2', 'x', 2, 200)])
    seen = []
    original = superplot.draw
    monkeypatch.setattr(figures.superplot, 'draw', lambda *a, **k: seen.append(a[5]) or original(*a, **k))
    figures.plot_superplot_figure([('v', values, 'v', True, False)], design, [('all', np.ones(300, bool))], ['a'],
                                  'replicate', 'batch', tmp_path / 'f', ['png'], 't', max_points)
    assert seen == [violins]
    assert (tmp_path / 'f.png').exists()


def test_points_are_mixed_and_the_mean_is_on_top():
    values, design = frame([('a', 'r1', 'x', 1, 100), ('a', 'r2', 'x', 2, 100), ('a', 'r3', 'y', 3, 100)])
    fig, ax = plt.subplots()
    superplot.draw(ax, values, design, ['a'], {'x': '#ff0000', 'y': '#0000ff'}, violins=False)
    cloud = next(c for c in ax.collections if len(c.get_offsets()) == 300)      # one collection for both batches
    is_blue = cloud.get_facecolors()[:, 2] > 0.5
    assert is_blue.sum() == 100 and np.count_nonzero(np.diff(is_blue.astype(int))) > 20     # interleaved, not in two runs
    markers = [c for c in ax.collections if isinstance(c, PathCollection) and len(c.get_offsets()) == 1]
    lines = [c for c in ax.collections if isinstance(c, LineCollection)]          # mean bar and SD whisker
    assert len(markers) == 3 and lines and min(c.get_zorder() for c in lines) > max(c.get_zorder() for c in markers)
    plt.close(fig)


def test_violins_are_the_default(tmp_path, monkeypatch):
    values, design = frame([('a', 'r1', 'x', 1, 20)])
    seen = []
    original = superplot.draw
    monkeypatch.setattr(figures.superplot, 'draw', lambda *a, **k: seen.append(a[5]) or original(*a, **k))
    figures.plot_superplot_figure([('v', values, 'v', True, False)], design, [('all', np.ones(20, bool))], ['a'],
                                  'replicate', 'batch', tmp_path / 'f', ['png'], 't')
    assert seen == [True]


def test_gene_means_by_age_follow_the_design():
    values, design = frame([('a', 'r1', 'x', 1.0, 100), ('a', 'r1', 'y', 3.0, 10), ('a', 'r2', 'x', 6.0, 10)])
    assert figures.gene_age_means(values, design, ['a', 'b'], 10)['a'] == pytest.approx(4.0)        # over replicates
    assert figures.gene_age_means(values, design.assign(replicate=''), ['a'], 10)['a'] == pytest.approx((160 / 110 + 3.0) / 2)   # batch x pools its cells
    assert figures.gene_age_means(values, design.assign(replicate='', batch=''), ['a'], 10)['a'] == pytest.approx(190 / 120)
    # the default smallest group is 20 cells: the two groups of 10 are left out
    assert figures.MIN_CELLS == 20 and figures.gene_age_means(values, design, ['a'])['a'] == pytest.approx(1.0)


def usage_adata():
    """Two clusters x two ages; GEP_1 used by cluster a only, GEP_2 by three cells of cluster b only."""
    n = 60
    obs = pd.DataFrame({'cl': ['a'] * 40 + ['b'] * 20, 'age': (['E14'] * 25 + ['P0'] * 15) + ['E14'] * 20,
                        'GEP_1': np.r_[np.linspace(0.2, 0.8, 40), np.zeros(20)]}, index=[f'c{i}' for i in range(n)])
    obs['GEP_2'] = 0.0
    obs.loc[obs.index[40:43], 'GEP_2'] = 0.9
    obs['GEP_3'] = 1 - obs['GEP_1'] - obs['GEP_2']
    return ad.AnnData(np.zeros((n, 1)), obs=obs)


def test_mean_usage_by_group_is_a_plain_mean():
    a = usage_adata()
    mean = figures.mean_usage(a, 'cl')
    obs = a.obs
    assert mean.loc['a', 1] == pytest.approx(obs['GEP_1'][:40].mean()) == pytest.approx(0.5)
    assert mean.loc['b', 2] == pytest.approx(3 * 0.9 / 20)               # no cut-off: a few high cells count as their mean
    assert mean.loc['b'].tolist() == pytest.approx([0.0, 0.135, 0.865])
    pair = figures.mean_usage(a, ['cl', 'age'])
    assert pair.loc[('a', 'P0'), 1] == pytest.approx(obs['GEP_1'][25:40].mean())
    assert np.allclose(pair.sum(axis=1), 1)                                # usages add up to 1 in every cell


def test_no_gep_is_dropped(tmp_path):
    a = usage_adata()
    use = figures.gep_use(a, 'cl', min_cells=20)
    assert list(use.index) == [1, 2, 3] and 'used' not in use
    assert use.loc[1, 'cluster'] == 'a' and use.loc[1, 'max_cluster_mean'] == pytest.approx(0.5)
    assert use.loc[2, 'mean_usage'] == pytest.approx(2.7 / 60)
    pal = {'age': {'E14': '#111111', 'P0': '#222222'}}
    _, by_cluster = figures.plot_usage_by_cluster(a, 'cl', pal, tmp_path / 'c', ['png'], min_cells=20)
    assert sorted(by_cluster.columns) == [1, 2, 3]                         # GEP_2, barely used, is still a column
    assert by_cluster.loc['b', 2] == pytest.approx(3 * 0.9 / 20)
    _, grid = figures.plot_usage_by_cluster_and_age(a, 'cl', 'age', pal, tmp_path / 'g', ['png'], 20, None,
                                                    list(by_cluster.columns))
    assert list(grid.columns) == list(by_cluster.columns)
    # one heatmap: rows are the cluster x age groups that have cells, grouped by cluster, ages in order
    assert list(grid.index) == [('a', 'E14'), ('a', 'P0'), ('b', 'E14')]
    assert grid.loc[('a', 'E14'), 1] == pytest.approx(a.obs['GEP_1'][:25].mean())
    assert grid.loc[('a', 'P0')].isna().all()                               # 15 cells < 20: grey


def test_cluster_age_heatmap_is_one_block_heatmap(tmp_path, monkeypatch):
    a = usage_adata()
    seen = []
    original = figures.block_heatmap
    monkeypatch.setattr(figures, 'block_heatmap', lambda *args, **k: seen.append((args, k)) or original(*args, **k))
    figures.plot_usage_by_cluster_and_age(a, 'cl', 'age', {'age': {'E14': '#111111', 'P0': '#222222'}},
                                          tmp_path / 'g', ['png'], 10)
    (table, blocks, rows, label), kwargs = seen[0]
    assert blocks == ['a', 'a', 'b'] and rows == ['E14', 'P0', 'E14'] and label == 'mean usage'
    assert kwargs['vmax'] == 1 and kwargs['row_colours'] == ['#111111', '#222222', '#111111']


def test_groups_below_min_cells_stay_in_the_figures(tmp_path):
    # cluster 'b' (the only one of cell type B) never reaches min_cells at any age
    obs = pd.DataFrame({'cl': ['a'] * 40 + ['b'] * 6, 'age': (['E14'] * 20 + ['P0'] * 20) + ['E14', 'P0'] * 3,
                        'ctype': ['A'] * 40 + ['B'] * 6, 'GEP_1': 0.5, 'GEP_2': 0.5}, index=[str(i) for i in range(46)])
    a = ad.AnnData(np.zeros((46, 1)), obs=obs)
    pal = {'age': {'E14': '#111111', 'P0': '#222222'}}
    _, grid = figures.plot_usage_by_cluster_and_age(a, 'cl', 'age', pal, tmp_path / 'c', ['png'], 20, 'ctype')
    assert list(grid.index.get_level_values(0).unique()) == ['a', 'b']
    assert grid.loc['b'].isna().all().all()
    _, by_cluster = figures.plot_usage_by_cluster(a, 'cl', pal, tmp_path / 'k', ['png'], 'ctype', 20)
    assert list(by_cluster.index) == ['a', 'b'] and by_cluster.loc['b'].isna().all()
    _, by_age = figures.plot_usage_by_age(a, 'age', pal, tmp_path / 'a', ['png'], 'ctype', 20)
    assert [i for i in by_age.index if i.startswith('B')] == ['B | E14', 'B | P0']
    # nothing at all reaches min_cells: still drawn, all grey
    figures.plot_usage_by_cluster_and_age(a, 'cl', 'age', pal, tmp_path / 'c2', ['png'], 100, 'ctype')
    figures.plot_usage_by_age(a, 'age', pal, tmp_path / 'a2', ['png'], 'ctype', 100)
    use = figures.gep_use(a, 'cl', min_cells=100)
    assert list(use.index) == [1, 2] and (use['cluster'] == '').all()


def test_cells_without_a_cell_type_form_their_own_block(tmp_path):
    obs = pd.DataFrame({'cl': ['a'] * 40 + ['b'] * 40, 'age': ['E14', 'P0'] * 40,
                        'ctype': pd.Categorical(['A'] * 40 + [None] * 40), 'GEP_1': 0.5}, index=[str(i) for i in range(80)])
    a = ad.AnnData(np.zeros((80, 1)), obs=obs)
    pal = {'age': {'E14': '#111111', 'P0': '#222222'}}
    assert blocks.block_order(a, 'ctype') == ['A', 'unassigned']
    assert blocks.cluster_blocks(a, 'cl', 'ctype').to_dict() == {'a': 'A', 'b': 'unassigned'}
    _, by_age = figures.plot_usage_by_age(a, 'age', pal, tmp_path / 'a', ['png'], 'ctype')
    assert list(by_age.index) == ['A | E14', 'A | P0', 'unassigned | E14', 'unassigned | P0']
    _, by_cluster = figures.plot_usage_by_cluster_and_age(a, 'cl', 'age', pal, tmp_path / 'c', ['png'], 20, 'ctype')
    assert list(by_cluster.index.get_level_values(0).unique()) == ['a', 'b']
    assert [name for name, _ in figures.superplot_scopes(a, 'ctype')][-1] == 'unassigned'


def test_stored_batch_colours_are_used():
    obs = pd.DataFrame({'run': pd.Categorical(['x', 'y'])}, index=['c1', 'c2'])
    a = ad.AnnData(np.zeros((2, 1)), obs=obs, uns={'run_colors': ['#111111', '#222222']})
    design = superplot.design_table(a.obs.assign(age='P0'), 'age', None, 'run')
    assert figures.superplot_colours(design, a, 'run') == {'x': '#111111', 'y': '#222222'}


def test_ages_keep_their_colour_in_a_subset():
    ages = pd.Categorical(['P4', 'P4'], categories=['E14', 'P0', 'P4'])
    a = ad.AnnData(np.zeros((2, 1)), obs=pd.DataFrame({'age': ages, 'cl': ['0', '1']}, index=['c1', 'c2']))
    palette = figures.group_palettes(a, 'age', 'cl')['age']
    assert palette['P4'] == style.age_palette(['E14', 'P0', 'P4'])['P4']


def test_each_marker_gene_once_in_its_best_cluster():
    def rows(group, genes, top):
        return [(group, g, top - i, 1.0, 0.001) for i, g in enumerate(genes)]
    dge = pd.DataFrame(rows('0', ['A', 'shared', 'C'], 30) + rows('1', ['shared', 'D', 'E'], 20),
                       columns=['group', 'names', 'scores', 'logfoldchanges', 'pvals_adj'])
    markers = dotplot.pick_markers(dge, ['0', '1'], 2)
    assert markers == {'0': ['A', 'C'], '1': ['shared', 'D']}       # ranked 1st in cluster 1, 2nd in cluster 0
    genes = [g for v in markers.values() for g in v]
    assert len(genes) == len(set(genes))


def test_celltype_columns():
    a = ad.AnnData(np.zeros((4, 2)), obs=pd.DataFrame({'tissue': ['x'] * 4, 'ctype': ['a', 'a', 'b', 'b'],
                                                       'cl': ['0', '0', '1', '1']}, index=list('abcd')))
    assert blocks.celltype_column(a) == 'ctype'                    # 'tissue' has one value, so it cannot split
    assert blocks.celltype_column(a, 'nope') is None and blocks.celltype_column(a, 'none') is None
    assert list(blocks.cluster_blocks(a, 'cl', None)) == ['', '']
    assert dict(blocks.cluster_blocks(a, 'cl', 'ctype')) == {'0': 'a', '1': 'b'}


# --- colour limit of gene maps ----------------------------------------------------------------------------------
def test_colour_limit_is_the_99th_percentile():
    values = np.arange(1, 1001, dtype=float)
    assert panels.colour_limit(values) == pytest.approx(np.percentile(values, 99))


def test_colour_limit_of_a_rare_gene_uses_the_expressing_cells():
    # detected in 5 of 1000 cells (0.5%): the 99th percentile over all cells is 0
    values = np.zeros(1000)
    values[:5] = [1.0, 2.0, 3.0, 4.0, 5.0]
    assert np.percentile(values, 99) == 0
    assert panels.colour_limit(values) == pytest.approx(np.percentile([1, 2, 3, 4, 5], 99))
    assert panels.colour_limit(sp.csr_matrix(values[:, None])) == pytest.approx(np.percentile([1, 2, 3, 4, 5], 99))


def test_colour_limit_of_an_unexpressed_gene_is_none():
    assert panels.colour_limit(np.zeros(50)) is None
    assert panels.colour_limit(np.array([np.nan, np.nan])) is None


def test_rare_gene_is_drawn_with_a_limit(tmp_path):
    rng = np.random.default_rng(1)
    x = np.zeros((500, 1))
    x[:3, 0] = [2.0, 4.0, 6.0]
    a = ad.AnnData(x, obs=pd.DataFrame(index=[f'c{i}' for i in range(500)]), var=pd.DataFrame(index=['Rare']))
    a.obsm['X_p'] = rng.normal(size=(500, 2))
    fig, ax = plt.subplots()
    panels.plot_gene(a, 'Rare', 'X_p', ax, style.expression_cmap())
    assert ax.collections[0].get_clim()[1] == pytest.approx(np.percentile([2, 4, 6], 99))
    plt.close(fig)


# --- membership rule ------------------------------------------------------------------------------------------------
def membership_example():
    """Six groups of 30 cells. GEP_1's usage rises from group to group. Gene 'Up' follows it, 'Down' goes the other way,
    'Flat' does not change, 'Noisy' only roughly follows it, 'Gone' is not in the expression data."""
    groups = np.repeat(np.arange(6), 30)
    usage = pd.DataFrame({'GEP_1': groups / 10 + 0.1}, index=[f'c{i}' for i in range(180)])
    usage['GEP_2'] = 1 - usage['GEP_1']
    noisy = np.array([0.0, 2.0, 0.5, 2.5, 1.0, 3.0])          # rises, but not in step
    expr = pd.DataFrame({'Up': groups * 1.0 + 0.5, 'Down': 6.0 - groups, 'Flat': 1.0, 'Noisy': noisy[groups]},
                        index=usage.index)
    logn = ad.AnnData(sp.csr_matrix(expr.to_numpy()), obs=pd.DataFrame(index=usage.index),
                      var=pd.DataFrame(index=expr.columns))
    scores = pd.DataFrame({'GEP_1': [5.0, 4.0, 3.0, 2.0, 1.0], 'GEP_2': [1.0, 2.0, 3.0, 4.0, 5.0]},
                          index=['Gone', 'Up', 'Down', 'Flat', 'Noisy'])
    labels = pd.Series([str(g) for g in groups], index=usage.index)
    return logn, usage, scores, labels


def test_membership_rule_on_a_made_up_example():
    logn, usage, scores, labels = membership_example()
    table = membership.gep_membership(logn, usage, scores, labels, top=5)
    g1 = table[table['gep'] == 1].set_index('gene')
    assert list(g1.index) == ['Gone', 'Up', 'Down', 'Flat', 'Noisy'] and list(g1['rank']) == [1, 2, 3, 4, 5]
    assert g1.loc['Up', 'r2'] == pytest.approx(1) and g1.loc['Up', 'spearman'] == pytest.approx(1)
    assert g1.loc['Up', 'slope_sign'] == 'positive' and g1.loc['Up', 'kept']
    assert g1.loc['Down', 'r2'] == pytest.approx(1) and g1.loc['Down', 'slope_sign'] == 'negative'
    assert not g1.loc['Down', 'kept']                                      # follows the GEP the wrong way
    assert np.isnan(g1.loc['Flat', 'r2']) and not g1.loc['Flat', 'kept']
    x, y = np.arange(6) / 10, np.array([0.0, 2.0, 0.5, 2.5, 1.0, 3.0])
    assert g1.loc['Noisy', 'r2'] == pytest.approx(np.corrcoef(x, y)[0, 1] ** 2)
    assert g1.loc['Noisy', 'r2'] < 0.5 and not g1.loc['Noisy', 'kept']
    assert np.isnan(g1.loc['Gone', 'r2']) and not g1.loc['Gone', 'kept']
    assert (table['n_groups'] == 6).all()
    # GEP_2 falls as GEP_1 rises: 'Down' belongs to it
    g2 = table[table['gep'] == 2].set_index('gene')
    assert list(g2.index[g2['kept']]) == ['Down']
    # thresholds are parameters
    loose = membership.gep_membership(logn, usage, scores, labels, top=5, min_r2=0.2, min_rho=0.2)
    assert loose.set_index(['gep', 'gene']).loc[(1, 'Noisy'), 'kept']
    assert len(membership.gep_membership(logn, usage, scores, labels, top=2)) == 4


def test_membership_groups_need_min_cells_and_fall_back_to_clusters():
    obs = pd.DataFrame({'cl': ['a'] * 30 + ['b'] * 10, 'age': ['E14'] * 20 + ['P0'] * 20})
    groups = membership.membership_groups(obs, ['cl', 'age'], 20)
    assert groups.dropna().unique().tolist() == ['a | E14'] and groups.isna().sum() == 20
    assert membership.membership_groups(obs, ['cl', 'no_age'], 20).dropna().unique().tolist() == ['a']


def test_gene_lists_use_kept_genes_or_fall_back():
    table = pd.DataFrame({'gep': [1, 1, 1, 2, 2], 'gene': ['A', 'B', 'C', 'D', 'E'], 'rank': [1, 2, 3, 1, 2],
                          'kept': [False, True, True, False, False]})
    lists, fallback = membership.gep_gene_lists(table)
    assert lists == {'GEP_1': ['B', 'C'], 'GEP_2': ['D', 'E']} and fallback == [2]


def test_filtered_top_genes_table_has_the_top_genes_layout():
    table = pd.DataFrame({'gep': [1, 1, 1, 2, 2, 3], 'gene': ['C', 'A', 'B', 'D', 'E', 'F'], 'rank': [3, 1, 2, 1, 2, 1],
                          'kept': [True, False, True, False, True, False]})
    wide = membership.kept_genes_table(table, [1, 2, 3])
    assert list(wide.columns) == ['GEP_1', 'GEP_2', 'GEP_3']               # as io.top_genes: one column per GEP
    assert list(wide['GEP_1']) == ['B', 'C'] and list(wide['GEP_2'].dropna()) == ['E']     # kept only, score order
    assert wide['GEP_3'].isna().all()                                      # no fallback here


# --- enrichment -----------------------------------------------------------------------------------------------------
def enrichment_results():
    return pd.DataFrame({'gep': [1, 1, 1, 1, 2], 'geneset': ['up', 'down', 'weak', 'up2', 'x'],
                         'score': [3.0, -4.0, 1.0, 2.0, -1.0], 'pval': [0.001, 0.001, 0.5, 0.01, 0.01],
                         'padj': [0.002, 0.002, 0.5, 0.013, 0.01], 'significant': [True, True, False, True, True]})


def test_enrichment_plots_show_enriched_terms_only():
    results = enrichment_results()
    assert list(enrich.top_terms(results, 1, 10).columns) == ['up', 'up2']
    assert enrich.top_terms(results, 2, 10).empty
    fig, ax = plt.subplots()
    panels.plot_enrichment(results, 1, ax, None, 'progeny')
    assert [t.get_text() for t in ax.get_yticklabels()] == ['up', 'up2'] and ax.get_xlim()[0] == 0
    plt.close(fig)


def test_enrichment_tables_keep_every_term(monkeypatch):
    import decoupler as dc
    est = pd.DataFrame([[3.0, -4.0, 1.0]], index=['GEP_1'], columns=['up', 'down', 'weak'])
    pvals = pd.DataFrame([[0.001, 0.002, 0.5]], index=['GEP_1'], columns=['up', 'down', 'weak'])
    monkeypatch.setattr(dc.mt, 'ulm', lambda mat, net: (est, pvals))
    table = enrich.run_ulm(pd.DataFrame({'GEP_1': [1.0]}, index=['g']), None, 0.05)
    assert list(table['geneset']) == ['up', 'weak', 'down']                  # every term, by score
    assert list(table['significant']) == [True, False, True]
    assert table['padj'].tolist() == pytest.approx([0.003, 0.5, 0.003])      # Benjamini-Hochberg within the GEP


def test_bh_ignores_missing_p_values():
    adjusted = enrich._bh(np.array([0.01, np.nan, 0.02, 0.04]))
    assert np.isnan(adjusted[1])
    assert adjusted[[0, 2, 3]] == pytest.approx([0.03, 0.03, 0.04])          # n = 3 finite p-values
    assert np.isnan(enrich._bh(np.array([np.nan, np.nan]))).all()


def test_significance_uses_the_adjusted_p(monkeypatch):
    import decoupler as dc
    names = [f's{i}' for i in range(10)]
    est = pd.DataFrame([np.arange(10, 0, -1, dtype=float)], index=['GEP_1'], columns=names)
    pvals = pd.DataFrame([[0.001, 0.04] + [0.9] * 8], index=['GEP_1'], columns=names)
    monkeypatch.setattr(dc.mt, 'ulm', lambda mat, net: (est, pvals))
    table = enrich.run_ulm(pd.DataFrame({'GEP_1': [1.0]}, index=['g']), None, 0.05)
    assert table.loc[table['geneset'] == 's0', 'significant'].item()                  # 0.001 * 10 = 0.01
    assert not table.loc[table['geneset'] == 's1', 'significant'].item()              # raw 0.04, adjusted 0.04 * 10 / 2
    assert table['significant'].sum() == 1


def test_panel_genes_skip_genes_not_in_the_data(tmp_path):
    lists = {'GEP_1': ['Missing', 'A', 'B', 'C', 'D']}
    assert figures.panel_genes(lists, 'GEP_1', present=['A', 'C', 'D']) == ['A', 'C', 'D']
    rng = np.random.default_rng(2)
    a = ad.AnnData(rng.random((30, 2)), obs=pd.DataFrame({'GEP_1': rng.random(30)}, index=[f'c{i}' for i in range(30)]),
                   var=pd.DataFrame(index=['A', 'B']))
    a.obsm['X_p'] = rng.normal(size=(30, 2))
    figures.plot_gep_grid(a, a, [1], figures.USAGE_GENES, lists, {}, 'X_p', tmp_path / 'g', ['png'])   # no crash
    assert (tmp_path / 'g.png').exists()


def test_membership_rule_needs_five_groups():
    logn, usage, scores, labels = membership_example()
    few = labels.where(labels.isin(['0', '1', '2', '3']))                   # four groups
    table = membership.gep_membership(logn, usage, scores, few, top=5)
    up = table.set_index(['gep', 'gene']).loc[(1, 'Up')]
    assert up['r2'] == pytest.approx(1) and not up['kept'] and (table['n_groups'] == 4).all()
    assert not table['kept'].any()
    assert membership.gep_gene_lists(table)[1] == [1, 2]                   # every GEP falls back


def test_membership_groups_count_only_cells_with_usages():
    logn, usage, scores, labels = membership_example()
    usage = usage.copy()
    usage.iloc[:15] = np.nan                    # group '0' keeps 15 cells with usages (< 20)
    table = membership.gep_membership(logn, usage, scores, labels, top=5, min_cells=20)
    assert (table['n_groups'] == 5).all()


def test_excel_keeps_names_as_text(tmp_path):
    from openpyxl import load_workbook
    from gep_lib import excel
    table = pd.DataFrame({'gep': [1, 1], 'geneset': ['=1+1', '@SUM(A1)'], 'score': [1.0, 2.0]})
    excel.write_gep_workbook(table, tmp_path / 'x.xlsx', {'name': 'test'}, 1)
    cells = [c for row in load_workbook(tmp_path / 'x.xlsx')['GEP_1'].iter_rows(min_row=2) for c in row[:1]]
    assert [c.value for c in cells] == ['=1+1', '@SUM(A1)'] and all(c.data_type == 's' for c in cells)
    excel.write_table_workbook(pd.DataFrame({'GEP_1': ['=A1', 'Actb']}), tmp_path / 't.xlsx')
    cell = load_workbook(tmp_path / 't.xlsx')['top_genes']['A2']
    assert cell.value == '=A1' and cell.data_type == 's'


def test_fetch_writes_atomically(tmp_path):
    sys.path.insert(0, str(ROOT / 'bin'))
    import fetch_resources
    target = tmp_path / 'r.parquet'

    def broken(tmp):
        Path(tmp).write_text('partial')
        raise OSError('connection lost')

    with pytest.raises(OSError):
        fetch_resources.write_atomically(target, broken)
    assert list(tmp_path.iterdir()) == []                 # no partial file left that looks ready
    fetch_resources.write_atomically(target, lambda tmp: Path(tmp).write_text('done'))
    assert target.read_text() == 'done' and list(tmp_path.iterdir()) == [target]
    umask = os.umask(0)
    os.umask(umask)
    assert (target.stat().st_mode & 0o777) == (0o666 & ~umask)   # readable like a normal file, not owner-only


# --- the whole script --------------------------------------------------------------------------------------------
@pytest.fixture(scope='module')
def inputs(tmp_path_factory):
    tmp = tmp_path_factory.mktemp('gep')
    rng = np.random.default_rng(0)
    a = ad.read_h5ad(ROOT / 'test' / 'adata_test.h5ad')
    a = a[rng.choice(a.n_obs, 900, replace=False)].copy()
    sc.pp.filter_genes(a, min_cells=20)
    a = a[:, :800].copy()
    sc.pp.filter_cells(a, min_genes=1)
    a.raw = a.copy()
    n = a.n_obs
    a.obs['age_pretty'] = pd.Categorical(rng.choice(['E14', 'P0', 'P4'], n))
    a.obs['donor'] = [f'{age}_{rng.integers(1, 4)}' for age in a.obs['age_pretty']]
    a.obs['clusters'] = pd.Categorical(rng.choice(['0', '1', '2', '3'], n))
    a.obs['ctype'] = np.where(a.obs['clusters'].isin(['0', '1']), 'A', 'B')
    a.obsm['projection'] = rng.normal(size=(n, 2))
    a.write_h5ad(tmp / 'adata.h5ad')

    run = tmp / 'run'
    run.mkdir()
    usage = pd.DataFrame(rng.dirichlet([0.5, 0.5, 0.5], n), index=a.obs_names, columns=['1', '2', '3'])
    usage.to_csv(run / 'r.usages.k_3.dt_2_0.consensus.txt', sep='\t')
    scores = pd.DataFrame(rng.normal(size=(3, a.n_vars)), index=[1, 2, 3], columns=a.var_names)
    scores.to_csv(run / 'r.gene_spectra_score.k_3.dt_2_0.txt', sep='\t')

    genes = list(a.var_names)
    with open(tmp / 'sets.gmt', 'w') as f:
        for i in range(8):
            f.write('\t'.join([f'SET {i}%GOBP%GO:000000{i}', 'x', *rng.choice(genes, 40, replace=False)]) + '\n')
    pd.DataFrame([(f'Tf{i}', g, 1.0) for i in range(5) for g in rng.choice(genes, 30, replace=False)],
                 columns=['source', 'target', 'weight']).to_parquet(tmp / 'net.parquet')
    # PROGENy-like footprints: signed weights and adjusted p-values, as decoupler gives them
    pd.DataFrame([(f'Pathway{i}', g, rng.normal(), 0.01) for i in range(4) for g in rng.choice(genes, 60, replace=False)],
                 columns=['source', 'target', 'weight', 'padj']).to_parquet(tmp / 'progeny.parquet')
    return tmp


def run_analysis(tmp, out, *extra):
    cmd = [sys.executable, str(ROOT / 'bin' / 'gep_analysis.py'), '--adata', tmp / 'adata.h5ad', '--run_dir', tmp / 'run',
           '--run_name', 'r', '--k', '3', '--threshold', '2', '--gmt', tmp / 'sets.gmt', '--collectri', tmp / 'net.parquet',
           '--progeny', tmp / 'progeny.parquet',
           '--out', tmp / out, '--formats', 'png', '--dpi', '60', '--no_elements', '--pval', '1.0', *extra]
    done = subprocess.run([str(c) for c in cmd], capture_output=True, text=True)
    assert done.returncode == 0, done.stdout + done.stderr
    return tmp / out / 'figures', done.stdout


def test_script_with_replicates(inputs):
    figs, log = run_analysis(inputs, 'with', '--replicate', 'donor')
    assert (figs / 'superplots' / 'gep_01_usage.png').exists()
    assert not (figs / 'superplots' / 'gep_01_genes.png').exists()      # only with --superplot_genes
    assert (figs / 'gene_heatmap_by_age.png').exists()
    assert (figs / 'gep_usage_mean_by_cluster.png').exists()
    assert (figs / 'gep_progeny_GEP01-03.png').exists()
    filtered = pd.read_csv(figs.parent / 'csvs' / 'top_genes_filtered.csv')
    top = pd.read_csv(figs.parent / 'csvs' / 'top100_genes.csv')
    kept = pd.read_csv(figs.parent / 'csvs' / 'gep_genes.csv').query('kept')
    assert list(filtered.columns) == list(top.columns) == ['GEP_1', 'GEP_2', 'GEP_3']
    for gep in (1, 2, 3):
        assert list(filtered[f'GEP_{gep}'].dropna()) == list(kept[kept['gep'] == gep].sort_values('rank')['gene'])
    assert (figs.parent / 'excel' / 'top_genes_filtered.xlsx').exists()
    # the enrichment workbooks hold the significant sets only; the CSVs every set
    gsea = pd.read_csv(figs.parent / 'csvs' / 'gsea_progeny.csv')
    sheets = pd.read_excel(figs.parent / 'excel' / 'gsea_progeny.xlsx', sheet_name=None)
    assert sum(len(sheets[f'GEP_{g}']) for g in (1, 2, 3)) == int(gsea['significant'].sum())
    assert len(gsea) == 3 * 4
    assert (figs / 'gep_usage_heatmap_cluster_age.png').exists()
    assert 'cell type split: ctype' in log


def unpacked(html: str, element: str) -> str:
    start = html.index(f'id="{element}">') + len(f'id="{element}">')
    return gzip.decompress(base64.b64decode(html[start:html.index('</script>', start)])).decode('utf-8')


def payload_of(html: str) -> dict:
    return json.loads(unpacked(html, 'report-data'))


def test_script_writes_the_report(inputs):
    figs, _ = run_analysis(inputs, 'report', '--replicate', 'donor', '--report_cells', '300')
    html = (figs.parent / 'report.html').read_text(encoding='utf-8')
    data = payload_of(html)
    saved = ad.read_h5ad(figs.parent / 'anndatas' / 'adata_cnmf_sample.h5ad')
    assert 300 - 4 <= len(data['cells']['x']) <= 300 and data['subsampled']
    everything = html + unpacked(html, 'report-data')
    assert not any(f'"{name}"' in everything for name in saved.obs_names[:200])       # no barcodes
    assert 'Plotly' in unpacked(html, 'plotly-gz')
    assert data['cells']['columns']['GEP_1']['group'] == 'GEP usage'
    assert data['cells']['columns']['donor']['group'] == 'Design'
    # programmes tab: one row per GEP, usage deciles per cluster x age; no check folders -> no cluster tab
    assert data['programmes'] and set(data['programmes']['rows']) == {str(g) for g in data['all']} == {'1', '2', '3'}
    assert all(data['programmes']['rows'][g]['using'] for g in ('1', '2', '3'))
    assert data['cluster_checks'] is None
    assert all(f'id="panel-{tab}"' in html for tab in ('overview', 'projection', 'explore', 'programmes', 'methods', 'provenance'))
    assert 'Command (every option written out)' in html                    # provenance tab shows the run record
    assert 'id="panel-clusters"' not in html and 'data-tab="clusters"' not in html      # no checks: no Clusters tab
    # PROGENy first, every pathway listed for every GEP, ranked by score; the plots' terms are enriched only
    assert [name for name, _ in data['databases']] == ['progeny', 'gobp', 'collectri']
    assert html.index('data-value="progeny"') < html.index('data-value="gobp"') < html.index('data-value="collectri"')
    progeny = pd.read_csv(figs.parent / 'csvs' / 'gsea_progeny.csv')
    found = 0
    for gep in ('1', '2', '3'):
        rows = data['programmes']['terms'][gep]['progeny']['score']       # significant sets, strongest first
        assert [abs(r[1]) for r in rows] == sorted((abs(r[1]) for r in rows), reverse=True)
        saved = progeny[(progeny['gep'] == int(gep)) & (progeny['padj'] < data['rule']['pval'])]
        assert [r[0] for r in rows] == list(saved.loc[saved['score'].abs().sort_values(ascending=False).index, 'geneset'])
        found += len(rows)
        assert all(score > 0 for _, score in data['geps'][gep]['terms']['progeny'])
    assert found > 0                                                       # the fixture has significant pathways
    # one cluster x age heatmap, mean usage on 0-1
    grid = data['heatmaps']['cluster_age']
    assert len(grid['rows']) == len(grid['z']) == len(grid['colours']) and sorted(grid['geps']) == [1, 2, 3]
    assert all(v is None or 0 <= v <= 1 for row in grid['z'] for v in row)
    # gene maps carry a colour limit, and the GEP gene lists say whether they fell back to the top genes
    assert set(data['cells']['limits']) == set(data['cells']['expression'])
    assert all(isinstance(data['geps'][g]['fallback'], bool) for g in data['geps'])


def test_report_can_be_switched_off_and_needs_no_replicate(inputs):
    figs, _ = run_analysis(inputs, 'noreport', '--no_report', '--celltype_group', 'none')
    assert not (figs.parent / 'report.html').exists()
    figs, _ = run_analysis(inputs, 'plainreport', '--celltype_group', 'none', '--batch', 'none')
    data = payload_of((figs.parent / 'report.html').read_text(encoding='utf-8'))
    assert data['programmes']['usage'] is not None and data['cluster_checks'] is None


def test_obs_columns_are_grouped_and_typed():
    n = 300
    obs = pd.DataFrame({'age_pretty': ['a', 'b'] * 150, 'mouse': ['m1', 'm2', 'm3'] * 100,
                        'topo_clusters_res1': np.arange(n) % 4, 'ctype': ['x', 'y'] * 150,
                        'GEP_10': np.linspace(0, 1, n), 'GEP_2': np.linspace(0, 1, n),
                        'pct_counts_mito': np.linspace(0, 5, n), 'phase': ['G1', 'S'] * 150, 'bc1_well': ['A1', 'B1'] * 150,
                        'same': ['k'] * n, 'cell_id': [f'c{i}' for i in range(n)]})
    kept, left_out = report.classify_obs(obs, ('age_pretty', 'mouse'))
    assert kept['mouse'] == ('Design', 'cat') and kept['topo_clusters_res1'] == ('Clusterings', 'cat')
    assert kept['ctype'][0] == 'Cell identity' and kept['pct_counts_mito'] == ('QC metrics', 'num')
    assert kept['phase'][0] == 'Cell cycle' and kept['bc1_well'][0] == 'Technical'
    assert [c for c in kept if c.startswith('GEP')] == ['GEP_2', 'GEP_10']
    assert dict(left_out) == {'same': 'one value only', 'cell_id': '300 different values'}


def test_subsample_keeps_rare_groups():
    labels = pd.Series(['big'] * 10000 + ['rare'] * 20)
    take = report.subsample(labels, 1000)
    assert len(take) <= 1000 and (labels.iloc[take] == 'rare').sum() == 20 and len(set(take)) == len(take)
    assert sorted(report.subsample(labels, 0)) == list(range(len(labels)))
    many = pd.Series(np.repeat([f'c{i}' for i in range(30)], 100))
    assert set(many.iloc[report.subsample(many, 20)]) == set(many)           # at least one cell of every group


def test_report_columns_with_missing_values_and_named_colours():
    obs = pd.DataFrame({'flag': pd.array([True, False, None] * 4, dtype='boolean'),
                        'text': pd.Series(['a', 'b', np.nan] * 4, dtype=object).to_numpy(),
                        'GEP_1': 0.0, 'GEP_2': np.nan}, index=[str(i) for i in range(12)])
    a = ad.AnnData(np.zeros((12, 1)), obs=obs)
    a.obsm['X_p'] = np.zeros((12, 2))
    columns, _ = report.classify_obs(a.obs)
    assert {'flag', 'text', 'GEP_1', 'GEP_2'} <= set(columns)          # constant or empty GEPs are kept
    cells = report._cells(a, a, [], 'X_p', columns, {'text': {'a': 'tab:blue', 'b': 'C1'}}, np.arange(12))
    assert cells['columns']['text']['categories'] == ['a', 'b'] and cells['columns']['text']['codes'][:3] == [0, 1, -1]
    assert cells['columns']['text']['colours'] == ['#1f77b4', '#ff7f0e']
    assert cells['columns']['flag']['codes'][2] == -1


def test_a_failing_report_does_not_fail_the_analysis(inputs):
    # break the report on purpose
    script = (f"import sys, runpy; sys.path.insert(0, {str(ROOT / 'bin')!r}); import gep_lib; "
              "gep_lib.write_report = lambda *a, **k: 1 / 0; "
              f"sys.argv = ['gep_analysis.py', *sys.argv[1:]]; runpy.run_path({str(ROOT / 'bin' / 'gep_analysis.py')!r}, run_name='__main__')")
    out = inputs / 'broken'
    done = subprocess.run([sys.executable, '-c', script, '--adata', inputs / 'adata.h5ad', '--run_dir', inputs / 'run',
                           '--run_name', 'r', '--k', '3', '--threshold', '2', '--gmt', inputs / 'sets.gmt',
                           '--collectri', inputs / 'net.parquet', '--progeny', inputs / 'progeny.parquet', '--out', out,
                           '--formats', 'png', '--dpi', '60',
                           '--no_elements', '--pval', '1.0'], capture_output=True, text=True)
    assert done.returncode == 0, done.stdout + done.stderr
    assert 'report.html could not be written' in done.stdout and 'ZeroDivisionError' in done.stderr
    assert (out / 'anndatas' / 'adata_cnmf_sample.h5ad').exists()


def test_a_failed_write_leaves_no_partial_report(tmp_path, monkeypatch):
    monkeypatch.setattr(report, 'build_payload', lambda adata, **k: {})
    monkeypatch.setattr(report, 'render', lambda *a: '\udcff')          # cannot be encoded: the write fails part way
    with pytest.raises(UnicodeEncodeError):
        report.write_report(tmp_path / 'report.html', None, title='t')
    assert list(tmp_path.iterdir()) == []


def test_labels_are_plain_text():
    assert report.clean_label('T cell: $Cd4^+$') == 'T cell: Cd4⁺'
    assert '<' not in report.clean_label('<script>')


def test_script_without_replicate_batch_or_celltype(inputs):
    figs, log = run_analysis(inputs, 'without', '--celltype_group', 'none')
    assert not (figs / 'superplots').exists() and 'SuperPlots skipped' in log
    assert (figs / 'gene_heatmap_by_age.png').exists()
    saved = ad.read_h5ad(inputs / 'without' / 'anndatas' / 'adata_cnmf_sample.h5ad')
    assert 'GEP_1' in saved.obs


# ---- cluster labels from a file (setting cluster_labels) ------------------------------------------------------------

def labels_adata():
    a = ad.AnnData(np.zeros((4, 2)))
    a.obs_names = ['c1', 'c2', 'c3', 'c4']
    a.obs['ctype'] = ['A', 'A', 'B', 'B']
    return a


def write_labels(tmp_path, text):
    f = tmp_path / 'labels.csv'
    f.write_text(text)
    return f


def test_cluster_labels_are_joined_by_barcode_in_numeric_order(tmp_path):
    a = labels_adata()
    f = write_labels(tmp_path, 'barcode,merged,state\nc4,10,x\nc3,2,y\nc2,2,x\nc1,0,y\nother,5,z\n')
    a.uns['merged_colors'] = ['#000000']
    assert io.add_cluster_labels(a, f) == ['merged', 'state']
    assert list(a.obs['merged']) == ['0', '2', '2', '10']
    assert list(a.obs['merged'].cat.categories) == ['0', '2', '10']        # numeric, not '0', '10', '2'
    assert a.obs['merged'].cat.categories.dtype == object                  # plain strings
    assert 'merged_colors' not in a.uns                                    # stale colours dropped


@pytest.mark.parametrize('text, message', [
    ('barcode,merged\nc1,0\nc2,0\nc3,1\n', 'have no label'),
    ('barcode,ctype\nc1,0\nc2,0\nc3,1\nc4,1\n', 'already in adata.obs'),
    ('barcode,merged\nc1,0\nc2,\nc3,1\nc4,1\n', 'empty label'),
    ('barcode,merged\nc1,0\nc1,0\nc2,0\nc3,1\nc4,1\n', 'more than once'),
    ('barcode\nc1\nc2\nc3\nc4\n', 'no label columns'),
    ('barcode,merged,merged\nc1,0,1\nc2,0,1\nc3,1,1\nc4,1,1\n', 'more than once'),
    ('barcode,barcode\nc1,0\nc2,0\nc3,1\nc4,1\n', 'more than once'),
    ('\nbarcode,merged,merged\nc1,0,1\nc2,0,1\nc3,1,1\nc4,1,1\n', 'more than once'),   # blank first line
    ('\ufeffbarcode,barcode\nc1,0\nc2,0\nc3,1\nc4,1\n', 'more than once'),              # byte-order mark
    ('barcode,\nc1,0\nc2,0\nc3,1\nc4,1\n', 'needs a name'),
    ('   \nbarcode,merged,merged\nc1,0,1\nc2,0,1\nc3,1,1\nc4,1,1\n', 'more than once'),   # spaces-only first line
    ('barcode,GEP_merged\nc1,0\nc2,0\nc3,1\nc4,1\n', 'start with GEP_'),
    ('barcode,merged\nc1,0\nc2,=1+1\nc3,1\nc4,1\n', 'must not start with'),           # spreadsheet formula
])
def test_cluster_labels_refuse_incomplete_or_clashing_files(tmp_path, text, message):
    with pytest.raises(ValueError, match=message):
        io.add_cluster_labels(labels_adata(), write_labels(tmp_path, text))


def test_cluster_labels_drop_surrounding_spaces(tmp_path):
    a = labels_adata()
    io.add_cluster_labels(a, write_labels(tmp_path, 'barcode, merged\nc1, 10\nc2, 2\nc3, 2\nc4, 0\n'))
    assert list(a.obs['merged'].cat.categories) == ['0', '2', '10']


def test_cluster_labels_need_unique_barcodes_in_the_adata(tmp_path):
    a = labels_adata()
    a.obs_names = ['c1', 'c1', 'c3', 'c4']
    with pytest.raises(ValueError, match='repeated cell barcodes'):
        io.add_cluster_labels(a, write_labels(tmp_path, 'barcode,merged\nc1,0\nc3,1\nc4,1\n'))


def test_cluster_labels_change_nothing_when_a_column_is_invalid(tmp_path):
    a = labels_adata()
    a.uns['merged_colors'] = ['#000000']
    with pytest.raises(ValueError, match='empty label'):
        io.add_cluster_labels(a, write_labels(tmp_path, 'barcode,merged,state\nc1,0,x\nc2,0,\nc3,1,y\nc4,1,y\n'))
    assert 'merged' not in a.obs and 'merged_colors' in a.uns


def test_cluster_labels_with_a_byte_order_mark(tmp_path):
    a = labels_adata()
    f = tmp_path / 'labels.csv'
    f.write_text('barcode,merged\nc1,0\nc2,0\nc3,1\nc4,1\n', encoding='utf-8-sig')
    assert io.add_cluster_labels(a, f) == ['merged']
    assert list(a.obs['merged']) == ['0', '0', '1', '1']


def test_script_cluster_labels_do_not_choose_the_default_celltype_split(inputs):
    # an imported `tissue` column would come before the adata's own `ctype` in the default order
    obs_names = ad.read_h5ad(inputs / 'adata.h5ad', backed='r').obs_names
    labels = pd.DataFrame({'merged': np.arange(len(obs_names)) % 3, 'tissue': np.where(np.arange(len(obs_names)) % 2, 'X', 'Y')},
                          index=pd.Index(obs_names, name='barcode'))
    labels.to_csv(inputs / 'labels.csv')
    _, log = run_analysis(inputs, 'labels_default', '--cluster_labels', inputs / 'labels.csv', '--clusters', 'merged')
    assert 'cell type split: ctype;' in log
    _, log = run_analysis(inputs, 'labels_chosen', '--cluster_labels', inputs / 'labels.csv', '--clusters', 'merged',
                          '--celltype_group', 'tissue')
    assert 'cell type split: tissue;' in log


def test_knee_takes_the_clusters_that_use_a_gep():
    from gep_lib.checks import knee_index
    assert knee_index([0.9, 0.1, 0.05, 0.02, 0.01]) == 1          # one cluster uses it
    assert knee_index([0.5, 0.5, 0.48, 0.02, 0.01]) == 3          # stays high, then falls: all three high ones
    assert knee_index([1, 1, 1, 0]) == 3
    assert knee_index([0.3, 0.3]) == 1 and knee_index([0.2, 0.2, 0.2]) == 1


def _cluster_tables(folder, final=('0', '0', '1', '1')):
    """Minimal clusters-stage tables for clusters 0 and 1 (4 nuclei), as clusters.py and clusters_edger.R write them."""
    sizes = pd.Series(final).value_counts()
    pd.DataFrame({'subset': 'all', 'starting cluster': ['0', '1', '2'], 'nuclei': [sizes['0'], sizes['1'] - 1, 1],
                  'rule 1 (neighbours, 0 genes)': ['kept', 'kept', 'merged into 1'],
                  'cluster after rule 1': ['0', '1', '1'], 'found in': [5, 4, 4],
                  'rule 3 (found in splits)': ['kept', 'kept', 'kept'], 'final cluster': ['0', '1', '1']}
                 ).to_csv(folder / 'lineage.csv', index=False)
    pd.DataFrame({'subset': 'all', 'cluster after rule 1': ['0', '1'], 'nuclei': [2, 2],
                  'median best Jaccard': [0.9, 0.8], 'found in': [5, 4], 'kept': [True, True],
                  'merged into': ['0', '1'], 'final cluster': ['0', '1']}
                 ).to_csv(folder / 'clusters_summary.csv', index=False)
    pd.DataFrame({'subset': 'all', 'group1': ['0'], 'group2': ['1'], 'replicates_shared': [2],
                  'test': ['across replicates'], 'up_in_group1': [1], 'up_in_group2': [1], 'total': [2]}
                 ).to_csv(folder / 'pair_summary.csv.gz', index=False)
    pd.DataFrame({'subset': 'all', 'group1': '0', 'group2': '1', 'test': 'across replicates', 'gene': ['g1', 'g2'],
                  'logFC': [2.0, -3.0], 'logCPM': [5.0, 6.0], 'F': 10.0, 'p': 1e-5, 'FDR': 1e-4, 'p_treat': 1e-4,
                  'FDR_treat': [0.01, 0.2]}).to_csv(folder / 'dge_pairs.csv.gz', index=False)
    pd.DataFrame({'subset': 'all', 'cluster': ['0', '1'], 'test': 'across replicates', 'gene': ['g1', 'g2'],
                  'logFC': [2.0, 3.0], 'logCPM': 5.0, 'F': 10.0, 'p': 1e-5, 'FDR': 1e-4, 'p_treat': 1e-4,
                  'FDR_treat': 0.01, 'unique': [True, False], 'min_logFC_vs_others': [2.0, None]}
                 ).to_csv(folder / 'dge_markers.csv.gz', index=False)
    pd.DataFrame({'0': [5.0, 1.0], '1': [1.0, 6.0]}, index=pd.Index(['g1', 'g2'], name='gene')
                 ).to_csv(folder / 'cluster_logcpm.csv.gz')
    pd.DataFrame({'subset': 'all', 'contrast': ['pair', 'vs rest'], 'group1': ['0', '0'], 'group2': ['1', 'rest'],
                  'set': ['SET A%GOBP%GO:0000001', 'SET B'], 'n_genes': [12, 15], 'direction': ['Up', 'Down'],
                  'p': [1e-4, 1e-3], 'FDR': [0.01, 0.02]}).to_csv(folder / 'camera_go.csv.gz', index=False)


def test_cluster_tab_reads_the_clusters_stage_tables(tmp_path):
    from gep_lib.checks import cluster_payload
    obs = pd.DataFrame({'cl': ['0', '0', '1', '1']}, index=['a', 'b', 'c', 'd'])
    logn = ad.AnnData(X=np.array([[1, 0], [1, 0], [0, 1], [0, 1]], dtype=np.float32), obs=obs,
                      var=pd.DataFrame(index=['g1', 'g2']))
    _cluster_tables(tmp_path)
    out = cluster_payload(tmp_path, logn, 'cl', str, {'splits': 5, 'fdr': 0.05, 'lfc': 1})
    assert out['lineage'][2][2] == '1' and out['lineage'][0][4] == 0.9        # merged by rule 1; Jaccard of its cluster
    assert out['de']['pairs'] == [['0', '1', 2, 1, 'across replicates', 2]]
    assert [out['de']['genes'][r[1]] for r in out['de']['rows']] == ['g1']    # FDR_treat < 0.05 only
    assert out['unique'] == {'0': ['g1'], '1': []} and out['closest']['1'] == [['0', 2]]
    assert out['dot']['genes'] == ['g1'] and out['dot']['pct'] == {'0': [100.0], '1': [0.0]}
    assert out['camera'][0][1] == 'Set A (0000001)' and out['camera_rest'][0][:2] == ['0', 'SET B']
    # tables of other clusters: no cluster tab
    other = logn.copy()
    other.obs['cl'] = ['0', '1', '1', '1']
    assert cluster_payload(tmp_path, other, 'cl', str) is None


@pytest.mark.parametrize('unpaired, no_shared', [([0, 2, 1, 1], [3, 0, 0, 1]), ([None] * 4, [None] * 4)])
def test_start_resolution_table_takes_its_columns_from_the_payload(tmp_path, unpaired, no_shared):
    """The two across-replicates counts are summed per resolution; without a replicate column they are empty in
    splits_summary.csv, so the table leaves them out (and the report has no note on them)."""
    import jinja2

    from gep_lib.checks import NO_SHARED, RESOLUTION_COLUMNS, UNPAIRED_ZERO, cluster_payload
    from gep_lib.report import TEMPLATES
    assert [c[0] for c in RESOLUTION_COLUMNS[-2:]] == [UNPAIRED_ZERO, NO_SHARED]
    obs = pd.DataFrame({'cl': ['0', '0', '1', '1']}, index=['a', 'b', 'c', 'd'])
    logn = ad.AnnData(X=np.ones((4, 2), dtype=np.float32), obs=obs, var=pd.DataFrame(index=['g1', 'g2']))
    _cluster_tables(tmp_path)
    pd.DataFrame({'subset': 'all', 'split': [0, 1, 0, 1], 'resolution': [0.6, 0.6, 0.8, 0.8], 'clusters': [4, 6, 7, 8],
                  'pairs tested': [3, 5, 6, 700], 'pairs merged': [0, 1, 2, 600], 'pairs not tested': [1, 2, 1, 1],
                  UNPAIRED_ZERO: unpaired, NO_SHARED: no_shared}).to_csv(tmp_path / 'splits_summary.csv', index=False)
    out = cluster_payload(tmp_path, logn, 'cl', str, {'splits': 2})
    labels = [c['label'] for c in out['resolution_columns']]
    if unpaired[0] is None:
        assert len(labels) == len(RESOLUTION_COLUMNS) - 2 and not out['unpaired']
        assert out['resolutions'] == [[0.6, 5.0, 8, 1, 3], [0.8, 7.5, 706, 602, 2]]
    else:
        assert labels[-2:] == [c[2] for c in RESOLUTION_COLUMNS[-2:]] and out['unpaired']
        assert out['resolutions'] == [[0.6, 5.0, 8, 1, 3, 2, 3], [0.8, 7.5, 706, 602, 2, 2, 1]]   # sums stay exact
    # the Methods note on across-replicates pairs points to the column only when the column is there
    env = jinja2.Environment(loader=jinja2.FileSystemLoader(TEMPLATES), autoescape=True)
    html = env.from_string("{% from '_shared.html.j2' import clusters_methods %}{{ clusters_methods(cc) }}"
                           ).render(cc=out)
    assert ('shared replicate: 0 genes' in html) == ('no shared replicate' in html) == out['unpaired']


@pytest.mark.parametrize('basis, text', [('pca', 'PCA cosine kNN graph of half A'),
                                         ('ms_spectral_scaffold', 'TopOMetry graph of half A'),
                                         (None, 'graph (setting clusters_basis) of half A')])
def test_cluster_methods_name_the_basis_only_when_it_is_known(tmp_path, basis, text):
    """The GEP report calls cluster_payload without the stage settings: its Methods must not guess the basis."""
    import jinja2

    from gep_lib.checks import cluster_payload
    from gep_lib.report import TEMPLATES
    obs = pd.DataFrame({'cl': ['0', '0', '1', '1']}, index=['a', 'b', 'c', 'd'])
    logn = ad.AnnData(X=np.array([[1, 0], [1, 0], [0, 1], [0, 1]], dtype=np.float32), obs=obs,
                      var=pd.DataFrame(index=['g1', 'g2']))
    _cluster_tables(tmp_path)
    cc = cluster_payload(tmp_path, logn, 'cl', str, None if basis is None else {'graph basis': basis})
    env = jinja2.Environment(loader=jinja2.FileSystemLoader(TEMPLATES), autoescape=True)
    html = env.from_string("{% from '_shared.html.j2' import clusters_methods %}{{ clusters_methods(cc) }}"
                           ).render(cc=cc)
    assert text in html


def test_clusters_report_helpers():
    import clusters as cs
    from gep_lib.clusters_page import cluster_names, plain, r_versions
    # h5ad gives numpy values back; the payload must be plain JSON
    rec = plain({'combine': {'split seeds': np.array([444, 445]), 'medoid split': np.int64(445),
                             'found': np.bool_(True)}})
    assert json.dumps(rec) == '{"combine": {"split seeds": [444, 445], "medoid split": 445, "found": true}}'
    obs = pd.DataFrame({'cl': ['0'] * 9 + ['1'], 'kind': ['tide pool'] * 6 + ['reef'] * 3 + ['kelp']})
    names = cs.describe(obs['cl'], obs, 'kind').to_dict()          # what clusters.py finish records
    assert cluster_names(obs, 'cl', names) == {'0': '0 · tide pool 67%; reef 33%', '1': '1 · kelp 100%'}
    assert cluster_names(obs, 'cl', None) == {'0': '0', '1': '1'}
    assert cs.describe(obs['cl'], obs, 'no such column').empty      # a reading aid: a warning, not an error
    assert r_versions('edgeR 4.8.2 limma 3.66.0 R version 4.5.3\ntest: x') == {'edgeR': '4.8.2', 'limma': '3.66.0'}
