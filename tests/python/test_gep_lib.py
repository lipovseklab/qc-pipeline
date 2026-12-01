"""Tests of bin/gep_lib and bin/gep_analysis.py: `pytest tests/python`.

Data: the public test set test/adata_test.h5ad (mouse lymph node, see test/README.md). Ages, replicates, clusters and
GEP usages are made up here, only to exercise the code.
"""
import base64
import gzip
import json
import subprocess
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
from gep_lib import blocks, dotplot, figures, report, style, superplot   # noqa: E402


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
    s = superplot.summarise(values, design, ['a'])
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
    assert figures.gene_age_means(values, design, ['a', 'b'])['a'] == pytest.approx(4.0)        # over replicates
    assert figures.gene_age_means(values, design.assign(replicate=''), ['a'])['a'] == pytest.approx((160 / 110 + 3.0) / 2)   # batch x pools its cells
    assert figures.gene_age_means(values, design.assign(replicate='', batch=''), ['a'])['a'] == pytest.approx(190 / 120)


def test_only_geps_used_by_some_cluster_count():
    obs = pd.DataFrame({'cl': ['0'] * 20 + ['1'] * 20, 'GEP_1': [0.5] * 20 + [0.0] * 20,
                        'GEP_2': [0.9] * 3 + [0.0] * 37}, index=[f'c{i}' for i in range(40)])
    use = figures.gep_use(ad.AnnData(np.zeros((40, 1)), obs=obs), 'cl', 0.1)
    assert list(use['used']) == [True, False]                    # a few high cells are not enough
    assert use.loc[1, 'cluster'] == '0' and use.loc[2, 'cells_above_cutoff'] == 3


def test_groups_below_min_cells_stay_in_the_figures(tmp_path):
    # cluster 'b' (the only one of cell type B) never reaches min_cells at any age
    obs = pd.DataFrame({'cl': ['a'] * 20 + ['b'] * 6, 'age': (['E14'] * 10 + ['P0'] * 10) + ['E14', 'P0'] * 3,
                        'ctype': ['A'] * 20 + ['B'] * 6, 'GEP_1': 0.5, 'GEP_2': 0.0}, index=[str(i) for i in range(26)])
    a = ad.AnnData(np.zeros((26, 1)), obs=obs)
    pal = {'age': {'E14': '#111111', 'P0': '#222222'}}
    _, by_cluster = figures.plot_usage_by_cluster_and_age(a, 'cl', 'age', pal, 0.1, tmp_path / 'c', ['png'], 10, 'ctype')
    assert list(by_cluster.index.get_level_values(0).unique()) == ['a', 'b']
    assert by_cluster.loc['b'].isna().all().all()
    _, by_age = figures.plot_usage_by_age(a, 'age', pal, 0.1, tmp_path / 'a', ['png'], 'ctype', 10)
    assert [i for i in by_age.index if i.startswith('B')] == ['B | E14', 'B | P0']
    # nothing at all reaches min_cells: still drawn, all grey
    figures.plot_usage_by_cluster_and_age(a, 'cl', 'age', pal, 0.1, tmp_path / 'c2', ['png'], 100, 'ctype')
    figures.plot_usage_by_age(a, 'age', pal, 0.1, tmp_path / 'a2', ['png'], 'ctype', 100)
    use = figures.gep_use(a, 'cl', 0.1, min_cells=100)
    assert list(use.index) == [1, 2] and not use['used'].any() and (use['cluster'] == '').all()


def test_cells_without_a_cell_type_form_their_own_block(tmp_path):
    obs = pd.DataFrame({'cl': ['a'] * 20 + ['b'] * 20, 'age': ['E14', 'P0'] * 20,
                        'ctype': pd.Categorical(['A'] * 20 + [None] * 20), 'GEP_1': 0.5}, index=[str(i) for i in range(40)])
    a = ad.AnnData(np.zeros((40, 1)), obs=obs)
    pal = {'age': {'E14': '#111111', 'P0': '#222222'}}
    assert blocks.block_order(a, 'ctype') == ['A', 'unassigned']
    assert blocks.cluster_blocks(a, 'cl', 'ctype').to_dict() == {'a': 'A', 'b': 'unassigned'}
    _, by_age = figures.plot_usage_by_age(a, 'age', pal, 0.1, tmp_path / 'a', ['png'], 'ctype', 10)
    assert list(by_age.index) == ['A | E14', 'A | P0', 'unassigned | E14', 'unassigned | P0']
    _, by_cluster = figures.plot_usage_by_cluster_and_age(a, 'cl', 'age', pal, 0.1, tmp_path / 'c', ['png'], 10, 'ctype')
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
    usage.to_csv(run / 'r.usages.k_3.dt_2_0.consensus.refit.txt', sep='\t')
    usage.to_csv(run / 'r.usages.k_3.dt_2_0.consensus.txt', sep='\t')
    scores = pd.DataFrame(rng.normal(size=(3, a.n_vars)), index=[1, 2, 3], columns=a.var_names)
    scores.to_csv(run / 'r.gene_spectra_score.k_3.dt_2_0.txt', sep='\t')

    genes = list(a.var_names)
    with open(tmp / 'sets.gmt', 'w') as f:
        for i in range(8):
            f.write('\t'.join([f'SET {i}%GOBP%GO:000000{i}', 'x', *rng.choice(genes, 40, replace=False)]) + '\n')
    pd.DataFrame([(f'Tf{i}', g, 1.0) for i in range(5) for g in rng.choice(genes, 30, replace=False)],
                 columns=['source', 'target', 'weight']).to_parquet(tmp / 'net.parquet')
    return tmp


def run_analysis(tmp, out, *extra):
    cmd = [sys.executable, str(ROOT / 'bin' / 'gep_analysis.py'), '--adata', tmp / 'adata.h5ad', '--run_dir', tmp / 'run',
           '--run_name', 'r', '--k', '3', '--threshold', '2', '--gmt', tmp / 'sets.gmt', '--collectri', tmp / 'net.parquet',
           '--out', tmp / out, '--formats', 'png', '--dpi', '60', '--no_elements', '--pval', '1.0', *extra]
    done = subprocess.run([str(c) for c in cmd], capture_output=True, text=True)
    assert done.returncode == 0, done.stdout + done.stderr
    return tmp / out / 'figures', done.stdout


def test_script_with_replicates(inputs):
    figs, log = run_analysis(inputs, 'with', '--replicate', 'donor')
    assert (figs / 'superplots' / 'gep_01_usage.png').exists()
    assert not (figs / 'superplots' / 'gep_01_genes.png').exists()      # only with --superplot_genes
    assert (figs / 'gene_heatmap_by_age.png').exists()
    assert (figs / 'gep_usage_pct_by_cluster.png').exists()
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
    assert data['super'] and set(data['super']['data']) == {str(g) for g in data['shown']}
    assert data['dotplot'] is None or len(data['dotplot']['pct']) == len(data['dotplot']['rows'])
    assert all(f'id="panel-{tab}"' in html for tab in ('overview', 'projection', 'explore', 'geps', 'super', 'heatmaps',
                                                       'dotplot', 'methods'))


def test_report_can_be_switched_off_and_needs_no_replicate(inputs):
    figs, _ = run_analysis(inputs, 'noreport', '--no_report', '--celltype_group', 'none')
    assert not (figs.parent / 'report.html').exists()
    figs, _ = run_analysis(inputs, 'plainreport', '--celltype_group', 'none', '--batch', 'none')
    assert payload_of((figs.parent / 'report.html').read_text(encoding='utf-8'))['super'] is None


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
                           '--collectri', inputs / 'net.parquet', '--out', out, '--formats', 'png', '--dpi', '60',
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
