"""Tests of bin/reports (report pages, summaries, the membership rule, enrichment): `pytest tests/python`.

Data: made up here, only to exercise the code. The programmes stage's own steps: test_programmes.py.
"""
import json
import re
import os
import sys
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
import pytest
import scipy.sparse as sp
import yaml

from programme_rules import enrich, membership
from reports import blocks, report, style, summaries

ROOT = Path(__file__).resolve().parents[2]


def test_age_colours_unchanged():
    assert style.age_palette(['E14', 'P0', 'P4']) == {'E14': '#f77189', 'P0': '#50b131', 'P4': '#3ba3ec'}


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
    mean = summaries.mean_usage(a, 'cl')
    obs = a.obs
    assert mean.loc['a', 1] == pytest.approx(obs['GEP_1'][:40].mean()) == pytest.approx(0.5)
    assert mean.loc['b', 2] == pytest.approx(3 * 0.9 / 20)     # no cut-off: a few high cells count as their mean
    assert mean.loc['b'].tolist() == pytest.approx([0.0, 0.135, 0.865])
    pair = summaries.mean_usage(a, ['cl', 'age'])
    assert pair.loc[('a', 'P0'), 1] == pytest.approx(obs['GEP_1'][25:40].mean())
    assert np.allclose(pair.sum(axis=1), 1)                                # usages add up to 1 in every cell


def test_usage_tables_keep_every_gep_and_grey_small_groups():
    a = usage_adata()
    use = summaries.gep_use(a, 'cl', min_cells=20)
    assert list(use.index) == [1, 2, 3]
    assert use.loc[1, 'cluster'] == 'a' and use.loc[1, 'max_cluster_mean'] == pytest.approx(0.5)
    assert use.loc[2, 'mean_usage'] == pytest.approx(2.7 / 60)
    by_cluster = summaries.usage_by_cluster(a, 'cl', min_cells=20)
    assert sorted(by_cluster.columns) == [1, 2, 3]                         # GEP_2, barely used, is still a column
    assert by_cluster.loc['b', 2] == pytest.approx(3 * 0.9 / 20)
    grid = summaries.usage_by_cluster_and_order(a, 'cl', 'age', list(by_cluster.columns), min_cells=20)
    # rows are the cluster x order groups that have cells, grouped by cluster, the order values in order
    assert list(grid.index) == [('a', 'E14'), ('a', 'P0'), ('b', 'E14')]
    assert grid.loc[('a', 'E14'), 1] == pytest.approx(a.obs['GEP_1'][:25].mean())
    assert grid.loc[('a', 'P0')].isna().all()                               # 15 cells < 20: grey


def test_groups_below_min_cells_stay_in_the_tables():
    # cluster 'b' (the only one of group B) never reaches min_cells at any age
    obs = pd.DataFrame({'cl': ['a'] * 40 + ['b'] * 6, 'age': (['E14'] * 20 + ['P0'] * 20) + ['E14', 'P0'] * 3,
                        'kind': ['A'] * 40 + ['B'] * 6, 'GEP_1': 0.5, 'GEP_2': 0.5}, index=[str(i) for i in range(46)])
    a = ad.AnnData(np.zeros((46, 1)), obs=obs)
    grid = summaries.usage_by_cluster_and_order(a, 'cl', 'age', [1, 2], 'kind', 20)
    assert list(grid.index.get_level_values(0).unique()) == ['a', 'b'] and grid.loc['b'].isna().all().all()
    by_cluster = summaries.usage_by_cluster(a, 'cl', 'kind', 20)
    assert list(by_cluster.index) == ['a', 'b'] and by_cluster.loc['b'].isna().all()
    by_order = summaries.usage_by_order(a, 'age', [1, 2], 'kind', 20)
    assert [i for i in by_order.index if i.startswith('B')] == ['B | E14', 'B | P0']
    use = summaries.gep_use(a, 'cl', min_cells=100)
    assert list(use.index) == [1, 2] and (use['cluster'] == '').all()


def test_nuclei_without_a_group_form_their_own_block():
    obs = pd.DataFrame({'cl': ['a'] * 40 + ['b'] * 40, 'age': ['E14', 'P0'] * 40,
                        'kind': pd.Categorical(['A'] * 40 + [None] * 40), 'GEP_1': 0.5},
                       index=[str(i) for i in range(80)])
    a = ad.AnnData(np.zeros((80, 1)), obs=obs)
    assert blocks.block_order(a, 'kind') == ['A', 'unassigned']
    assert blocks.cluster_blocks(a, 'cl', 'kind').to_dict() == {'a': 'A', 'b': 'unassigned'}
    assert list(blocks.cluster_blocks(a, 'cl', None)) == ['', '']
    by_order = summaries.usage_by_order(a, 'age', [1], 'kind')
    assert list(by_order.index) == ['A | E14', 'A | P0', 'unassigned | E14', 'unassigned | P0']


def test_ages_keep_their_colour_in_a_subset():
    ages = pd.Categorical(['P4', 'P4'], categories=['E14', 'P0', 'P4'])
    a = ad.AnnData(np.zeros((2, 1)), obs=pd.DataFrame({'age': ages, 'cl': ['0', '1']}, index=['c1', 'c2']))
    palette = summaries.group_palettes(a, 'age', 'cl')['age']
    assert palette['P4'] == style.age_palette(['E14', 'P0', 'P4'])['P4']


# --- colour limit of gene maps ----------------------------------------------------------------------------------
def test_colour_limit_is_the_99th_percentile():
    values = np.arange(1, 1001, dtype=float)
    assert summaries.colour_limit(values) == pytest.approx(np.percentile(values, 99))


def test_colour_limit_of_a_rare_gene_uses_the_expressing_cells():
    # detected in 5 of 1000 cells (0.5%): the 99th percentile over all cells is 0
    values = np.zeros(1000)
    values[:5] = [1.0, 2.0, 3.0, 4.0, 5.0]
    assert np.percentile(values, 99) == 0
    assert summaries.colour_limit(values) == pytest.approx(np.percentile([1, 2, 3, 4, 5], 99))
    assert summaries.colour_limit(sp.csr_matrix(values[:, None])) == pytest.approx(np.percentile([1, 2, 3, 4, 5], 99))


def test_colour_limit_of_an_unexpressed_gene_is_none():
    assert summaries.colour_limit(np.zeros(50)) is None
    assert summaries.colour_limit(np.array([np.nan, np.nan])) is None


# --- the membership rule ---------------------------------------------------------------------------------------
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


def test_membership_rule_needs_five_groups():
    logn, usage, scores, labels = membership_example()
    few = labels.where(labels.isin(['0', '1', '2', '3']))                   # four groups
    table = membership.gep_membership(logn, usage, scores, few, top=5)
    up = table.set_index(['gep', 'gene']).loc[(1, 'Up')]
    assert up['r2'] == pytest.approx(1) and not up['kept'] and (table['n_groups'] == 4).all()
    assert not table['kept'].any()


def test_membership_groups_count_only_cells_with_usages():
    logn, usage, scores, labels = membership_example()
    usage = usage.copy()
    usage.iloc[:15] = np.nan                    # group '0' keeps 15 cells with usages (< 20)
    table = membership.gep_membership(logn, usage, scores, labels, top=5, min_cells=20)
    assert (table['n_groups'] == 5).all()


# --- enrichment ------------------------------------------------------------------------------------------------
def test_enrichment_tables_keep_every_term(monkeypatch):
    import decoupler as dc
    est = pd.DataFrame([[3.0, -4.0, 1.0]], index=['GEP_1'], columns=['up', 'down', 'weak'])
    pvals = pd.DataFrame([[0.001, 0.002, 0.5]], index=['GEP_1'], columns=['up', 'down', 'weak'])
    monkeypatch.setattr(dc.mt, 'ulm', lambda mat, net, **_: (est, pvals))
    table = enrich.run_ulm(pd.DataFrame({'GEP_1': [1.0]}, index=['g']), None, 0.05)
    assert list(table['geneset']) == ['up', 'weak', 'down']                  # every term, by score
    assert list(table['significant']) == [True, False, True]
    assert table['padj'].tolist() == pytest.approx([0.001, 0.5, 0.002])      # decoupler's values, not adjusted again
    assert 'pval' not in table


def test_decoupler_returns_adjusted_p_values():
    """decoupler 2.3 adjusts the ULM p-values (Benjamini-Hochberg within each case), so enrich.ulm uses them as they
    are. The raw p-value of ULM: two-sided t test of the score, n genes - 2 degrees of freedom."""
    from scipy.stats import t as t_dist
    rng = np.random.default_rng(0)
    genes = [f'g{i}' for i in range(200)]
    mat = pd.DataFrame(rng.normal(size=(2, 200)), index=['GEP_1', 'GEP_2'], columns=genes)
    mat.iloc[0, :20] += 2                     # GEP_1: one strong set; GEP_2: noise, so a matrix-wide BH would differ
    net = pd.DataFrame([(f's{j}', g, 1.0) for j in range(4) for g in genes[j * 15:(j + 1) * 15 + 5]],
                       columns=['source', 'target', 'weight'])
    table = enrich.ulm(mat, net)
    for _, case in table.groupby('case'):
        raw = 2 * t_dist.sf(np.abs(case['score'].to_numpy()), 200 - 2)
        order = np.argsort(raw)
        bh = np.minimum.accumulate((raw[order] * len(raw) / np.arange(1, len(raw) + 1))[::-1])[::-1].clip(max=1)
        assert case['padj'].to_numpy()[order] == pytest.approx(bh, rel=1e-5)


def test_excel_keeps_names_as_text(tmp_path):
    from openpyxl import load_workbook
    from core import excel
    table = pd.DataFrame({'geneset': ['=1+1', '@SUM(A1)'], 'score': [1.0, 2.0]})
    excel.write_sheets(tmp_path / 'x.xlsx', {'GEP 1': [table, table]}, {'name': '=test'})
    book = load_workbook(tmp_path / 'x.xlsx')
    rows = list(book['GEP 1'].iter_rows(min_row=2))
    cells = [row[0] for row in rows] + [row[3] for row in rows]
    assert [c.value for c in cells] == ['=1+1', '@SUM(A1)'] * 2 and all(c.data_type == 's' for c in cells)
    assert book['info']['B2'].value == '=test' and book['info']['B2'].data_type == 's'


@pytest.mark.parametrize('species', ['mouse', 'human'])
def test_fetch_takes_file_names_from_the_species_file(species, tmp_path, monkeypatch, caplog):
    """fetch_resources.py writes the files the species file names (the names the pipeline looks for), with decoupler's
    organism set to the species, and logs the ligand-receptor build command for the same species."""
    import types
    import fetch_resources
    spec = yaml.safe_load((ROOT / 'assets' / 'species' / f'{species}.yaml').read_text())['resources']
    assert spec['go_gmt_url'].rsplit('/', 1)[1] == spec['go_gmt']          # the GMT URL and its file name agree
    asked = []

    class Net:
        def to_parquet(self, path):
            Path(path).write_text('net')

    def op(name):
        return lambda organism, **kw: asked.append((name, organism)) or Net()
    monkeypatch.setitem(sys.modules, 'decoupler', types.SimpleNamespace(
        op=types.SimpleNamespace(collectri=op('collectri'), progeny=op('progeny'))))
    monkeypatch.setattr(fetch_resources.urllib.request, 'urlretrieve',
                        lambda url, path: asked.append(('gmt', url)) or Path(path).write_text('gmt'))
    monkeypatch.setattr(sys, 'argv', ['fetch_resources.py', '--species', species, '--outdir', str(tmp_path)])
    with caplog.at_level('INFO'):
        fetch_resources.main()
    files = [spec['go_gmt'], spec['progeny'], spec['collectri']]
    assert sorted(f.name for f in tmp_path.iterdir()) == sorted(files + [f'{f}.json' for f in files])   # + records
    assert ('collectri', species) in asked and ('progeny', species) in asked and ('gmt', spec['go_gmt_url']) in asked
    assert f'--species {species} --out {tmp_path / spec["liana"]}' in caplog.text


def test_write_atomically(tmp_path):
    """core.files.write_atomically (fetch_resources.py, build_liana_resource.py): all or nothing, readable by others."""
    from core.files import write_atomically
    target = tmp_path / 'r.parquet'

    def broken(tmp):
        Path(tmp).write_text('partial')
        raise OSError('connection lost')

    with pytest.raises(OSError):
        write_atomically(target, broken)
    assert list(tmp_path.iterdir()) == []                 # no partial file left that looks ready
    write_atomically(target, lambda tmp: Path(tmp).write_text('done'))
    assert target.read_text() == 'done' and list(tmp_path.iterdir()) == [target]
    umask = os.umask(0)
    os.umask(umask)
    assert (target.stat().st_mode & 0o777) == (0o666 & ~umask)   # readable like a normal file, not owner-only


# --- report pages ----------------------------------------------------------------------------------------------
def test_obs_columns_are_grouped_and_typed():
    n = 300
    obs = pd.DataFrame({'age_pretty': ['a', 'b'] * 150, 'mouse': ['m1', 'm2', 'm3'] * 100,
                        'topo_clusters_res1': np.arange(n) % 4, 'ctype': ['x', 'y'] * 150,
                        'GEP_10': np.linspace(0, 1, n), 'GEP_2': np.linspace(0, 1, n), 'GEP_sub_a_1': np.zeros(n),
                        'pct_counts_mito': np.linspace(0, 5, n), 'phase': ['G1', 'S'] * 150,
                        'bc1_well': ['A1', 'B1'] * 150,
                        'same': ['k'] * n, 'cell_id': [f'c{i}' for i in range(n)]})
    kept, left_out = report.classify_obs(obs, ('age_pretty', 'mouse'))
    assert kept['mouse'] == ('Design', 'cat') and kept['topo_clusters_res1'] == ('Clusterings', 'cat')
    assert kept['ctype'][0] == 'Cell identity' and kept['pct_counts_mito'] == ('QC metrics', 'num')
    assert kept['phase'][0] == 'Cell cycle' and kept['bc1_well'][0] == 'Technical'
    assert [c for c in kept if c.startswith('GEP')] == ['GEP_sub_a_1', 'GEP_2', 'GEP_10']   # a subset's too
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


def test_labels_are_plain_text():
    assert report.clean_label('T cell: $Cd4^+$') == 'T cell: Cd4⁺'
    assert '<' not in report.clean_label('<script>')


def test_knee_takes_the_clusters_that_use_a_gep():
    from programme_rules.identity import knee_index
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


def test_cluster_tab_lists_pairs_sharing_no_replicate_as_not_tested(tmp_path):
    """A pair of the pair summary with the label 'sharing no replicate (cannot be tested)' and NA counts is not a
    contrast of the report: it is listed under not_tested for both clusters, and the Methods say why."""
    import jinja2

    from reports.clusters_tables import TESTS, cluster_payload
    from reports.report import TEMPLATES
    obs = pd.DataFrame({'cl': ['0', '0', '1', '1', '2', '2']}, index=list('abcdef'))
    logn = ad.AnnData(X=np.ones((6, 2), dtype=np.float32), obs=obs, var=pd.DataFrame(index=['g1', 'g2']))
    _cluster_tables(tmp_path)
    (tmp_path / 'lineage.csv').unlink()                 # its sizes are for clusters 0 and 1 only
    ps = pd.read_csv(tmp_path / 'pair_summary.csv.gz', dtype=str)
    extra = pd.DataFrame({'subset': 'all', 'group1': ['0', '1'], 'group2': ['2', '2'], 'replicates_shared': ['0', '0'],
                          'test': TESTS['none']})
    pd.concat([ps, extra]).to_csv(tmp_path / 'pair_summary.csv.gz', index=False)       # NA counts
    out = cluster_payload(tmp_path, logn, 'cl', str, {'splits': 5, 'fdr': 0.05, 'lfc': 1})
    assert out['de']['pairs'] == [['0', '1', 2, 1, 'across replicates', 2]]
    assert out['not_tested'] == {'0': ['2'], '1': ['2'], '2': ['0', '1']}
    assert out['closest']['2'] == [] and TESTS['none'] not in out['tests']
    env = jinja2.Environment(loader=jinja2.FileSystemLoader(TEMPLATES), autoescape=True)
    html = env.from_string("{% from '_shared.html.j2' import clusters_methods %}{{ clusters_methods(cc) }}"
                           ).render(cc=out)
    assert 'except pairs that share no replicate' in html


def test_cluster_tab_reads_the_clusters_stage_tables(tmp_path):
    from reports.clusters_tables import cluster_payload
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

    from reports.clusters_tables import NO_SHARED, RESOLUTION_COLUMNS, UNPAIRED_ZERO, cluster_payload
    from reports.report import TEMPLATES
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
    assert ('shared replicate: 0 genes' in html) == bool(out['unpaired'])


@pytest.mark.parametrize('basis, text', [('pca', 'PCA cosine kNN graph of half A'),
                                         ('ms_spectral_scaffold', 'TopOMetry graph of half A'),
                                         (None, 'graph (setting clusters_basis) of half A')])
def test_cluster_methods_name_the_basis_only_when_it_is_known(tmp_path, basis, text):
    """The GEP report calls cluster_payload without the stage settings: its Methods must not guess the basis."""
    import jinja2

    from reports.clusters_tables import cluster_payload
    from reports.report import TEMPLATES
    obs = pd.DataFrame({'cl': ['0', '0', '1', '1']}, index=['a', 'b', 'c', 'd'])
    logn = ad.AnnData(X=np.array([[1, 0], [1, 0], [0, 1], [0, 1]], dtype=np.float32), obs=obs,
                      var=pd.DataFrame(index=['g1', 'g2']))
    _cluster_tables(tmp_path)
    cc = cluster_payload(tmp_path, logn, 'cl', str, None if basis is None else {'graph basis': basis})
    env = jinja2.Environment(loader=jinja2.FileSystemLoader(TEMPLATES), autoescape=True)
    html = env.from_string("{% from '_shared.html.j2' import clusters_methods %}{{ clusters_methods(cc) }}"
                           ).render(cc=cc)
    assert text in html


def test_cluster_methods_name_the_neighbour_rule_gene_filters_and_go_set_size(tmp_path):
    """From the record: the neighbour rule (clusters_min_share), the half-A gene filter, the edgeR expression filter
    and the camera set size. A record without them (an older run) leaves them out, with no empty values."""
    import jinja2

    from reports.clusters_tables import cluster_payload
    from reports.report import TEMPLATES
    obs = pd.DataFrame({'cl': ['0', '0', '1', '1']}, index=['a', 'b', 'c', 'd'])
    logn = ad.AnnData(X=np.array([[1, 0], [1, 0], [0, 1], [0, 1]], dtype=np.float32), obs=obs,
                      var=pd.DataFrame(index=['g1', 'g2']))
    _cluster_tables(tmp_path)
    env = jinja2.Environment(loader=jinja2.FileSystemLoader(TEMPLATES), autoescape=True)
    macro = env.from_string("{% from '_shared.html.j2' import clusters_methods %}{{ clusters_methods(cc) }}")
    meta = {'min share': 0.02, 'split check': {'half A min nuclei per gene': 3},
            'dge settings': {'camera set size': [15, 500], 'expression filter': 'filterByExpr, edgeR defaults'}}
    html = macro.render(cc=cluster_payload(tmp_path, logn, 'cl', str, meta))
    assert 'genes in fewer than 3 nuclei of half A are left out' in html
    assert "more than 2% of either one's half-A graph weight goes to the other (clusters_min_share)" in html
    assert 'Genes tested: filterByExpr, edgeR defaults.' in html
    assert 'GO biological process sets of 15–500 tested genes' in html
    html = macro.render(cc=cluster_payload(tmp_path, logn, 'cl', str, {}))
    assert 'half A are left out' not in html and 'clusters_min_share' not in html
    assert 'Genes tested' not in html and 'tested genes, for each pair' not in html


@pytest.mark.parametrize('test, pairs, fires', [
    ('nucleus-level', [], 'No replicate column'),
    ('pseudobulk', [['0', '1', 5, 2, 'across replicates', 1], ['0', '2', 5, 2, 'across replicates', 0],
                    ['1', '2', 5, 2, 'paired', 4]], '2 of 3 cluster pairs share fewer than 3 pools'),
    ('pseudobulk', [['0', '1', 5, 2, 'across replicates', 1], ['0', '2', 5, 2, 'paired', 3],
                    ['1', '2', 5, 2, 'paired', 4]], None)])
def test_replication_warning_fires_without_replicates_or_when_most_pairs_are_across(test, pairs, fires):
    """The warning at the top of the cluster tabs: no replicate column, or more than half of the tested pairs across
    replicates (as when the replicate is almost the same as age). One across pair of three: no warning."""
    from reports.clusters_tables import replication_warning
    w = replication_warning({'meta': {'test': test, 'replicate': 'pool', 'min replicates': 3}, 'de': {'pairs': pairs}})
    assert (w is None) if fires is None else fires in w


def test_cluster_tabs_show_the_replication_warning_and_methods_the_split_check(tmp_path):
    """Most pairs across replicates: the warning is on the Split process and both DE sub-tabs. The Methods tab
    gives theta per split in plain words and names a dispersion group that looks too coarse."""
    import jinja2

    from reports.clusters_tables import cluster_payload
    from reports.report import TEMPLATES
    obs = pd.DataFrame({'cl': ['0', '0', '1', '1']}, index=['a', 'b', 'c', 'd'])
    logn = ad.AnnData(X=np.array([[1, 0], [1, 0], [0, 1], [0, 1]], dtype=np.float32), obs=obs,
                      var=pd.DataFrame(index=['g1', 'g2']))
    _cluster_tables(tmp_path)
    check = {'splits checked': 2, 'poisson-like genes': 0.12, 'median theta': 2.1, 'groups checked': 3,
             'coarse share': 0.05, 'coarse groups': ['2'], 'coarse negative share': [0.31], 'coarse splits': [2]}
    cc = cluster_payload(tmp_path, logn, 'cl', str, {'replicate': 'pool', 'test': 'pseudobulk', 'split check': check,
                                                    'dispersion': {'source': 'Leiden', 'resolution': 0.4, 'groups': 4}})
    assert 'cluster and pool are confounded' in cc['replication']                    # its one pair is across
    env = jinja2.Environment(loader=jinja2.FileSystemLoader(TEMPLATES), autoescape=True)
    panel = env.from_string("{% from '_shared.html.j2' import clusters_panel %}{{ clusters_panel(cc, p) }}"
                            ).render(cc=cc, p={'cluster_column': 'cl'})
    assert panel.count('cluster and pool are confounded') == 3
    html = env.from_string("{% from '_shared.html.j2' import clusters_methods %}{{ clusters_methods(cc) }}"
                           ).render(cc=cc)
    assert 'lower = more variable than Poisson' in html
    assert 'theta infinite): 12.0%' in html and 'Median theta of the other genes: 2.1' in html
    assert 'look too coarse: 2 (31% of genes, 2 of 2 splits)' in html
    # checked of total, and why the rest were skipped
    assert ('3 of 4 dispersion groups checked in at least one split. 1 not checked: too few nuclei (each needs 20 in'
            ' a half-A cluster × pool) or no gene in 10% of them.') in html
    methods = env.from_string("{% from '_shared.html.j2' import clusters_methods %}{{ clusters_methods(cc) }}")
    check.update({'coarse groups': [], 'coarse negative share': [], 'coarse splits': []})
    assert 'No dispersion group is flagged in half or more of the 2 splits.' in methods.render(cc=cc)
    check.update({'groups checked': 0, 'min nuclei': 20})
    html = methods.render(cc=cc)
    assert '0 of 4 dispersion groups checked in at least one split. 4 not checked: too few nuclei' in html
    assert 'No dispersion group is flagged' not in html
    del cc['meta']['dispersion']                                        # an older record: no group count
    assert 'No dispersion group checked: too few nuclei (each needs 20' in methods.render(cc=cc)
    # all genes Poisson-like: no median theta; the payload still serialises (the report writes JSON without NaN)
    del check['median theta']
    assert 'Median theta' not in methods.render(cc=cc)
    json.dumps(cc, allow_nan=False)


def test_provenance_shows_the_report_command_and_points_to_the_pipeline_record():
    """The pipeline gives no --command, so Provenance shows the report's own command, labelled as such, and points to
    pipeline_info/provenance.json; a pipeline command shows only when one is given."""
    import jinja2

    from reports.report import TEMPLATES
    env = jinja2.Environment(loader=jinja2.FileSystemLoader(TEMPLATES), autoescape=True)
    tpl = env.from_string("{% from '_shared.html.j2' import provenance %}{{ provenance(r, 'today') }}")
    record = {'command': 'qc_report.py --adata x.h5ad', 'pipeline_command': '', 'settings': {}, 'versions': {},
              'inputs': {}}
    html = tpl.render(r=record)
    assert '<h3>Report command</h3>' in html and 'qc_report.py --adata x.h5ad' in html
    assert 'pipeline_info/provenance.json' in html and 'Pipeline command' not in html
    assert 'Pipeline command' in tpl.render(r={**record, 'pipeline_command': 'nextflow run lipovseklab/scstages'})


def test_clusters_report_helpers():
    import clusters as cs
    from reports.clusters_page import cluster_names, plain, r_versions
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
    # only the first line: a later setting line that names edgeR is not a version
    assert r_versions('edgeR 4.8.2 limma 3.66.0\nsetting expression filter: filterByExpr, edgeR defaults') == {
        'edgeR': '4.8.2', 'limma': '3.66.0'}


# packaging and runtime: cited in CITATIONS.md, never in a report (Apptainer, Bioconda, conda-forge)
NOT_IN_REPORTS = {'10.1371/journal.pone.0177459', '10.1038/s41592-018-0046-7', '10.5281/zenodo.4774216'}


def test_every_reference_has_a_doi_and_citations_md_agrees():
    """Every entry of the reports' References has a DOI (a web address for the URL_ONLY entries), and CITATIONS.md
    lists the same DOIs and addresses (one list of the references, checked here, so the two cannot drift)."""
    from reports.references import REFERENCES, URL_ONLY
    doi = re.compile(r'^10\.\d{4,9}/\S+$')
    code = set()
    text = (ROOT / 'CITATIONS.md').read_text()
    for name, (ref, dois) in REFERENCES.items():
        assert ref and dois, f'{name}: no reference or DOI'
        if name in URL_ONLY:
            assert dois.startswith('https://') and f']({dois})' in text, f'{name}: {dois!r} not in CITATIONS.md'
            continue
        for d in dois.split(';'):
            assert doi.match(d.strip()), f'{name}: {d!r} is not a DOI'
            code.add(d.strip())
    listed = set(re.findall(r'doi\.org/(10\.[^)\s]+)\)', text))
    assert code - listed == set(), 'in bin/reports/references.py, not in CITATIONS.md'
    assert listed - code - NOT_IN_REPORTS == set(), 'in CITATIONS.md, not in bin/reports/references.py'


def _cited_items(text: str) -> list:
    """The bullets, table rows and quotes of a Markdown page, each joined with its continuation lines."""
    out, cur = [], None
    for line in text.splitlines():
        if re.match(r'^\s*(- |\* |\||> )', line) or not line.strip():
            if cur:
                out.append(cur)
            cur = line if line.strip() else None
        elif cur is not None:
            cur += ' ' + line.strip()
    return out + ([cur] if cur else [])


def test_the_docs_cite_each_reference_with_its_year():
    """Where CITATIONS.md, README.md or a docs page cites a DOI of the reports' References, it gives the same year as
    bin/reports/references.py (one DOI per entry; entries with more than one DOI are left out)."""
    from reports.references import REFERENCES
    pages = [ROOT / 'CITATIONS.md', ROOT / 'README.md', *sorted((ROOT / 'docs').rglob('*.md'))]
    items = {page: _cited_items(page.read_text()) for page in pages}
    checked, wrong = 0, []
    for name, (ref, dois) in REFERENCES.items():
        years = re.findall(r'\((\d{4})\)', ref)
        if ';' in dois or not years:
            continue
        for page, page_items in items.items():
            for item in page_items:
                cited = re.findall(r'\((\d{4})\)', item) if dois in item else []
                checked += bool(cited)
                if cited and years[-1] not in cited:
                    wrong.append(f'{page.relative_to(ROOT)}: {name} cited as {cited}, not ({years[-1]})')
    assert checked > 0, 'no citation with a year found: the check found nothing to compare'
    assert wrong == []


def test_every_report_cites_its_colours_with_a_link():
    """plotting() adds the UCL colour palette to every report; its web address is a plain link, not a doi: link."""
    import jinja2

    from reports.references import cite, plotting
    from reports.report import TEMPLATES
    rows = cite(plotting())
    ucl = next(r for r in rows if r[0] == 'UCL colour palette')
    assert ucl[1:3] == ['–', 'used']
    env = jinja2.Environment(loader=jinja2.FileSystemLoader(TEMPLATES), autoescape=True)
    html = env.from_string("{% from '_shared.html.j2' import ref_table %}{{ ref_table(rows) }}").render(rows=rows)
    assert f'<a href="{ucl[4]}"' in html and 'doi.org/https' not in html and 'doi:https' not in html
    assert 'href="https://doi.org/10.1109/MCSE.2007.55"' in html


def test_cite_versions_by_role():
    """A tool that ran without a recorded version says so; emulated methods and resource data show a dash; a method
    inside another tool shows that tool's version."""
    from reports.references import cite, inside
    rows = {r[0]: r[1] for r in cite({'edgeR': (None, 'used'), 'Kneedle': (None, 'emulated'),
                                      'PROGENy': (None, 'data'), 'TREAT': (inside('edgeR', '4.8.2'), 'used')})}
    assert rows == {'edgeR': 'not recorded', 'Kneedle': '–', 'PROGENy': '–', 'TREAT': 'in edgeR 4.8.2'}


def test_communication_references_cite_every_rank_aggregate_method():
    """The communication report cites the five methods LIANA+ rank_aggregate runs, log2FC included."""
    import communication_report
    names = [r[0] for r in communication_report.references({'versions': {'liana': '1.6.1'}})]
    for method in ('CellPhoneDB', 'Connectome', 'log2FC (LIANA)', 'NATMI', 'SingleCellSignalR',
                   'robust rank aggregation'):
        assert method in names


def test_clusters_references_cite_pacmap_only_when_a_pacmap_map_is_shown():
    """The clusters report cites PaCMAP when its TopOMetry tab shows a PaCMAP map, not for a MAP-only run (the pacmap
    version is recorded on every run, so it cannot decide)."""
    from reports import clusters_page
    versions = {'pacmap': '0.9.1'}

    def cited(maps):
        payload = {'topometry': {'maps': [{'name': m} for m in maps], 'projection': maps[0] if maps else None}}
        return [r[0] for r in clusters_page.references(payload, versions)]
    assert 'PaCMAP' in cited(['msTopoMAP', 'msTopoPaCMAP'])
    assert 'PaCMAP' not in cited(['msTopoMAP'])
    assert 'PaCMAP' not in [r[0] for r in clusters_page.references({}, versions)]


def test_provenance_inputs_give_the_file_date(tmp_path):
    """An input row names the file and the date it was last changed, through a link as in a pipeline task; a file
    that is not there says so."""
    import os
    import time

    from reports.report import input_file
    target = tmp_path / 'written_by_the_stage.h5ad'
    target.write_text('x')
    os.utime(target, (0, time.mktime((2026, 12, 14, 20, 57, 0, 0, 0, -1))))
    (tmp_path / 'adata.h5ad').symlink_to(target)
    assert input_file(tmp_path / 'adata.h5ad', nuclei=3) == {'path': 'adata.h5ad', 'modified': '2026-12-14 20:57',
                                                             'nuclei': 3}
    assert input_file(tmp_path / 'missing.csv')['modified'] == 'not found'
    # a folder (staged as a link): its newest file, not the time it was staged; an empty folder says 'folder'
    real = tmp_path / 'h5_real'
    real.mkdir()
    (real / 'cellbender_b1.h5').symlink_to(target)
    (tmp_path / 'h5').symlink_to(real)
    assert input_file(tmp_path / 'h5')['modified'] == '2026-12-14 20:57'
    (tmp_path / 'empty').mkdir()
    assert input_file(tmp_path / 'empty')['modified'] == 'folder'


def test_projection_maps_each_column_once_and_the_maps_fact_only_for_a_sample():
    """Projection: cluster, replicate and sample maps, each once (sample can be the replicate), only kept columns.
    'Nuclei in the maps' is a key number only when the maps hold a sample of the nuclei."""
    from reports import clusters_page
    kept = {'cluster': ('Clusterings', 'cat'), 'pool': ('Design', 'cat')}
    assert clusters_page.projection_columns(kept, 'cluster', 'pool', 'pool') == ['cluster', 'pool']
    assert clusters_page.projection_columns(kept, 'cluster', '', 'sample') == ['cluster']
    assert clusters_page.maps_fact(100, range(100)) == []
    assert clusters_page.maps_fact(100, range(30)) == [['Nuclei in the maps (a sample)', '30']]


def test_usage_by_cluster_gives_the_row_tree_of_its_row_order():
    """The heatmap's row dendrogram: scipy's links in table row positions, leaves in the table's row order."""
    obs = pd.DataFrame({'cl': np.repeat(['a', 'b', 'c', 'd'], 25)}, index=[f'c{i}' for i in range(100)])
    obs['GEP_1'] = np.repeat([0.9, 0.1, 0.8, 0.2], 25)
    obs['GEP_2'] = 1 - obs['GEP_1']
    a = ad.AnnData(np.zeros((100, 1)), obs=obs)
    table, links = summaries.usage_by_cluster(a, 'cl', min_cells=20, tree=True)
    assert table.equals(summaries.usage_by_cluster(a, 'cl', min_cells=20))
    assert len(links) == 3                                              # 4 leaves, 3 links
    leaves = sorted({x for xs, hs in links for x, h in zip(xs, hs, strict=True) if h == 0})
    assert leaves == [0, 1, 2, 3]                                       # each leaf is a table row
    pairs = [{table.index[int(xs[0])], table.index[int(xs[3])]} for xs, hs in links if hs[0] == hs[3] == 0]
    assert {'a', 'c'} in pairs and {'b', 'd'} in pairs                  # similar clusters join first


def test_explorer_maps_take_the_programme_genes_with_the_highest_rho():
    from reports import programmes_page
    p = pd.DataFrame({'gep': [1, 1, 1, 1, 1, 2], 'gene': ['g1', 'g2', 'g3', 'g4', 'g2', 'g5'],
                      'cluster': ['0', '0', '0', '0', '1', '0'], 'rho': [0.3, 0.2, 0.5, 0.9, 0.7, 0.4],
                      'programme': [True, True, True, False, True, True]})
    got = programmes_page.programme_map_genes(p, ['g1', 'g2', 'g3', 'g4'], n=2)
    assert got == {1: ['g2', 'g3']}      # g2's best cluster counts; g4 is not a programme gene; g5 is not in the data


def test_too_few_replicates_in_a_scope_is_warned():
    """One pool in a scope: pseudobulk has one sample per cluster, so nothing is tested. The report says so."""
    from reports.clusters_tables import replication_warning
    cc = {'meta': {'replicate': 'pool', 'min replicates': 3}, 'replicates': 1, 'de': {'pairs': []}}
    w = replication_warning(cc)
    assert w.startswith('Too few pools: this scope has 1') and 'no cluster DGEs' in w
    assert 'The merge rule merged no pair.' in w and 'Cluster selection still applies.' in w
    assert replication_warning({**cc, 'replicates': 3}) is None


def test_eigen_payload_from_the_record_and_none_for_an_older_record():
    import json

    from reports import qc_page
    rec = json.dumps({'_settings': {'current_eigenbasis': 'msDM with bw_adaptive', 'base_knn': 30},
                      'msDM with bw_adaptive': {'eigenvalues': [1.0, 0.8, 0.5]}})
    assert qc_page.eigen(rec) == {'eigen': {'name': 'msDM with bw_adaptive', 'eigenvalues': [1.0, 0.8, 0.5], 'knn': 30}}
    assert qc_page.eigen(None) == {} and qc_page.eigen('{}') == {}


def test_usage_by_sample_in_order_value_order_with_the_order_colours():
    import anndata as ad

    from reports import programmes_page as pp
    n = 30
    obs = pd.DataFrame({'GEP_1': np.r_[np.full(n, 0.1), np.full(n, 0.5), np.full(n, 0.9), np.full(5, 1.0)],
                        'cluster': pd.Categorical(['a'] * (3 * n + 5)),
                        'order': pd.Categorical(['P4'] * n + ['E14'] * n + ['P4'] * n + ['P4'] * 5,
                                                categories=['E14', 'P4']),
                        'sample': pd.Categorical(['s2'] * n + ['s9'] * n + ['s1'] * n + ['s3'] * 5)})
    out = pp.usage_deciles(ad.AnnData(obs=obs), [1], None, min_cells=10, palette={'E14': '#112233', 'P4': '#445566'})
    assert out['colours'] == {'E14': '#112233', 'P4': '#445566'}
    s = out['samples']
    assert s['names'] == ['s9', 's1', 's2'] and s['order'] == ['E14', 'P4', 'P4']       # s3: too few nuclei
    assert [d[4] for d in s['data']['1']] == [0.5, 0.9, 0.1] and s['data']['1'][0][9] == n


def test_samples_in_samplesheet_order_sorted_by_order_value_first():
    import anndata as ad

    from reports import programmes_page as pp
    n = 20
    obs = pd.DataFrame({'GEP_1': np.r_[np.full(2 * n, 0.2), np.full(2 * n, 0.6)],
                        'cluster': pd.Categorical(['a', 'b'] * (2 * n)),
                        'order': pd.Categorical(['P4'] * n + ['E14'] * n + ['P4'] * (2 * n), categories=['E14', 'P4']),
                        'sample': pd.Categorical(['s1'] * n + ['s9'] * n + ['s2'] * (2 * n),
                                                 categories=['s9', 's2', 's1'])})   # the samplesheet's order
    view = pp._view(ad.AnnData(obs=obs.rename(columns={'GEP_1': 'u'})), ['u'], 'cluster', 'order', '', '', 'sample')
    assert list(view.obs['sample'].cat.categories) == ['s9', 's2', 's1']
    assert list(pp.sample_order(view.obs)) == ['s9', 's2', 's1']
    flat = view.obs.assign(order=pd.Categorical(['all nuclei'] * len(obs)))
    assert list(pp.sample_order(flat)) == ['s9', 's2', 's1']                       # no order column: the sheet alone
    ages = flat.assign(sample=pd.Categorical(flat['sample'].astype(str).map({'s9': 'P4', 's2': 'E14', 's1': 'P0'}),
                                             categories=['P4', 'E14', 'P0']))
    assert list(pp.sample_order(ages)) == ['P4', 'E14', 'P0']                      # not re-sorted as ages
    h = pp.heatmaps(view, None, {'E14': '#112233', 'P4': '#445566'}, min_cells=5)
    cs = h['cluster_sample']
    assert cs['rows'] == ['s9', 's2', 's1'] * 2 and cs['blocks'] == ['a'] * 3 + ['b'] * 3
    assert cs['colours'][:3] == ['#112233', '#445566', '#445566']
    assert {'by_cluster', 'by_order', 'cluster_order'} <= set(h)
    h = pp.heatmaps(ad.AnnData(obs=flat), None, {}, min_cells=5)
    assert set(h) == {'by_cluster', 'cluster_sample'} and h['cluster_sample']['colours'] is None
    assert 'cluster_sample' not in pp.heatmaps(ad.AnnData(obs=obs.drop(columns='sample')), None, {}, min_cells=5)


def test_colour_labels_never_share_a_label():
    import qc_report
    obs = pd.DataFrame(columns=['plate', 'batch (obs)', 'batch', 'sex'])
    labels = qc_report.colour_labels('plate', 'batch (obs)', 'batch,sex,missing', obs, ['QC cluster (res 0.4)'])
    assert labels == [('batch', 'plate'), ('batch (obs)', 'batch (obs)'), ('batch (obs) (obs)', 'batch'),
                      ('sex', 'sex')]


def test_anti_correlated_geps_inside_each_cluster():
    import anndata as ad

    from reports import programmes_page as pp
    rng = np.random.default_rng(0)
    a = rng.uniform(0, 1, 100)                  # in cluster x, GEPs 1 and 2 split the usage; GEP 3 is independent
    obs = pd.DataFrame({'GEP_1': np.r_[a, rng.uniform(0, 1, 100)], 'GEP_2': np.r_[1 - a, rng.uniform(0, 1, 100)],
                        'GEP_3': rng.uniform(0, 1, 200), 'cluster': pd.Categorical(['x'] * 100 + ['y'] * 100)})
    out = pp.anti_correlated(ad.AnnData(obs=obs), [1, 2, 3], min_cells=20)
    assert out['x'] == {'1': [[2, -1.0]], '2': [[1, -1.0]]}
    assert out['y'] == {}                       # tested, nothing anti-correlated there
    assert pp.anti_correlated(ad.AnnData(obs=obs), [1, 2, 3], min_cells=150) == {}      # clusters too small
    gaps = obs.copy()
    gaps.loc[gaps.index[:10], 'GEP_3'] = np.nan                     # nuclei without usage are left out, not the pair
    assert pp.anti_correlated(ad.AnnData(obs=gaps), [1, 2, 3], min_cells=20)['x'] == out['x']
    assert pp.anti_correlated(ad.AnnData(obs=gaps), [1, 2, 3], min_cells=95) == {'y': {}}   # x: 90 nuclei left
    assert pp.anti_correlated(ad.AnnData(obs=obs), [1, 2, 3], min_cells=20, anti_rho=1.0)['x'] == {}   # --anti-rho


def test_provenance_has_no_absolute_local_paths():
    from reports import report
    script = report.REPO / 'bin' / 'qc_report.py'
    rec = {'command': f'{script} --adata=/home/someone/run/work/ab/adata.h5ad --x 1/3',
           'pipeline_command': 'nextflow run x -params-file /data/me/run.yaml --outdir /data/me/out',
           'settings': {'labels': '/home/someone/input/labels.csv', 'k': 30, 'doi': 'https://doi.org/10.1/x'},
           'inputs': {'adata': {'path': 'adata.h5ad', 'modified': 'not found'}}}
    out = report.no_local_paths(rec)
    assert out['command'] == 'bin/qc_report.py --adata=adata.h5ad --x 1/3'
    assert out['pipeline_command'] == 'nextflow run x -params-file run.yaml --outdir out'
    assert out['settings'] == {'labels': 'labels.csv', 'k': 30, 'doi': 'https://doi.org/10.1/x'}
    assert out['inputs'] == rec['inputs'] and rec['settings']['labels'].startswith('/home')     # the input is kept
    cases = {'-B /home/u/data:/home/u/data': '-B data:data', 'PYTHONPATH=/a/b:/home/u/lib': 'PYTHONPATH=b:lib',
             'file:/home/u/x.csv': 'file:x.csv', "--out '/data/Shared Drive - Lab/run'": "--out 'run'",
             'see https://doi.org/10.1/x and file:///x': 'see https://doi.org/10.1/x and file:///x'}
    for text, want in cases.items():
        assert report.no_local_paths({'command': text})['command'] == want
    rel = report.no_local_paths({'settings': {'input': 'private/study/input.h5ad', 'ratio': '1/3', 'name': 'a b'}})
    assert rel['settings'] == {'input': 'input.h5ad', 'ratio': '1/3', 'name': 'a b'}       # relative path: file name
    script = str(report.REPO / 'bin' / 'qc_report.py')
    argv = [script, '--adata=/home/Research User/private/x.h5ad', '--tables', 'private/study/tables', '--top-n', '5',
            '--metrics={"reads":"r"}', '--doi=https://doi.org/10.1/x']
    assert report.safe_command(argv) == ("bin/qc_report.py --adata=x.h5ad --tables tables --top-n 5 "
                                         "'--metrics={\"reads\":\"r\"}' --doi=https://doi.org/10.1/x")
    assert report.safe_command(['x.py', '--out', '/home/Research User/r.html']) == 'x.py --out r.html'
    nested = report.no_local_paths({'settings': {'files': ['/home/u/a.csv', {'b': '/home/u/b.csv'}], 'n': 3}})
    assert nested['settings'] == {'files': ['a.csv', {'b': 'b.csv'}], 'n': 3}


def test_topometry_tab_names_the_basis_rule_only_when_the_record_has_it():
    import anndata as ad

    from reports import clusters_page
    adata = ad.AnnData(obs=pd.DataFrame({'cl': pd.Categorical(['a', 'b'] * 5)}, index=[str(i) for i in range(10)]))
    ev = pd.DataFrame({'representation': ['pca', 'UMAP_on_PCA'], 'PF1': [0.5, 0.4], 'PJS': [0.5, 0.4],
                       'SP': [0.5, 0.4]})
    rec = {'evaluation': ev, 'basis': 'pca', 'projection': 'UMAP_on_PCA', 'basis_setting': 'auto'}
    take = np.arange(10)
    assert clusters_page.topometry(adata, rec, '', 'cl', take)['basis_rule'] == ''        # an older record
    new = clusters_page.topometry(adata, {**rec, 'basis_rule': 'pair mean'}, '', 'cl', take)
    assert new['basis_rule'] == 'pair mean'
