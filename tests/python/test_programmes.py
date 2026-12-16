"""Tests of the programmes stage (bin/programmes.py, bin/programme_rules/identity.py, bin/programmes_report.py):
`pytest tests/python`.

Data: the public test set tests/data/adata_test.h5ad (see tests/data/README.md). Clusters, GEP usages, gene scores and
the cNMF consensus folder are made up here, so finish and the report run without cNMF. prepare, factorize and
consensus need cNMF and run in the end-to-end test (tests/main.nf.test).
"""
import base64
import gzip
import json
import re
import subprocess
import sys
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
import pytest
import scanpy as sc
from scipy.stats import spearmanr

from programme_rules import identity

ROOT = Path(__file__).resolve().parents[2]

K, N = 3, 300


# --- identity -------------------------------------------------------------------------------------------------
def test_eta2_is_the_share_of_variance_between_clusters():
    labels = pd.Series(['a'] * 4 + ['b'] * 4)
    usage = pd.DataFrame({'GEP_1': [1, 1, 1, 1, 0, 0, 0, 0.0],          # all between clusters
                          'GEP_2': [0, 1, 0, 1, 0, 1, 0, 1.0],          # all within
                          'GEP_3': [0.5] * 8})                         # no variance at all
    eta = identity.eta2(usage, labels)
    assert eta['GEP_1'] == pytest.approx(1) and eta['GEP_2'] == pytest.approx(0) and np.isnan(eta['GEP_3'])


def test_using_clusters_are_the_clusters_before_the_knee():
    means = pd.DataFrame({'GEP_1': [0.9, 0.05, 0.03, 0.02], 'GEP_2': [0.5, 0.49, 0.48, 0.01]}, index=list('abcd'))
    assert identity.using_clusters(means) == {'GEP_1': ['a'], 'GEP_2': ['a', 'b', 'c']}
    labels = pd.Series(['a'] * 30 + ['b'] * 5)
    usage = pd.DataFrame({'GEP_1': np.linspace(0, 1, 35)})
    assert list(identity.cluster_means(usage, labels, 20).index) == ['a']      # b: fewer than 20 nuclei


def test_within_rho_is_spearman_inside_each_using_cluster():
    rng = np.random.default_rng(0)
    labels = pd.Series(['a'] * 60 + ['b'] * 60)
    usage = pd.DataFrame({'GEP_1': rng.random(120), 'GEP_2': rng.random(120)})
    X = rng.poisson(2, size=(120, 5)).astype(float)
    X[:, 4] = 0
    X[0, 4] = 1                                          # detected in 1 of 60 nuclei of a: below MIN_DETECTED
    genes = [f'g{i}' for i in range(5)]
    programme, ranking = identity.within_rho(X, genes, usage, labels, {'GEP_1': ['a'], 'GEP_2': ['a', 'b']},
                                               {'GEP_1': ['g0', 'g1', 'nope'], 'GEP_2': ['g2']})
    row = programme.set_index(['gep', 'cluster', 'gene'])
    expected = spearmanr(usage['GEP_1'][:60], X[:60, 1]).statistic
    assert row.loc[('GEP_1', 'a', 'g1'), 'rho'] == pytest.approx(expected, abs=1e-5)
    assert row.loc[('GEP_2', 'b', 'g2'), 'nuclei'] == 60
    assert ('GEP_1', 'a', 'nope') not in row.index      # a gene not in the data is left out
    assert set(ranking) == {('GEP_1', 'a'), ('GEP_2', 'a'), ('GEP_2', 'b')}
    assert 'g4' not in ranking[('GEP_1', 'a')].index      # the enrichment ranking holds detected genes only


def test_score_on_a_mask_leaves_other_nuclei_empty():
    rng = np.random.default_rng(0)
    a = ad.AnnData(rng.random((100, 60)).astype(np.float32), var=pd.DataFrame(index=[f'g{i}' for i in range(60)]))
    mask = np.r_[np.ones(40, bool), np.zeros(60, bool)]
    s = identity.score(a, ['g1', 'g2', 'g3'], mask)
    assert np.isfinite(s[:40]).all() and np.isnan(s[40:]).all()
    assert np.isnan(identity.score(a, ['nope'])).all()
    assert '_score' not in a.obs


def test_score_uses_x_not_raw_counts():
    """Counts in .raw (allowed by the contract) must not be scored: scanpy would use .raw by default."""
    rng = np.random.default_rng(0)
    a = ad.AnnData(rng.random((100, 60)).astype(np.float32), var=pd.DataFrame(index=[f'g{i}' for i in range(60)]))
    expected = identity.score(a, ['g1', 'g2', 'g3'])
    counts = a.copy()
    counts.X = rng.poisson(50, (100, 60)).astype(np.float32)
    a.raw = counts
    mask = np.ones(100, bool)
    assert identity.score(a, ['g1', 'g2', 'g3']) == pytest.approx(expected)
    assert identity.score(a, ['g1', 'g2', 'g3'], mask) == pytest.approx(expected)


# --- finish and the report on a made-up consensus -----------------------------------------------------------------
def made_up_adata(scope=''):
    """N nuclei of the public test data, log-normalised, with 4 made-up clusters (the scope's column) and maps."""
    raw = ad.read_h5ad(ROOT / 'tests' / 'data' / 'adata_test.h5ad')[::12][:N].copy()      # both plates
    sc.pp.filter_genes(raw, min_cells=5)
    raw.layers['counts'] = raw.X.copy()
    sc.pp.normalize_total(raw, target_sum=1e4)
    sc.pp.log1p(raw)
    rng = np.random.default_rng(1)
    cl = np.tile(['0', '1', '2', '3'], N // 4)           # every cluster in each half (the subset test)
    sfx = f'_{scope}' if scope else ''
    raw.obs[f'cluster{sfx}'] = pd.Categorical(cl)
    raw.obsm[f'X_projection{sfx}'] = rng.normal(size=(N, 2))
    raw.obsm[f'X_basis{sfx}'] = rng.normal(size=(N, 5))
    return raw


def made_up_consensus(folder: Path, adata, clusters):
    """A consensus folder as programmes.py consensus writes it: K GEPs, GEP 1 used by cluster 0, GEP 2 by cluster 1,
    GEP 3 by the rest; gene scores that put the top-expressed genes first."""
    rng = np.random.default_rng(2)
    lab = adata.obs[clusters].astype(str).to_numpy()
    u = np.full((adata.n_obs, K), 0.05)
    u[lab == '0', 0] = 0.6 + 0.3 * rng.random((lab == '0').sum())
    u[lab == '1', 1] = 0.6 + 0.3 * rng.random((lab == '1').sum())
    u[np.isin(lab, ['2', '3']), 2] = 0.8
    folder.mkdir(parents=True)
    pd.DataFrame(u, index=adata.obs_names, columns=range(1, K + 1)).to_csv(folder / 'usages.txt', sep='\t')
    genes = list(adata.var_names[:400])
    scores = pd.DataFrame(rng.gamma(0.5, size=(K, len(genes))) * 1e-4, index=range(1, K + 1), columns=genes)
    for g in range(K):                                  # each GEP's top genes: those most expressed in its cluster
        mean = np.asarray(adata[lab == str(g)][:, genes].X.mean(0)).ravel()
        scores.iloc[g, np.argsort(-mean)[:30]] += 1e-3
    scores.to_csv(folder / 'scores.txt', sep='\t')
    scores.abs().to_csv(folder / 'tpm.txt', sep='\t')
    (folder / 'genes.txt').write_text('\n'.join(genes) + '\n')
    pd.DataFrame({'gep': range(1, K + 1), 'reproducibility': [1.0, 0.9, 0.7], 'cosine to cNMF consensus': 1.0,
                  'cosine at previous k': 0.95, 'previous k': 2, 'cosine at next k': 0.98, 'next k': 4}
                 ).to_csv(folder / 'reliability.csv', index=False)
    steps = pd.DataFrame({'k': [2, 3, 4], 'components': [40, 60, 80], 'threshold': [0.1, 0.12, 2.0],
                          'method': ['first gap', 'first gap', 'keep all (no outlier mode)'], 'kept': [0.95, 0.9, 1.0],
                          'new reliable (r >= 0.8)': [np.nan, 1, 0]})
    steps.to_csv(folder / 'k_rule_steps.csv', index=False)
    pd.DataFrame({'k': [3], 'gep': [1], 'reproducibility': [1.0], 'cosine at previous k': [0.9],
                  'cosine at next k': [0.9]}).to_csv(folder / 'k_rule_geps.csv.gz', index=False)
    hist = {str(k): {'edges': list(np.linspace(0, 0.5, 11)), 'counts': [5, 3, 1, 0, 0, 0, 0, 0, 0, 1]}
            for k in (2, 3, 4)}
    (folder / 'consensus.json').write_text(json.dumps({
        'k': [2, 3, 4], 'grid': 'programmes_k setting', 'k_step': 1, 'clusters': 4, 'grid steps': [1],
        'chosen': {'k': K, 'how': 'k rule at r = 0.9'}, 'threshold': 0.12,
        'threshold method': 'first gap', 'picks': {'0.8': 3, '0.9': 3}, 'skipped': {}, 'genes': len(genes),
        'genes_from': "var['highly_variable']",
        'rule': {'reproducibility': [0.8, 0.9], 'cosine': 0.9, 'n_iters': 20, 'histogram bins': 60, 'gap bins': 2,
                 'outlier share': 0.5},
        'histograms': hist, 'versions': {'cnmf': '1.7.1'}}))
    # gene sets: each GEP's top genes plus filler (sets need more than 15 genes)
    lines = [f'SET {g}%GOBP%GO:000000{g}\tx\t' + '\t'.join(list(scores.iloc[g - 1].nlargest(25).index))
             for g in range(1, K + 1)]
    (folder.parent / 'sets.gmt').write_text('\n'.join(lines) + '\n')


def run(*args, cwd):
    done = subprocess.run([sys.executable, *map(str, args)], cwd=cwd, capture_output=True, text=True)
    assert done.returncode == 0, done.stdout + done.stderr
    return done


def payload(html: Path) -> dict:
    data = re.search(r'id="report-data">([^<]+)<', html.read_text()).group(1)
    return json.loads(gzip.decompress(base64.b64decode(data)))


@pytest.fixture(scope='module')
def whole(tmp_path_factory):
    tmp = tmp_path_factory.mktemp('whole')
    adata = made_up_adata()
    adata.write_h5ad(tmp / 'in.h5ad')
    made_up_consensus(tmp / 'consensus', adata, 'cluster')
    out = tmp / 'out'
    out.mkdir()
    run(ROOT / 'bin' / 'programmes.py', 'finish', '--adata', tmp / 'in.h5ad', '--consensus', tmp / 'consensus',
        '--order', 'plate', '--replicate', 'sample', '--gmt', tmp / 'sets.gmt', '--min-cells', 10,
        '--settings', json.dumps({'programmes_k_steps': 6}), '--out', 'adata_programmes.h5ad', cwd=out)
    run(ROOT / 'bin' / 'programmes_report.py', '--adata', 'adata_programmes.h5ad', '--tables', '.',
        '--replicate', 'sample', cwd=out)
    return out


def test_finish_writes_usage_scores_and_record(whole):
    a = ad.read_h5ad(whole / 'adata_programmes.h5ad')
    assert [c for c in a.obs if c.startswith('GEP_')] == ['GEP_1', 'GEP_2', 'GEP_3']
    assert np.allclose(a.obsm['GEP_usage'].sum(1), 1)                     # usage rows add up to 1
    assert a.obsm['GEP_marker_score'].shape == (N, K)
    rec = a.uns['programmes']
    assert rec['k'] == K and rec['threshold'] == 0.12 and rec['chosen']['how'].startswith('k rule')
    assert list(rec['programme_score_names']) == [f'GEP_{g}_cluster_{c}_programme'
                                                   for g, c in re.findall(r'GEP_(\d+)_cluster_(\w+)_programme',
                                                                         ' '.join(rec['programme_score_names']))]
    prog = a.obsm['GEP_programme_score']
    lab = a.obs['cluster'].astype(str).to_numpy()
    for j, name in enumerate(rec['programme_score_names']):
        c = name.split('_cluster_')[1].removesuffix('_programme')
        assert np.isfinite(prog[lab == c, j]).all() and np.isnan(prog[lab != c, j]).all()   # its cluster only
    assert a.varm['cnmf_scores'].shape == (a.n_vars, K) and a.var['cnmf_used'].sum() == 400
    assert rec['rule']['min_groups'] == 5                                  # the marker rule's minimum, for Methods


def test_finish_tables_have_a_subset_column(whole):
    for name in ('geps', 'gene_scores', 'programme_genes', 'usage_summary', 'enrichment', 'k_rule_steps',
                 'k_rule_geps'):
        t = pd.read_csv(whole / f'{name}.csv.gz')
        assert t.columns[0] == 'subset' and (t['subset'] == 'all').all(), name
    geps = pd.read_csv(whole / 'geps.csv.gz', dtype={'active clusters': str})
    assert geps.loc[geps['gep'] == 1, 'active clusters'].item() == '0'
    assert geps['eta2'].between(0, 1).all()
    usage = pd.read_csv(whole / 'usage_summary.csv.gz')
    assert {'cluster', 'plate', 'sample', 'mean_usage', 'n_nuclei'} <= set(usage.columns)
    enrichment = pd.read_csv(whole / 'enrichment.csv.gz')
    assert set(enrichment['method']) <= {'score', 'within cluster'} and set(enrichment['database']) == {'gobp'}


def test_excel_has_one_tab_per_gep(whole):
    from openpyxl import load_workbook
    assert load_workbook(whole / 'programmes.xlsx').sheetnames == ['info', 'GEP 1', 'GEP 2', 'GEP 3']


def test_report_holds_every_tab(whole):
    p = payload(whole / 'programmes_report.html')        # json.loads: the payload is valid JSON (no NaN)
    assert p['all'] == [1, 2, 3] and p['order'] == 'plate' and p['gep_prefix'] == 'GEP'
    assert p['k_rule']['chosen']['k'] == K and set(p['k_rule']['histograms']) == {'2', '3', '4'}
    assert p['k_rule']['histograms']['3']['threshold'] == 0.12
    assert p['programmes']['rows']['1']['using'] == ['0']
    assert {'by_cluster', 'by_order', 'cluster_order'} <= set(p['heatmaps'])
    assert p['databases'] == [['gobp', 'GO biological process']]
    assert all(len(g['panel']) <= 5 and all(k in ('programme', 'marker', 'top-score') for _, k, _ in g['panel'])
               and len({x for x, _, _ in g['panel']}) == len(g['panel'])
               for g in p['geps'].values())   # up to 3 programme genes and 2 marker genes
    html = (whole / 'programmes_report.html').read_text()
    assert 'Usage by cluster × plate' in html and 'Choosing k' in html
    assert f'Chosen: k = {K} (k rule at r = 0.9)' in html                          # Methods: how k was chosen
    assert 'at r = 0.9 (the picks at r = 0.8 are for information)' in html
    # Methods: the constants and settings come from the record
    assert 'each factorised 20 times (programmes_n_iters)' in html
    assert 'first run of 2 or more empty bins of its histogram (60 bins, as drawn)' in html
    assert '50% or more of the components are above the cut' in html and 'keeps fewer than k components' in html
    assert 'With fewer than 5 groups, the rule keeps no gene.' in html
    # the heatmaps' log2 scale: each GEP's mean usage over every nucleus, the pseudo-count and the clip
    a = ad.read_h5ad(whole / 'adata_programmes.h5ad')
    L = p['heatmap_log2']
    assert sorted(L['overall']) == ['1', '2', '3'] and L['pseudo'] == 0.01 and L['clip'] == 3
    assert np.allclose([L['overall'][str(g)] for g in (1, 2, 3)], a.obs[['GEP_1', 'GEP_2', 'GEP_3']].mean(), rtol=1e-5)
    assert 'data-value="log2"' in html and 'log2((group mean + 0.01)' in html
    assert 'data-value="log2" aria-pressed="true">log2 enrichment' in html          # log2 is the default scale
    assert 'data-value="usage" aria-pressed="false">Usage<' in html


def test_report_view_keeps_a_replicate_called_order():
    """A replicate column named 'order' (no programmes_order set) keeps its values; the order stays the constant."""
    from reports import programmes_page
    a = ad.AnnData(obs=pd.DataFrame({'u': [0.1, 0.2, 0.3, 0.4], 'cl': list('aabb'), 'order': list('xyxy')},
                                    index=[f'n{i}' for i in range(4)]))
    view = programmes_page._view(a, ['u'], 'cl', '', 'order', None)
    assert list(view.obs['replicate'].astype(str)) == list('xyxy')
    assert view.obs['order'].nunique() == 1


def test_a_subset_runs_on_its_own_nuclei(tmp_path):
    # a start from programmes: one AnnData for every scope; the subset's nuclei are those with its cluster label
    adata = made_up_adata('sub')
    adata.obs['cluster'] = adata.obs['cluster_sub']
    adata.obs.loc[adata.obs_names[N // 2:], 'cluster_sub'] = np.nan
    adata.var['highly_variable_sub'] = True
    adata.write_h5ad(tmp_path / 'in.h5ad')
    made_up_consensus(tmp_path / 'consensus', adata[:N // 2], 'cluster_sub')
    run(ROOT / 'bin' / 'programmes.py', 'finish', '--adata', tmp_path / 'in.h5ad', '--consensus',
        tmp_path / 'consensus', '--scope', 'sub', '--subset-name', 'sub', '--min-cells', 10,
        '--out', 'adata_programmes_sub.h5ad', cwd=tmp_path)
    a = ad.read_h5ad(tmp_path / 'adata_programmes_sub.h5ad')
    assert a.n_obs == N // 2 and 'programmes_sub' in a.uns and 'GEP_sub_usage' in a.obsm
    assert [c for c in a.obs if c.startswith('GEP_')] == ['GEP_sub_1', 'GEP_sub_2', 'GEP_sub_3']
    assert (pd.read_csv(tmp_path / 'geps.csv.gz')['subset'] == 'sub').all()
    assert (tmp_path / 'programmes_sub.xlsx').exists()
    run(ROOT / 'bin' / 'programmes_report.py', '--adata', 'adata_programmes_sub.h5ad', '--tables', '.',
        '--scope', 'sub', cwd=tmp_path)
    p = payload(tmp_path / 'programmes_report_sub.html')
    assert p['gep_prefix'] == 'GEP_sub' and p['order'] == '' and set(p['heatmaps']) == {'by_cluster'}
    assert 'GEP_sub_1' in p['cells']['columns']


def test_a_rerun_drops_only_its_own_scope():
    from programmes import drop_old
    a = ad.AnnData(np.zeros((2, 1)), obs=pd.DataFrame({'GEP_1': [1.0, 0], 'GEP_sub_1': [1.0, 0]}, index=['a', 'b']))
    for name in ('GEP_usage', 'GEP_sub_usage', 'GEP_marker_score'):
        a.obsm[name] = np.zeros((2, 1))
    a.uns['programmes'] = {}
    a.uns['programmes_sub'] = {}
    drop_old(a, '')
    assert list(a.obs) == ['GEP_sub_1'] and list(a.obsm) == ['GEP_sub_usage'] and list(a.uns) == ['programmes_sub']


def test_scope_nuclei_are_those_with_a_cluster_label(tmp_path):
    from programmes import safe, scope_nuclei
    a = ad.AnnData(np.zeros((4, 1)), obs=pd.DataFrame({'cluster_x': ['1', '', 'nan', '2']}, index=list('abcd')))
    a.write_h5ad(tmp_path / 'x.h5ad')
    assert list(scope_nuclei(tmp_path / 'x.h5ad', 'x')[0].obs_names) == ['a', 'd']
    ad.AnnData(np.zeros((1, 1)), obs=pd.DataFrame({'cluster_y': ['']}, index=['a'])).write_h5ad(tmp_path / 'y.h5ad')
    with pytest.raises(SystemExit, match="no nucleus that passes QC has a 'cluster_y'"):
        scope_nuclei(tmp_path / 'y.h5ad', 'y')
    assert safe('Tide pool 1') == 'Tide_pool_1' and safe('---') == 'x'


def test_prepare_refuses_missing_replicate_values_in_the_scope(tmp_path, monkeypatch):
    """prepare stops before cNMF when a nucleus of the scope has no replicate ('' as plain-string writes store it).
    Nuclei outside the scope (no cluster label) do not matter. cNMF is not needed: a stand-in module."""
    import types

    import programmes
    monkeypatch.setitem(sys.modules, 'cnmf', types.SimpleNamespace(cNMF=None))
    obs = pd.DataFrame({'cluster_x': ['1', '1', '2', ''], 'pool': ['p1', 'p2', '', '']}, index=list('abcd'))
    ad.AnnData(np.ones((4, 2)), obs=obs).write_h5ad(tmp_path / 'x.h5ad')
    with pytest.raises(SystemExit, match=r"'pool' \(the replicate\) has 1 missing values in scope x"):
        programmes.main(['prepare', '--adata', str(tmp_path / 'x.h5ad'), '--scope', 'x', '--replicate', 'pool'])


def test_finish_copes_with_one_k_a_missing_replicate_and_slashes_in_labels(tmp_path):
    # a run at one k has no k rule steps (header-only table); the samplesheet's replicate column may be missing at a
    # start from programmes (the contract only warns); a '/' in a cluster label must not nest the stored gene lists
    adata = made_up_adata()
    made_up_consensus(tmp_path / 'consensus', adata, 'cluster')
    adata.obs['cluster'] = adata.obs['cluster'].astype(str).replace({'1': 'a/b'})     # cluster 1 uses GEP 2
    adata.write_h5ad(tmp_path / 'in.h5ad')
    pd.DataFrame(columns=['k', 'gep', 'reproducibility', 'cosine at previous k', 'cosine at next k']).to_csv(
        tmp_path / 'consensus' / 'k_rule_geps.csv.gz', index=False)
    run(ROOT / 'bin' / 'programmes.py', 'finish', '--adata', tmp_path / 'in.h5ad', '--consensus',
        tmp_path / 'consensus', '--replicate', 'no_such_column', '--min-cells', 10, '--out', 'out.h5ad', cwd=tmp_path)
    a = ad.read_h5ad(tmp_path / 'out.h5ad')
    programme = a.uns['programmes']['gene_lists']['GEP_2']['programme']
    assert list(programme) == ['a_b'] and len(programme['a_b'])          # a flat key, as in the score names
    run(ROOT / 'bin' / 'programmes_report.py', '--adata', 'out.h5ad', '--tables', '.', '--replicate',
        'no_such_column', '--sample', 'no_such_column', cwd=tmp_path)


def test_clashing_cluster_labels_are_refused(tmp_path):
    adata = made_up_adata()
    made_up_consensus(tmp_path / 'consensus', adata, 'cluster')
    adata.obs['cluster'] = adata.obs['cluster'].astype(str).replace({'0': 'a b', '1': 'a-b'})
    adata.write_h5ad(tmp_path / 'in.h5ad')
    done = subprocess.run([sys.executable, ROOT / 'bin' / 'programmes.py', 'finish', '--adata', tmp_path / 'in.h5ad',
                           '--consensus', tmp_path / 'consensus', '--out', 'out.h5ad'],
                          cwd=tmp_path, capture_output=True, text=True)
    assert done.returncode != 0 and 'same column name' in done.stderr


def test_scope_nuclei_keeps_clustered_nuclei_that_pass_qc(tmp_path):
    """An AnnData from outside the pipeline can give a cluster to nuclei that failed QC: they are left out, as the
    clusters stage leaves them out. Without qc_pass every clustered nucleus is used."""
    import programmes
    a = ad.AnnData(X=np.ones((5, 2), dtype=np.float32),
                   obs=pd.DataFrame({'cluster': ['0', '0', '1', '1', None],
                                     'qc_pass': [True, False, True, True, True]}, index=list('abcde')))
    a.write_h5ad(tmp_path / 'in.h5ad')
    kept, qc = programmes.scope_nuclei(tmp_path / 'in.h5ad', '')
    assert list(kept.obs_names) == ['a', 'c', 'd']
    assert qc == {'qc_pass column': True, 'nuclei': 5, 'qc_pass': 4, 'labelled, failed QC': 1}
    del a.obs['qc_pass']
    a.write_h5ad(tmp_path / 'no_qc.h5ad')
    kept, qc = programmes.scope_nuclei(tmp_path / 'no_qc.h5ad', '')
    assert list(kept.obs_names) == ['a', 'b', 'c', 'd'] and qc == {'qc_pass column': False}


def test_k_rule_steps_keep_the_threshold_as_used(tmp_path):
    from programmes import write_steps
    steps = pd.DataFrame({'k': [3], 'threshold': [0.123456789], 'kept': [0.912345678]})
    write_steps(steps, tmp_path / 'steps.csv')
    back = pd.read_csv(tmp_path / 'steps.csv')
    assert back['threshold'].item() == 0.123456789 and back['kept'].item() == 0.9123
