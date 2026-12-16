"""QC stage scripts on small made-up data: qc_filter.py (shares, minimal filter, step records) and cellbender_join.py
(cell calls and ambient estimates matched by barcode within each batch)."""
import json
import subprocess
import sys
from pathlib import Path

import anndata as ad
import h5py
import numpy as np
import pandas as pd
import scipy.sparse as sp

BIN = Path(__file__).resolve().parents[2] / 'bin'
MOUSE = BIN.parent / 'assets' / 'species' / 'mouse.yaml'
METRICS = json.dumps({'reads': 'mread_count', 'transcripts': 'tscp_count', 'genes': 'gene_count'})
GENES = ['mt-Co1', 'mt-Nd1', 'Rn18s-rs5', 'Rpl3', 'Hba-a1', 'Malat1'] + [f'Gene{i}' for i in range(14)]


def make(tmp_path, n=40):
    rng = np.random.default_rng(0)
    X = rng.poisson(3, (n, len(GENES))).astype(np.float32)
    X[0] = 0
    X[0, 6] = 5                                         # one nucleus with a single gene: removed by min_genes
    X[:, -1] = 0
    X[1, -1] = 1                                        # a gene in one nucleus only: removed by min_cells
    obs = pd.DataFrame({'plate': ['B1', 'B2'] * (n // 2), 'mread_count': X.sum(1) * 2, 'tscp_count': X.sum(1),
                        'gene_count': (X > 0).sum(1)},
                       index=[f'bc{i}__{"B1" if i % 2 == 0 else "B2"}' for i in range(n)])
    a = ad.AnnData(X=sp.csr_matrix(X), obs=obs, var=pd.DataFrame(index=GENES))
    path = tmp_path / 'in.h5ad'
    a.write_h5ad(path)
    return path, X


def run(script, *args, cwd):
    r = subprocess.run([sys.executable, str(BIN / script), *map(str, args)], capture_output=True, text=True, cwd=cwd)
    assert r.returncode == 0, r.stderr
    return r


def test_qc_filter_shares_filter_and_steps(tmp_path):
    path, X = make(tmp_path)
    run('qc_filter.py', '--adata', path, '--batch', 'plate', '--species', MOUSE, '--metrics', METRICS,
        '--min-genes', 3, '--min-cells', 2, cwd=tmp_path)
    out = ad.read_h5ad(tmp_path / 'adata_qc_filter.h5ad')
    assert out.n_obs == 39 and 'Gene13' not in out.var_names
    i = 2                                                # a nucleus kept: shares from all genes, before the filter
    total = X[i].sum()
    assert np.isclose(out.obs.loc[f'bc{i}__B1', 'pct_mito'], 100 * X[i, :2].sum() / total)
    assert np.isclose(out.obs.loc[f'bc{i}__B1', 'pct_rrna'], 100 * X[i, 2] / total)
    assert list(out.obsm['qc_damage_panel'].columns) == ['Malat1']
    steps = json.loads(out.uns['qc']['steps'])
    assert [s['step'] for s in steps] == ['input', 'minimal filter']
    assert steps[0]['all']['nuclei'] == 40 and steps[1]['all']['nuclei'] == 39
    assert steps[1]['batches']['B1']['nuclei'] == 19
    assert out.uns['qc']['gene_sets']['mito'] == 2


def test_qc_filter_damage_panel_with_narrow_integers_and_input_raw_dropped(tmp_path):
    path, X = make(tmp_path)
    a = ad.read_h5ad(path)
    a.X = sp.csr_matrix(np.where(X > 0, 3, 0).astype(np.uint8))      # 100 * 3 wraps in uint8
    a.raw = ad.AnnData(X=a.X.astype(np.float32) * 0.5, var=a.var)    # not counts: the stage must not keep it
    a.write_h5ad(path)
    run('qc_filter.py', '--adata', path, '--batch', 'plate', '--species', MOUSE, '--metrics', METRICS,
        '--min-genes', 3, '--min-cells', 2, cwd=tmp_path)
    out = ad.read_h5ad(tmp_path / 'adata_qc_filter.h5ad')
    i, Xi = 2, np.where(X[2] > 0, 3.0, 0.0)
    assert np.isclose(out.obsm['qc_damage_panel'].loc[f'bc{i}__B1', 'Malat1'], 100 * Xi[5] / Xi.sum())
    assert out.raw is None


def fake_cellbender(path, barcodes, prob, background):
    with h5py.File(path, 'w') as f:
        f['metadata/barcodes_analyzed'] = np.array(barcodes, dtype='S')
        f['droplet_latents/cell_probability'] = np.asarray(prob, float)
        f['droplet_latents/background_fraction'] = np.asarray(background, float)
        f['metadata/learning_curve_train_epoch'] = np.arange(3)
        f['metadata/learning_curve_train_elbo'] = np.array([-3.0, -2.0, -1.5])


def test_cellbender_join_matches_within_batch_and_keeps_called(tmp_path):
    path, _ = make(tmp_path)
    obs = ad.read_h5ad(path).obs
    for b in ('B1', 'B2'):
        bcs = list(obs.index[obs['plate'] == b])
        prob = np.where(np.arange(len(bcs)) < 15, 0.9, 0.1)          # 15 called per batch
        fake_cellbender(tmp_path / f'cellbender_{b}.h5', bcs[::-1], prob[::-1], np.full(len(bcs), 0.2))
    (tmp_path / 'cellbender_B1_metrics.csv').write_text('found_cells,15\nconvergence_indicator,0.5\n')
    run('cellbender_join.py', '--adata', path, '--batch', 'plate', '--metrics', METRICS,
        '--h5', tmp_path / 'cellbender_B1.h5', tmp_path / 'cellbender_B2.h5',
        '--cellbender-metrics', tmp_path / 'cellbender_B1_metrics.csv', cwd=tmp_path)
    out = ad.read_h5ad(tmp_path / 'adata_cellbender.h5ad')
    assert out.n_obs == 30 and (out.obs['cell_probability'] > 0.5).all()
    # by barcode, not position: the h5 lists the barcodes in reverse, and the first 15 of each batch are called
    assert set(out.obs_names) == set(obs.groupby('plate', sort=False, observed=True).head(15).index)
    assert np.allclose(out.obs['background_fraction'], 0.2)
    b = out.uns['cellbender']['batches'].set_index('batch')
    assert b.loc['B1', 'called'] == 15 and b.loc['B2', 'barcodes'] == 20
    assert set(out.uns['cellbender']['knee']['plate']) == {'B1', 'B2'}
    assert json.loads(out.uns['cellbender']['curves'])['B1']['train_elbo'] == [-3.0, -2.0, -1.5]


def test_cellbender_join_stops_without_a_batch_file(tmp_path):
    path, _ = make(tmp_path)
    obs = ad.read_h5ad(path).obs
    bcs = list(obs.index[obs['plate'] == 'B1'])
    fake_cellbender(tmp_path / 'cellbender_B1.h5', bcs, np.full(len(bcs), 0.9), np.zeros(len(bcs)))
    r = subprocess.run([sys.executable, str(BIN / 'cellbender_join.py'), '--adata', str(path), '--batch', 'plate',
                        '--metrics', METRICS, '--h5', str(tmp_path / 'cellbender_B1.h5')],
                       capture_output=True, text=True, cwd=tmp_path)
    assert r.returncode != 0 and "['B2']" in r.stderr


def test_cellbender_join_without_a_reads_metric(tmp_path):
    path, _ = make(tmp_path)
    obs = ad.read_h5ad(path).obs
    for b in ('B1', 'B2'):
        bcs = list(obs.index[obs['plate'] == b])
        fake_cellbender(tmp_path / f'cellbender_{b}.h5', bcs, np.full(len(bcs), 0.9), np.zeros(len(bcs)))
    no_reads = json.dumps({'reads': '', 'transcripts': 'tscp_count', 'genes': 'gene_count'})
    run('cellbender_join.py', '--adata', path, '--batch', 'plate', '--metrics', no_reads,
        '--h5', tmp_path / 'cellbender_B1.h5', tmp_path / 'cellbender_B2.h5', cwd=tmp_path)
    b = ad.read_h5ad(tmp_path / 'adata_cellbender.h5ad').uns['cellbender']['batches']
    assert b['reads_called'].isna().all()


def test_cellbender_batches_lists_text_values_and_refuses_unsafe_ones(tmp_path):
    path, _ = make(tmp_path)
    out = run('cellbender_batches.py', '--adata', path, '--batch-col', 'plate', cwd=tmp_path).stdout
    assert out.split() == ['B1', 'B2']
    a = ad.read_h5ad(path)
    a.obs['plate'] = np.where(a.obs['plate'] == 'B1', 'plate 1', 'plate2')
    a.write_h5ad(tmp_path / 'bad.h5ad')
    r = subprocess.run([sys.executable, str(BIN / 'cellbender_batches.py'), '--adata', str(tmp_path / 'bad.h5ad'),
                        '--batch-col', 'plate'], capture_output=True, text=True, cwd=tmp_path)
    assert r.returncode != 0 and "'plate 1'" in r.stderr


def test_cellbender_split_matches_a_number_column_as_text(tmp_path):
    path, _ = make(tmp_path)
    a = ad.read_h5ad(path)
    a.obs['plate'] = np.where(a.obs['plate'] == 'B1', 1, 2)
    a.layers['counts'] = a.X.copy()
    a.write_h5ad(tmp_path / 'num.h5ad')
    run('cellbender_split.py', '--adata', tmp_path / 'num.h5ad', '--batch', '1', '--batch-col', 'plate', cwd=tmp_path)
    out = ad.read_h5ad(tmp_path / 'adata_split_1.h5ad')
    assert out.n_obs == 20 and not out.layers


def test_cellbender_join_leaves_out_files_that_are_not_batches(tmp_path):
    path, _ = make(tmp_path)
    obs = ad.read_h5ad(path).obs
    h5s = []
    for b in ('B1', 'B2'):
        bcs = list(obs.index[obs['plate'] == b])
        for name in (f'cellbender_{b}.h5', f'cellbender_{b}_posterior.h5'):     # CellBender writes both
            fake_cellbender(tmp_path / name, bcs, np.full(len(bcs), 0.9), np.zeros(len(bcs)))
            h5s.append(tmp_path / name)
    run('cellbender_join.py', '--adata', path, '--batch', 'plate', '--metrics', METRICS, '--h5', *h5s, cwd=tmp_path)
    assert set(ad.read_h5ad(tmp_path / 'adata_cellbender.h5ad').uns['cellbender']['batches']['batch']) == {'B1', 'B2'}


def test_cellbender_join_records_how_cellbender_ran(tmp_path):
    """--source run records the run settings; --source files records only the source; without --source, no run."""
    path, _ = make(tmp_path)
    obs = ad.read_h5ad(path).obs
    h5s = []
    for b in ('B1', 'B2'):
        bcs = list(obs.index[obs['plate'] == b])
        fake_cellbender(tmp_path / f'cellbender_{b}.h5', bcs, np.full(len(bcs), 0.9), np.full(len(bcs), 0.2))
        h5s.append(tmp_path / f'cellbender_{b}.h5')
    base = ['cellbender_join.py', '--adata', path, '--batch', 'plate', '--metrics', METRICS, '--h5', *h5s]
    settings = ['--fpr', 0.01, '--epochs', 150, '--learning-rate', 5e-5, '--expected', 'csv']
    for extra, want in [(['--source', 'run', *settings],
                         {'source': 'run', 'fpr': 0.01, 'epochs': 150, 'learning_rate': 5e-5, 'expected': 'csv'}),
                        (['--source', 'files'], {'source': 'files'}),
                        ([], None)]:
        run(*base, *extra, cwd=tmp_path)
        cb = ad.read_h5ad(tmp_path / 'adata_cellbender.h5ad').uns['cellbender']
        assert (dict(cb['run']) if 'run' in cb else None) == want
    # --source run without its settings: refused, so the QC report never quotes a missing value
    r = subprocess.run([sys.executable, str(BIN / 'cellbender_join.py'), *map(str, base[1:]), '--source', 'run',
                        '--fpr', '0.01'], cwd=tmp_path, capture_output=True, text=True)
    assert r.returncode != 0 and '--source run needs --epochs, --learning-rate, --expected' in r.stderr


def test_qc_methods_say_how_each_step_ran():
    """The QC Methods text reads CellBender's source and settings, the doublet rate, the basis rule, the clusters
    column and k_ecc from the records; an older record without them gives a shorter text, not a wrong one."""
    import qc_report
    run = {'source': 'run', 'fpr': 0.01, 'epochs': 150, 'learning_rate': 5e-5, 'expected': 'own'}
    text = ' '.join(qc_report.cellbender_methods({'version': '0.3.0', 'min_probability': 0.5, 'run': run}))
    assert 'one run per batch: fpr 0.01, 150 epochs, learning rate 5e-05' in text
    assert "CellBender's own estimates" in text
    text = ' '.join(qc_report.cellbender_methods({'version': '0.3.0', 'min_probability': 0.5,
                                                  'run': {**run, 'expected': 'csv'}}))
    assert 'from the cellbender CSV' in text
    text = ' '.join(qc_report.cellbender_methods({'version': '0.3.0', 'min_probability': 0.5,
                                                  'run': {'source': 'files'}}))
    assert 'run outside the pipeline (cellbender_h5)' in text and 'one run per batch' not in text
    text = ' '.join(qc_report.cellbender_methods({'version': '0.3.0', 'min_probability': 0.5,
                                                  'run': {'source': 'run', 'expected': 'own'}}))
    assert 'one run per batch. Expected cells' in text                  # a record without the settings: no KeyError
    text = ' '.join(qc_report.cellbender_methods({'version': '0.3.0', 'min_probability': 0.5}))
    assert 'one run per batch' not in text and 'outside' not in text
    d = {'methods': ['scdblfinder', 'vaeda']}
    assert qc_report.doublet_rate({**d, 'rate': ''}, 'doublet') == [
        "Expected doublet rate (scDblFinder, doublets_rate): scDblFinder's own estimate."]
    assert qc_report.doublet_rate({**d, 'rate': '0.08'}, 'doublet') == [
        'Expected doublet rate (scDblFinder, doublets_rate): 0.08.']
    assert qc_report.doublet_rate({'methods': ['vaeda'], 'rate': ''}, 'doublet') == []
    assert qc_report.doublet_rate({**d, 'rate': ''}, 'my_calls') == []
    assert 'best pair wins' in qc_report.basis_methods({'basis_setting': 'auto', 'basis_rule': 'pair mean'})
    assert 'older run' in qc_report.basis_methods({'basis_setting': 'auto'})
    assert 'not recorded' in qc_report.basis_methods({})
    assert 'qc_basis: pca' in qc_report.basis_methods({'basis_setting': 'pca'})
    obs = pd.DataFrame({'plate': ['A']}, index=['a'])
    adata = ad.AnnData(obs=obs, uns={'qc': {'basis': 'msDM', 'projection': 'MAP', 'leiden': 'igraph',
                                            'resolution': 0.4, 'basis_setting': 'auto', 'basis_rule': 'pair mean'}})
    out = dict((b[0], b[1]) for b in qc_report.methods(adata, 'plate', {'clusters': 'my_clusters', 'min_nuclei': 50},
                                                       [], None, 25))
    assert out['Outliers'][0].startswith('Per cluster of my_clusters (outliers_clusters)')
    assert '25 nearest neighbours' in out['Limits'][0]


def test_report_reads_limits_and_shared_metric_columns():
    import qc_report
    limits = pd.DataFrame({'cluster': ['0', '1'], 'reads_low': [100.0, np.nan], 'reads_high': [9e4, np.nan],
                           'genes_low': [50.0, np.nan], 'genes_high': [5e3, np.nan]})
    settings = {'reads_max': 75000, 'mito_max': 1.0}
    metrics = {'reads': 'total_counts', 'genes': 'n_genes', 'transcripts': 'total_counts'}
    # cluster 1 is too small for MAD limits: the cap is still its upper reads limit, also when only the cap ran
    for rules in (['reads', 'reads_max'], ['reads_max']):
        out = qc_report.plotted_metrics(metrics, rules, settings, limits)
        reads = out[0]
        assert reads['label'] == 'reads' and reads['limits']['0'][1] == 75000 and reads['limits']['1'][1] == 75000
        # transcripts share the reads column: one entry, with the reads limits
        assert [m['column'] for m in out].count('total_counts') == 1


def test_damage_panel_sums_gene_ids_that_share_a_symbol(tmp_path):
    path, X = make(tmp_path)
    a = ad.read_h5ad(path)
    symbols = list(a.var_names)
    symbols[6] = 'Malat1'                                # Gene0 becomes a second Malat1 row
    a.var['symbol'] = symbols
    a.var_names = [f'ENSMUSG{i:011d}' for i in range(a.n_vars)]
    a.write_h5ad(path)
    run('qc_filter.py', '--adata', path, '--batch', 'plate', '--species', MOUSE, '--metrics', METRICS,
        '--gene-symbols', 'symbol', '--min-genes', 3, '--min-cells', 2, cwd=tmp_path)
    out = ad.read_h5ad(tmp_path / 'adata_qc_filter.h5ad')
    i = 2
    assert np.isclose(out.obsm['qc_damage_panel'].loc[f'bc{i}__B1', 'Malat1'], 100 * (X[i, 5] + X[i, 6]) / X[i].sum())


def test_report_steps_keep_a_batch_the_minimal_filter_emptied():
    import qc_report
    one = lambda n: {'nuclei': n, 'reads': 10 * n, 'median_genes': 5.0, 'median_transcripts': 8.0}   # noqa: E731
    steps = [{'step': 'input', 'all': one(5), 'batches': {'A': one(2), 'B': one(3)}},
             {'step': 'minimal filter', 'all': one(3), 'batches': {'B': one(3)}}]
    obs = pd.DataFrame({'plate': 'B', 'qc_doublet': 'pass', 'qc_first_fail': pd.Categorical([None] * 3),
                        'mread_count': 10, 'tscp_count': 8, 'gene_count': 5}, index=['a', 'b', 'c'])
    adata = ad.AnnData(obs=obs, uns={'qc': {'steps': json.dumps(steps), 'minimal_filter': {}}})
    metrics = {'reads': 'mread_count', 'transcripts': 'tscp_count', 'genes': 'gene_count'}
    rows = qc_report.step_rows(adata, 'plate', metrics, [], {}, None, 'A')
    assert [(r[0], r[3], r[4], r[5]) for r in rows] == [('input', None, 2, None), ('minimal filter', 2, 0, 2),
                                                         ('Doublets', 0, 0, 0)]


def test_damage_panel_tab_keeps_rare_genes_visible_and_is_left_out_without_the_panel():
    """The Damage panel tab: per gene, the sampled values, the species file's reason and a colour limit above 0 for
    a gene in fewer than 1% of nuclei; no tab for an AnnData without obsm['qc_damage_panel']."""
    import numpy as np
    import pandas as pd

    from reports import qc_page
    rare = np.zeros(1000)
    rare[:5] = [2.0, 4.0, 6.0, 8.0, 10.0]                     # in 0.5% of nuclei: the 99th percentile of all is 0
    panel = pd.DataFrame({'Malat1': np.linspace(0, 20, 1000), 'Cdk8': rare})
    reasons = {'Malat1': 'nuclear lncRNA', 'Cdk8': 'stress'}
    take = np.arange(0, 1000, 10)
    out = qc_page.damage_panel(panel, reasons, take)
    assert out['genes'] == ['Malat1', 'Cdk8'] and out['reasons'] == ['nuclear lncRNA', 'stress']
    assert out['vmax'][1] > 0 and len(out['values'][0]) == len(take)
    assert qc_page.damage_panel(panel.to_numpy(), reasons, take)['genes'] == ['Malat1', 'Cdk8']   # a plain matrix
    assert qc_page.damage_panel(None, reasons, take) is None
    # 3 significant figures, not 3 decimals: a rare percentage stays above 0; NaN becomes null
    tiny = pd.DataFrame({'Cdk8': [0.000123456, np.nan]})
    assert qc_page.damage_panel(tiny, reasons, np.arange(2))['values'] == [[0.000123, None]]


def test_damage_panel_groups_genes_by_function_and_keeps_each_note_with_its_gene():
    """The Damage panel table: one row per function (the reason's text before ';'); notes stay with their gene; the
    genes of a group sit side by side in the buttons and the grid."""
    from reports import qc_page
    reasons = {'Hspa5': 'ER chaperone; high in nuclei that kept rough ER', 'Malat1': 'nuclear lncRNA',
               'Calr': 'ER chaperone', 'Cdk8': ''}
    panel = pd.DataFrame(np.ones((4, 4)), columns=['Hspa5', 'Malat1', 'Calr', 'Cdk8'])
    out = qc_page.damage_panel(panel, reasons, np.arange(4))
    assert out['genes'] == ['Hspa5', 'Calr', 'Malat1', 'Cdk8']
    assert out['reasons'][1] == 'ER chaperone'
    assert out['groups'] == [
        {'function': 'ER chaperone', 'genes': ['Hspa5', 'Calr'], 'notes': ['Hspa5: high in nuclei that kept rough ER']},
        {'function': 'nuclear lncRNA', 'genes': ['Malat1'], 'notes': []},
        {'function': 'no reason given in the species file', 'genes': ['Cdk8'], 'notes': []}]


def test_outlier_table_puts_kept_and_kept_share_after_the_singlets():
    """Outliers tab: 'kept' and 'kept (%)' (of the cluster's singlets) follow 'singlets'; the same numbers label the
    clusters of the plot. Doublets are not singlets."""
    from reports import qc_page
    obs = pd.DataFrame({'cl': pd.Categorical(['a'] * 4 + ['b'] * 2),
                        'qc_first_fail': pd.Categorical([None, None, 'mito', 'doublet', None, 'mito']),
                        'genes': [100.0] * 6, 'pct_mito': [1.0] * 6})
    metrics = [{'column': 'genes', 'label': 'genes', 'log': True, 'limits': {'a': [1, 2], 'b': [1, 2]}}]
    out = qc_page.outliers(obs, 'cl', ['mito'], metrics)
    head = out['table']['header']
    assert head[:4] == ['cluster', 'singlets', 'kept', 'kept (%)'] and head.count('kept') == 1
    assert [r[:4] for r in out['table']['rows']] == [['a', 3, 2, 66.7], ['b', 2, 1, 50.0]]
    assert out['kept'] == [[2, 66.7], [1, 50.0]]


def test_damage_grid_samples_every_qc_cluster():
    from reports import qc_page
    n = 1000
    panel = pd.DataFrame({'Malat1': np.linspace(0, 1, n)})
    clusters = pd.Series(['big'] * 990 + ['small'] * 10)          # a small cluster keeps all its nuclei (min 20)
    take = np.arange(n)
    out = qc_page.damage_panel(panel, {'Malat1': ''}, take, clusters, grid_max=100)
    grid = np.array(out['grid'])
    assert len(grid) <= 120 and (grid >= 990).sum() == 10 and (grid < 990).sum() > 50
    assert out['grid_max'] == 100
    assert len(qc_page.damage_panel(panel, {'Malat1': ''}, take)['grid']) == n           # under the cap: every nucleus
