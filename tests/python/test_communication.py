"""Tests of the communication stage (bin/communication.py, bin/reports/communication_page.py,
bin/communication_report.py): `pytest tests/python`.

LIANA+ itself runs in the end-to-end test (tests/main.nf.test, the communication image). Here its output is made up
(the columns rank_aggregate writes), so the rules after it run without LIANA: the edge rule, resource labels, caveats,
agreement between replicates, the tables, the workbook and the report.
"""
import json
from pathlib import Path
from types import SimpleNamespace

import anndata as ad
import numpy as np
import pandas as pd
import pytest
import scanpy as sc

import communication as cm
import communication_report

ROOT = Path(__file__).resolve().parents[2]

GROUPS = ['A', 'B', 'C']


def liana_rows(rep, rng, n_pairs=12, groups=GROUPS):
    """Rows as rank_aggregate writes them, for every sender-receiver pairing of `groups`."""
    pairs = [(f'L{i}', f'R{i}') for i in range(n_pairs - 1)] + [('Lx', 'Rb_Ra')]
    rows = [{'source': s, 'target': t, 'ligand_complex': lig, 'receptor_complex': rec, 'ligand': lig,
             'receptor': rec.split('_')[0], 'cellphone_pvals': 0.5, 'magnitude_rank': rng.uniform(),
             'specificity_rank': rng.uniform(0.02, 1)}
            for s in groups for t in groups for lig, rec in pairs]
    out = pd.DataFrame(rows)
    out.insert(0, 'replicate', rep)
    return out


def resource():
    return pd.DataFrame({'ligand': [f'L{i}' for i in range(11)] + ['Lx'],
                         'receptor': [f'R{i}' for i in range(11)] + ['Ra_Rb'],      # subunits in another order
                         'pathway': ['P1'] * 6 + ['P2'] * 6,
                         'type': ['Cell-Cell Contact'] * 6 + ['Secreted Signaling'] * 6,
                         'evidence': ['research'] * 8 + ['KEGG only'] * 4,
                         'receptor class': [''] * 11 + ['uptake']})


# ---- the edge rule -----------------------------------------------------------------------------------------------
def test_tie_value_is_the_commonest_rank_among_p_zero():
    spec = pd.Series([0.001, 0.004, 0.004, 0.004, 0.2])
    p = pd.Series([0.0, 0.0, 0.0, 0.0, 0.3])
    assert cm.tie_value(spec, p) == 0.004


def test_no_tied_block_gives_no_tie():
    assert cm.tie_value(pd.Series([0.001, 0.002]), pd.Series([0.0, 0.0])) is None
    assert cm.tie_value(pd.Series([0.001]), pd.Series([0.4])) is None


def test_below_tie_uses_each_runs_own_value_and_falls_back_to_rank():
    runs = pd.DataFrame({'replicate': ['a'] * 5 + ['b'] * 3,
                         'specificity_rank': [0.001, 0.006, 0.006, 0.006, 0.5, 0.001, 0.009, 0.02],
                         'cellphone_pvals': [0.0, 0.0, 0.0, 0.0, 0.2, 0.1, 0.1, 0.1]})
    edge, cut = cm.edges(runs, 'below_tie')
    assert cut['a'] == {'value': 0.006, 'rule': 'below_tie', 'tied': 3}
    assert cut['b']['rule'] == 'rank'                        # no p = 0 in b: rank rule
    assert edge.tolist() == [True, False, False, False, False, True, True, False]
    edge_rank, _ = cm.edges(runs, 'rank')
    assert edge_rank.tolist() == [True, True, True, True, False, True, True, False]


# ---- labels ------------------------------------------------------------------------------------------------------
def test_resource_labels_match_whatever_the_subunit_order():
    runs = liana_rows('r1', np.random.default_rng(0))
    out = cm.join_resource(runs, resource())
    assert out['pathway'].notna().all()
    assert set(out.loc[out['ligand_complex'] == 'Lx', 'receptor class']) == {'uptake'}
    assert len(out) == len(runs)


def test_caveats_are_labels_from_the_rules():
    t = pd.DataFrame({'relation': ['distant', 'near', None, 'distant'],
                      'type': ['Cell-Cell Contact', 'Cell-Cell Contact', 'Secreted Signaling', 'Secreted Signaling'],
                      'type check': [None, 'disputed', None, None],
                      'connectomedb rejected': [None, None, 'no binding', None]})
    caveat, detail = cm.caveats(t, {})
    assert list(caveat) == ['contact, not adjacent', 'type disputed', 'connectomeDB rejected', '']
    assert 'no binding' in detail[2]


def test_caveats_without_label_columns_are_empty():
    t = pd.DataFrame({'relation': [None, None]})
    caveat, _ = cm.caveats(t, {})
    assert list(caveat) == ['', '']


def test_labels_csv_by_barcode_and_by_cluster(tmp_path):
    obs = pd.DataFrame({'cluster': ['0', '1', '1', '2']}, index=['a', 'b', 'c', 'd'])
    (tmp_path / 'by_barcode.csv').write_text('barcode,label\na,T\nc,B\nzz,X\n')
    got = cm.read_labels_csv(tmp_path / 'by_barcode.csv', obs, 'cluster')
    assert got.isna().tolist() == [False, True, False, True]
    assert got[['a', 'c']].tolist() == ['T', 'B']
    (tmp_path / 'by_cluster.tsv').write_text('cluster\tlabel\n0\tT\n1\tB\n')
    got = cm.read_labels_csv(tmp_path / 'by_cluster.tsv', obs, 'cluster')
    assert got.tolist()[:3] == ['T', 'B', 'B'] and pd.isna(got.iloc[3])
    (tmp_path / 'bad.csv').write_text('cluster,label\n9,T\n')
    with pytest.raises(SystemExit, match='clusters not in'):
        cm.read_labels_csv(tmp_path / 'bad.csv', obs, 'cluster')
    (tmp_path / 'twice.csv').write_text('barcode,label\na,T\na,B\n')
    with pytest.raises(SystemExit, match='more than one row'):
        cm.read_labels_csv(tmp_path / 'twice.csv', obs, 'cluster')


def test_a_subset_takes_its_own_column_first():
    obs = pd.DataFrame({'cell_type': ['x', 'y'], 'cell_type_mature': ['m', None]})
    args = SimpleNamespace(labels_csv='', labels_column='cell_type', scope='mature', own_labels=False)
    labels, source = cm.find_labels(obs, args)
    assert source == 'obs column cell_type_mature' and labels.iloc[0] == 'm'
    args.scope = 'other'
    assert cm.find_labels(obs, args)[1] == 'obs column cell_type'
    args.own_labels, args.labels_column = True, 'missing'
    with pytest.raises(SystemExit, match="no labels column 'missing'"):
        cm.find_labels(obs, args)


# ---- agreement between replicates ----------------------------------------------------------------------------------
def agreement_table():
    rng = np.random.default_rng(1)
    t = pd.concat([liana_rows('r1', rng), liana_rows('r2', rng), liana_rows('r3', rng, groups=['A', 'B'])])
    t['edge'] = t['specificity_rank'] < 0.3
    t['rank_in_pairing'] = t.groupby(['replicate', 'source', 'target'])['specificity_rank'].rank(method='min')
    sizes = pd.DataFrame([{'group': g, 'replicate': r, 'tested': not (r == 'r3' and g == 'C')}
                          for r in ('r1', 'r2', 'r3') for g in GROUPS])
    return t, sizes


def test_agreement_counts_only_replicates_that_tested_both_groups():
    t, sizes = agreement_table()
    a = cm.agreement(t, sizes, {}, 10).reset_index()
    with_c = a[(a['source'] == 'C') | (a['target'] == 'C')]
    assert set(with_c['tested_in']) == {2}                     # r3 did not test C
    assert set(a.loc[(a['source'] == 'A') & (a['target'] == 'B'), 'tested_in']) == {3}
    def a_b_l0(df):
        return df[(df['source'] == 'A') & (df['target'] == 'B') & (df['ligand_complex'] == 'L0')]
    assert a_b_l0(a)['edge_in'].iloc[0] == a_b_l0(t)['edge'].sum()


def test_agreement_within_a_compare_value():
    t, sizes = agreement_table()
    a = cm.agreement(t, sizes, {'r1': 'P0', 'r2': 'P0', 'r3': 'P31'}, 10).reset_index()
    assert set(a.loc[a['replicate'] == 'r3', 'tested_in']) == {1}          # P31: not replicated
    assert set(a.loc[(a['replicate'] == 'r1') & (a['source'] == 'A'), 'tested_in']) == {2}


def test_sheet_names_are_unique_and_short():
    names = cm.sheet_names(['a' * 40, 'a' * 40 + 'b', 'x/y', 'Info'])
    assert len(set(n.lower() for n in names.values())) == 4
    assert all(len(n) <= 31 for n in names.values())
    assert names['x/y'] == 'x_y' and names['Info'] != 'info'


# ---- prepare, finish and the report on the public test data ---------------------------------------------------------
@pytest.fixture(scope='module')
def labelled(tmp_path_factory):
    a = ad.read_h5ad(ROOT / 'tests' / 'data' / 'adata_test.h5ad')
    a = a[np.asarray(a.X.sum(axis=1)).ravel() > 300].copy()
    a.layers['counts'] = a.X.copy()
    sc.pp.normalize_total(a, target_sum=1e4)
    sc.pp.log1p(a)
    rng = np.random.default_rng(0)
    a.obs['cell_type'] = rng.choice(GROUPS + ['rare'], a.n_obs, p=[0.4, 0.3, 0.27, 0.03])
    a.obs.loc[a.obs_names[:20], 'cell_type'] = ''                  # unlabelled nuclei are left out
    path = tmp_path_factory.mktemp('comm') / 'in.h5ad'
    a.write_h5ad(path)
    return path


NUMBERS = {'A': '0', 'B': '1', 'C': '2', 'rare': '3', '': ''}


@pytest.fixture(scope='module')
def numbered(labelled, tmp_path_factory):
    """The same nuclei labelled with cluster numbers, which pandas reads back from a CSV as numbers."""
    a = ad.read_h5ad(labelled)
    a.obs['cell_type'] = a.obs['cell_type'].map(NUMBERS)
    path = tmp_path_factory.mktemp('comm_numbers') / 'in.h5ad'
    a.write_h5ad(path)
    return path


def prepare_args(adata, **kw):
    base = dict(adata=str(adata), scope='', where='', labels_column='cell_type', labels_csv='', own_labels=False,
                replicate='plate', compare_within='', min_nuclei=20, whole_data='')
    return SimpleNamespace(**{**base, **kw})


def test_prepare_lists_replicates_and_tested_groups(labelled, tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    cm.cmd_prepare(prepare_args(labelled))
    assert Path('replicates.txt').read_text() == 'plate1\tplate1\nplate2\tplate2\n'     # file name, replicate
    sizes = pd.read_csv('group_sizes.csv')
    assert not sizes.loc[sizes['group'] == 'rare', 'tested'].any()
    assert sizes.loc[sizes['group'] == 'A', 'tested'].all()
    scope = ad.read_h5ad('scope.h5ad')
    assert scope.uns['communication_prepare']['n_labelled'] == len(scope) - 20


def test_prepare_leaves_out_labelled_nuclei_that_failed_qc(labelled, tmp_path, monkeypatch):
    """An AnnData from outside the pipeline can label nuclei that failed QC: prepare leaves them out and records the
    counts. Without a qc_pass column every nucleus is used (the record says so)."""
    a = ad.read_h5ad(labelled)
    a.obs['qc_pass'] = True
    a.obs.loc[a.obs_names[20:50], 'qc_pass'] = False                # 30 labelled nuclei fail QC
    path = tmp_path / 'qc.h5ad'
    a.write_h5ad(path)
    monkeypatch.chdir(tmp_path)
    cm.cmd_prepare(prepare_args(path))
    prep = ad.read_h5ad('scope.h5ad').uns['communication_prepare']
    assert prep['n_labelled'] == a.n_obs - 20 - 30
    assert prep['qc'] == {'qc_pass column': True, 'nuclei': a.n_obs, 'qc_pass': a.n_obs - 30,
                          'labelled, failed QC': 30}
    cm.cmd_prepare(prepare_args(labelled))
    assert not ad.read_h5ad('scope.h5ad').uns['communication_prepare']['qc']['qc_pass column']


def test_prepare_skips_a_subset_that_inherits_no_labels(labelled, tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    cm.cmd_prepare(prepare_args(labelled, scope='none', where=json.dumps({'plate': ['no such plate']})))
    assert Path('replicates.txt').read_text() == ''
    with pytest.raises(SystemExit, match='no nucleus'):
        cm.cmd_prepare(prepare_args(labelled, scope='none', where=json.dumps({'plate': ['x']}), own_labels=True))


def test_run_file_names_are_unique():
    names = cm.file_names(['P0 a', 'P0/a', 'P0_a', 'b'])
    assert names == {'P0 a': 'P0_a', 'P0/a': 'P0_a_2', 'P0_a': 'P0_a_3', 'b': 'b'}


def test_a_subset_may_inherit_a_cluster_csv_with_clusters_it_does_not_have(labelled, tmp_path, monkeypatch):
    """The whole data's cluster,label CSV names clusters a subset does not hold: fine for the subset, an error for the
    whole data (a cluster the data does not have is then a mistake in the CSV)."""
    monkeypatch.chdir(tmp_path)
    a = ad.read_h5ad(labelled)
    a.obs['cluster'] = a.obs['cell_type'].map(NUMBERS)
    a.write_h5ad('clustered.h5ad')
    pd.DataFrame({'cluster': ['0', '1', '2', '9'], 'label': ['A', 'B', 'C', 'Z']}).to_csv('labels.csv', index=False)
    plate1 = json.dumps({'plate': ['plate1']})
    cm.cmd_prepare(prepare_args('clustered.h5ad', scope='p1', where=plate1, labels_csv='labels.csv'))
    assert Path('replicates.txt').read_text() == 'plate1\tplate1\n'
    assert set(ad.read_h5ad('scope.h5ad').obs['label_p1'].dropna()) == {'A', 'B', 'C'}
    with pytest.raises(SystemExit, match=r"clusters not in 'cluster': \['9'\]"):
        cm.cmd_prepare(prepare_args('clustered.h5ad', labels_csv='labels.csv'))
    # a subset none of whose clusters or barcodes the inherited CSV names is skipped, not an error
    pd.DataFrame({'cluster': ['9'], 'label': ['Z']}).to_csv('other.csv', index=False)
    pd.DataFrame({'barcode': ['no such nucleus'], 'label': ['Z']}).to_csv('barcodes.csv', index=False)
    for csv in ('other.csv', 'barcodes.csv'):
        cm.cmd_prepare(prepare_args('clustered.h5ad', scope='p1', where=plate1, labels_csv=csv))
        assert Path('replicates.txt').read_text() == ''
    with pytest.raises(SystemExit, match='no barcode matches'):      # the subset's own CSV must match
        cm.cmd_prepare(prepare_args('clustered.h5ad', scope='p1', where=plate1, labels_csv='barcodes.csv',
                                    own_labels=True))


def test_a_numeric_subset_rule_picks_the_same_nuclei_as_the_clusters_stage():
    """A rule age: 31 on a float column selects the 31.0 nuclei, as in the clusters stage (subset.select)."""
    from core.subsets import select
    obs = pd.DataFrame({'age': [31.0, 31.0, 5.0, 147.0]}, index=list('abcd'))
    for rule in ({'age': 31}, {'age': [31]}, {'age': ['31']}):
        picked = cm.scope_mask(obs, 'mature', rule)
        assert picked.tolist() == [True, True, False, False]
        assert picked.tolist() == select(obs, {c: v if isinstance(v, list) else [v] for c, v in rule.items()}).tolist()
    with pytest.raises(SystemExit, match="no column 'stage'"):
        cm.scope_mask(obs, 'mature', {'stage': ['adult']})


def test_names_such_as_na_are_read_back_as_names(tmp_path):
    """A replicate or group called 'NA' or 'null' keeps its name; only empty cells are missing."""
    pd.DataFrame({'replicate': ['NA', 'null'], 'source': ['NA', 'B'], 'target': ['C', 'None'],
                  'specificity_rank': [0.1, None]}).to_csv(tmp_path / 't.csv', index=False)
    t = pd.read_csv(tmp_path / 't.csv', **cm.READ)
    assert t['replicate'].tolist() == ['NA', 'null'] and t['source'].tolist() == ['NA', 'B']
    assert t['target'].tolist() == ['C', 'None'] and pd.isna(t['specificity_rank'].iloc[1])


@pytest.mark.parametrize('column', ['plate', 'subset', 'source', 'edge', 'edge_rule'])
def test_compare_within_may_not_name_the_replicate_or_a_table_column(labelled, tmp_path, monkeypatch, column):
    monkeypatch.chdir(tmp_path)
    with pytest.raises(SystemExit, match='not the replicate column'):
        cm.cmd_prepare(prepare_args(labelled, compare_within=column))


def test_a_subset_file_gets_the_whole_data_clusters_for_an_inherited_cluster_csv(labelled, tmp_path, monkeypatch):
    """In a full run a subset's AnnData has cluster_<subset> only: the whole data's clusters come from its AnnData."""
    monkeypatch.chdir(tmp_path)
    whole = ad.read_h5ad(labelled)
    whole.obs['cluster'] = whole.obs['cell_type'].map(NUMBERS)
    whole.write_h5ad('whole.h5ad')
    sub = whole[whole.obs['plate'] == 'plate1'].copy()
    sub.obs['cluster_p1'] = '7'                             # the subset's own clusters mean something else
    del sub.obs['cluster']
    sub.write_h5ad('sub.h5ad')
    pd.DataFrame({'cluster': ['0', '1', '2'], 'label': ['A', 'B', 'C']}).to_csv('labels.csv', index=False)
    with pytest.raises(SystemExit, match="no 'cluster' column"):
        cm.cmd_prepare(prepare_args('sub.h5ad', scope='p1', labels_csv='labels.csv'))
    cm.cmd_prepare(prepare_args('sub.h5ad', scope='p1', labels_csv='labels.csv', whole_data='whole.h5ad'))
    scope = ad.read_h5ad('scope.h5ad')
    expected = sub.obs['cell_type'].where(sub.obs['cell_type'].isin(['A', 'B', 'C']))
    assert scope.obs['label_p1'].astype(object).where(scope.obs['label_p1'].notna()).equals(expected.astype(object))
    assert 'cluster' not in scope.obs.columns               # used for the labels only, not written


def test_prepare_refuses_labelled_nuclei_without_a_replicate(labelled, tmp_path, monkeypatch):
    """A labelled nucleus with no replicate would be a replicate 'nan' of its own; unlabelled ones are left out, also
    from the compare_within check (two without a plate, one with plate1 but age P2). A labelled nucleus without a
    compare_within value is refused."""
    monkeypatch.chdir(tmp_path)
    a = ad.read_h5ad(labelled)
    a.obs['plate'] = a.obs['plate'].astype(str)
    a.obs['age'] = a.obs['plate'].map({'plate1': 'P1', 'plate2': 'P2'})
    a.obs.loc[a.obs_names[:2], 'plate'] = ''                      # unlabelled (the first 20 have no label)
    a.obs.loc[a.obs_names[:2], 'age'] = ['P1', 'P2']
    a.obs.loc[a.obs_names[2], ['plate', 'age']] = ['plate1', 'P2']
    a.write_h5ad('one.h5ad')
    cm.cmd_prepare(prepare_args('one.h5ad', compare_within='age'))
    a.obs['age'] = a.obs['age'].astype(str)
    a.obs.loc[a.obs_names[-1], 'age'] = ''                         # labelled
    a.write_h5ad('no_age.h5ad')
    with pytest.raises(SystemExit, match=r"'age' \(compare_within: .*\) has 1 missing values"):
        cm.cmd_prepare(prepare_args('no_age.h5ad', compare_within='age'))
    a.obs['plate'] = a.obs['plate'].astype(str)                    # write_h5ad made it categorical again
    a.obs.loc[a.obs_names[-1], 'plate'] = 'nan'                   # labelled
    a.write_h5ad('two.h5ad')
    with pytest.raises(SystemExit, match=r"'plate' \(the replicate\) has 1 missing values in scope whole data"):
        cm.cmd_prepare(prepare_args('two.h5ad'))


def test_compare_within_must_be_one_value_per_replicate(labelled, tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    with pytest.raises(SystemExit, match='more than one value'):
        cm.cmd_prepare(prepare_args(labelled, compare_within='sample'))


def test_finish_takes_compare_within_from_labelled_nuclei_that_pass_qc(labelled, tmp_path, monkeypatch):
    """A labelled nucleus that failed QC is not in any run, so its compare_within value is not the replicate's."""
    monkeypatch.chdir(tmp_path)
    a = ad.read_h5ad(labelled)
    a.obs['age'] = a.obs['plate'].astype(str).map({'plate1': 'P1', 'plate2': 'P2'})
    a.obs['qc_pass'] = True
    last = a.obs_names[(a.obs['plate'].astype(str) == 'plate1').to_numpy()][-1]     # last: it would win the dict
    a.obs.loc[last, ['age', 'qc_pass']] = ['X', False]
    a.write_h5ad('in.h5ad')
    cm.cmd_prepare(prepare_args('in.h5ad', compare_within='age'))
    rng = np.random.default_rng(2)
    Path('runs').mkdir()
    for rep in ('plate1', 'plate2'):
        liana_rows(rep, rng).to_csv(f'runs/liana_{rep}.csv.gz', index=False)
    resource().to_csv('resource.csv', index=False)
    settings = {'communication_edges': 'rank', 'communication_min_nuclei': 20, 'communication_top_n': 5,
                'communication_expr_prop': 0.05, 'communication_n_perms': 100, 'seed': 444}
    cm.cmd_finish(SimpleNamespace(adata='scope.h5ad', runs='runs', group_sizes='group_sizes.csv',
                                  resource='resource.csv', adjacency='', edges='rank', top_n=5, compare_within='age',
                                  subset_name='all', record='communication', seed=444,
                                  settings=json.dumps(settings), out='out.h5ad'))
    inter = pd.read_csv('interactions.csv.gz', dtype=cm.NAMES)
    assert dict(inter[['replicate', 'age']].drop_duplicates().itertuples(index=False)) == {'plate1': 'P1',
                                                                                          'plate2': 'P2'}


@pytest.mark.parametrize('names', ['letters', 'numbers'])
def test_finish_writes_tables_workbook_record_and_the_report(names, request, tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    name = (lambda g: g) if names == 'letters' else NUMBERS.get
    cm.cmd_prepare(prepare_args(request.getfixturevalue('labelled' if names == 'letters' else 'numbered')))
    rng = np.random.default_rng(2)
    Path('runs').mkdir()
    for rep in ('plate1', 'plate2'):
        rows = liana_rows(rep, rng, groups=[name(g) for g in GROUPS])
        rows.loc[rows.index[:30], ['cellphone_pvals', 'specificity_rank']] = [0.0, 0.003]   # a tied block
        rows.to_csv(f'runs/liana_{rep}.csv.gz', index=False)
    resource().to_csv('resource.csv', index=False)
    pd.DataFrame({'group_a': [name('A')], 'group_b': [name('B')], 'relation': ['distant']}).to_csv('adj.csv',
                                                                                                  index=False)
    settings = {'communication_edges': 'below_tie', 'communication_min_nuclei': 20, 'communication_top_n': 5,
                'communication_expr_prop': 0.05, 'communication_n_perms': 100, 'seed': 444}
    args = SimpleNamespace(adata='scope.h5ad', runs='runs', group_sizes='group_sizes.csv', resource='resource.csv',
                           adjacency='adj.csv', edges='below_tie', top_n=5, compare_within='', subset_name='all',
                           record='communication', seed=444, settings=json.dumps(settings), out='out.h5ad')
    cm.cmd_finish(args)
    inter = pd.read_csv('interactions.csv.gz', dtype=cm.NAMES)
    assert list(inter.columns[:6]) == ['subset', 'replicate', 'source', 'target', 'ligand', 'receptor']
    assert inter.loc[inter['specificity_rank'] == 0.003, 'edge'].eq(False).all()      # the tied block is not an edge
    a_to_b = (inter['source'] == name('A')) & (inter['target'] == name('B')) & (inter['type'] == 'Cell-Cell Contact')
    assert (inter.loc[a_to_b, 'caveat'] == 'contact, not adjacent').all()
    assert set(inter['tested_in']) == {2}
    reps = pd.read_csv('replicates.csv.gz')
    assert list(reps.columns) == ['subset', 'replicate', *cm.REPLICATE_COLUMNS]       # the names prepare reserves
    assert tuple(inter.columns[2:2 + len(cm.INTERACTION_FIRST)]) == cm.INTERACTION_FIRST
    assert reps['edge_cutoff'].tolist() == [0.003, 0.003] and reps['tied_at_cutoff'].tolist() == [30, 30]
    # the info tab shows this scope's compare_within (a subset's own value may replace the run's setting)
    info = pd.read_excel('communication.xlsx', sheet_name='info').set_index('setting')['value']
    assert info['compare within'] == 'none'
    out = ad.read_h5ad('out.h5ad')
    rec = out.uns['communication']
    assert rec['labels_column'] == 'cell_type' and rec['resource_pairs'] == 12
    # the adjacency file was used without the setting: the Methods list its caveat
    assert rec['adjacency_used'] and 'contact, not adjacent' in communication_report.page.caveat_text(rec)
    assert 'communication_prepare' not in out.uns
    Path('tables').mkdir()
    for t in ('interactions', 'replicates', 'groups'):
        Path(f'{t}.csv.gz').rename(f'tables/{t}.csv.gz')
    communication_report.main(['--adata', 'out.h5ad', '--tables', 'tables'])
    html = Path('communication_report.html').read_text()
    assert 'Communication report' in html and 'LIANA+' in html and 'id="panel-pathways"' in html
    tables = {t: pd.read_csv(f'tables/{t}.csv.gz', dtype=cm.NAMES) for t in ('interactions', 'replicates', 'groups')}
    payload = communication_report.page.build_payload(out, tables, communication_report.page.plain(dict(rec)), 5)
    assert all(payload['per'][r]['groups'] == [name(g) for g in GROUPS] for r in payload['replicates'])
    # one view per type: their edges add up to all edges; a resource without types has no Type list.
    # The test runs have no edges (tied block), so every second interaction is made an edge for this check.
    assert payload['has']['type'] and payload['types'][:2] == ['contact', 'secreted'] and 'id="itype"' in html
    inter = tables['interactions']
    with_edges = dict(tables, interactions=inter.assign(edge=np.arange(len(inter)) % 2 == 0))
    typed = communication_report.page.build_payload(out, with_edges, communication_report.page.plain(dict(rec)), 5)
    for r in typed['replicates']:
        views = typed['per'][r]['views']
        for ev in ('all', 'research'):
            assert views[ev]['n_edges'] > 0
            assert sum(views[f'{ev}|{t}']['n_edges'] for t in typed['types']) == views[ev]['n_edges']
    # no type column, or only one type: no Type list
    # (an all-empty type column is 'no type' in the table, still with no Type list)
    for inter in (tables['interactions'].drop(columns='type'), tables['interactions'].assign(type='ECM-Receptor'),
                  tables['interactions'].assign(type=np.nan)):
        plain_payload = communication_report.page.build_payload(out, dict(tables, interactions=inter),
                                                                 communication_report.page.plain(dict(rec)), 5)
        assert not plain_payload['has']['type'] and plain_payload['types'] == []
        assert not any('|' in k for r in plain_payload['replicates'] for k in plain_payload['per'][r]['views'])
        if 'type' in plain_payload['cols']:
            assert len({row[plain_payload['cols'].index('type')] for row in plain_payload['table']}) == 1
    # made again from the outputs with other display rules (no LIANA re-run)
    communication_report.main(['--adata', 'out.h5ad', '--tables', 'tables', '--out', 'again.html', '--top-n', '3',
                               '--top-share', '0.25', '--min-pathway', '1', '--top-pairs', '2'])
    again = communication_report.page.build_payload(out, tables, communication_report.page.plain(dict(rec)), 3,
                                                    0.25, 1, 2)
    assert again['top_share'] == 0.25 and again['min_pathway'] == 1 and Path('again.html').exists()
    pathways = [p for r in again['replicates'] for p in again['per'][r]['views']['all'].get('pw', {}).values()]
    assert all(len(p['lr']) <= 2 for p in pathways)
    # the table: the top 3 of each pairing, and the top 3 of each type in each pairing (the Type list's view)
    col = {c: again['cols'].index(c) for c in again['cols']}
    assert all(min(row[col['rank_in_pairing']], row[col['rank_in_type']]) <= 3 for row in again['table'])
    full = tables['interactions'].assign(type=communication_report.page.type_labels(tables['interactions']['type']))
    per_type = full.groupby(['replicate', 'source', 'target', 'type'])['specificity_rank'].rank(method='min') <= 3
    assert per_type.sum() == sum(row[col['rank_in_type']] <= 3 for row in again['table'])
    # the display limit (3) is not the run's communication_top_n (5), which top_n_in counts
    agreement = dict(communication_report.page.methods(communication_report.page.plain(dict(rec)), again))[
        'Replicate agreement (n of N)']
    assert again['top_n_run'] == 5 and any("pairing's top 5 (communication_top_n of the run)" in t for t in agreement)


def test_methods_list_only_the_caveats_the_run_could_give():
    """contact, not adjacent: needs the adjacency table and the resource's type; the other two need their resource
    columns. With none, the text says so."""
    page = communication_report.page
    rec = {'settings': {'communication_adjacency': 'adjacency.csv'},
           'resource_columns': ['type', 'type check', 'connectomedb rejected']}
    text = page.caveat_text(rec)
    assert all(c in text for c in ('contact, not adjacent', 'type disputed', 'connectomeDB rejected'))
    text = page.caveat_text({'settings': {}, 'resource_columns': ['type', 'connectomedb rejected subunit pair']})
    assert 'contact, not adjacent' not in text and 'type disputed' not in text and 'connectomeDB rejected' in text
    text = page.caveat_text({'settings': {}, 'adjacency_used': False, 'resource_columns': ['type']})
    assert 'contact, not adjacent' not in text
    text = page.caveat_text({'settings': {'communication_adjacency': 'a.csv'}, 'resource_columns': []})
    assert text.startswith('Caveats: none checked:') and 'no type column' in text and 'adjacency' not in text


def test_communication_records_the_rank_cutoff_for_the_methods():
    page = communication_report.page
    payload = {'top_share': 0.1, 'top_n_run': 5, 'min_pathway': 10, 'top_pairs': 8, 'weak': [], 'types': [],
               'top_n': 5, 'has': {'uptake': False, 'evidence': False, 'type': False}}
    rec = {'settings': {'communication_edges': 'rank', 'communication_min_nuclei': 60}, 'replicate': 'pool',
           'labels_source': 'obs column x', 'resource': 'r.csv', 'resource_pairs': 10, 'resource_columns': []}
    rule = dict(page.methods({**rec, 'rank_cutoff': 0.02}, payload))['The edge rule']
    assert any('specificity_rank below 0.02' in x for x in rule)
    rule = dict(page.methods(rec, payload))['The edge rule']             # an older record: the v2.0.0 value
    assert any(f'specificity_rank below {cm.RANK_CUTOFF:g}' in x for x in rule)


def test_type_labels_are_short_and_name_a_missing_type():
    page = communication_report.page
    labels = page.type_labels(pd.Series(['Secreted Signaling', None, 'Non-protein Signaling', 'Cell-Cell Contact', '']))
    assert labels.tolist() == ['secreted', 'no type', 'Non-protein Signaling', 'contact', 'no type']
    assert page.type_order(labels) == ['contact', 'secreted', 'Non-protein Signaling', 'no type']
    # numbers as types are text (the Type list joins them); NaN stays 'no type'
    assert page.type_labels(pd.Series([1, 2, np.nan])).tolist() == ['1.0', '2.0', 'no type']
    assert page.type_labels(pd.Series(['1', '2', None])).tolist() == ['1', '2', 'no type']


def test_databases_come_from_the_resource_columns():
    res = pd.DataFrame({'ligand': ['A', 'B', 'C'], 'receptor': ['R', 'S', 'T'],
                        'in': ['CellChatDB v2', 'CellChatDB v2; connectomeDB2020', ''],
                        'location source': ['', 'OmniPath', ''], 'orthologs': ['', '', '']})
    assert cm.databases(res) == ['CellChatDB v2', 'OmniPath', 'connectomeDB2020']
    assert cm.databases(res[['ligand', 'receptor']]) == []


def test_databases_of_a_read_resource_leave_out_empty_columns(tmp_path):
    """read_resource turns empty cells into NaN: an empty orthologs column (a human build) names no HCOP."""
    path = tmp_path / 'res.csv'
    pd.DataFrame({'ligand': ['A', 'B'], 'receptor': ['R', 'S'], 'in': ['CellChatDB v2', ''],
                  'location source': ['', ''], 'orthologs': ['', '']}).to_csv(path, index=False)
    assert cm.databases(cm.read_resource(path)) == ['CellChatDB v2']


def test_the_pathway_list_is_the_same_in_every_replicate_and_view():
    from reports import communication_page as cp
    row = dict(source='A', target='B', ligand='L', receptor='R', specificity_rank=0.001, edge=True, uptake=False,
               evidence='research', caveat='')
    inter = pd.DataFrame([{**row, 'replicate': 'p1', 'pathway': 'LAMININ'}] * 3
                         + [{**row, 'replicate': 'p2', 'pathway': 'WNT'}] * 3
                         + [{**row, 'replicate': 'p2', 'pathway': 'LAMININ'}])
    listed = cp.listed_pathways(inter, min_pathway=3)
    assert listed == ['LAMININ', 'WNT']
    has = {'evidence': True, 'pathway': True, 'uptake': False}
    v = cp.view(inter[inter['replicate'] == 'p2'], ['A', 'B'], has, 3, 5, listed)
    assert set(v['pw']) == {'LAMININ', 'WNT'} and v['pw']['LAMININ']['n'] == 1      # below 3 here, still listed
    v1 = cp.view(inter[inter['replicate'] == 'p1'], ['A', 'B'], has, 3, 5, listed)
    assert v1['pw']['WNT'] == {'m': None, 'n': 0,           # no matrix: the page fills zeros
                                'median': None, 'breadth': None, 'lr': []}
    assert v1['orders']['size'] == ['LAMININ', 'WNT'] and v1['orders']['specificity'][-1] == 'WNT'   # no edge: last


def test_type_file_names_never_clash():
    from reports.communication_page import file_names
    assert file_names(['contact', 'A/B', 'A B', 'A-B', '!!']) == {
        'contact': 'contact', 'A/B': 'A-B', 'A B': 'A-B-2', 'A-B': 'A-B-3', '!!': 'type'}
    assert file_names(['A-B-2', 'A/B', 'A B']) == {'A-B-2': 'A-B-2', 'A/B': 'A-B', 'A B': 'A-B-3'}
