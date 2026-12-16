"""bin/core/contracts.py and bin/check_contract.py: what each stage needs in the AnnData it starts from."""
import re
import subprocess
import sys
from pathlib import Path

import anndata as ad
import h5py
import numpy as np
import pandas as pd
import pytest
import scipy.sparse as sp
import yaml

from core import contracts, species

ROOT = Path(__file__).resolve().parents[2]

SCRIPT = ROOT / 'bin' / 'check_contract.py'
GENES = ['mt-Co1', 'mt-Nd1', 'Rn45s', 'Rpl3', 'Hba-a1'] + [f'Gene{i}' for i in range(15)]
CELL_TYPE = {'whole data': ['cell_type']}     # communication: the whole data labelled by obs['cell_type']


def make(tmp_path, spoil=None, n=12):
    rng = np.random.default_rng(0)
    obs = pd.DataFrame({'plate': ['B1', 'B2'] * (n // 2), 'sample': ['s1'] * n, 'pool': ['p1', 'p2', 'p3'] * (n // 3),
                        'tscp_count': 100, 'mread_count': 200, 'gene_count': 50, 'pct_mito': 0.1, 'pct_rrna': 0.2,
                        'doublet': 'singlet', 'cluster_qc': ['0', '1'] * (n // 2)},
                       index=[f'bc{i}' for i in range(n)])
    a = ad.AnnData(X=sp.csr_matrix(rng.poisson(2, (n, len(GENES))).astype(np.float32)), obs=obs,
                   var=pd.DataFrame(index=GENES))
    a.obsm['X_projection_qc'] = rng.normal(size=(n, 2))
    if spoil:
        spoil(a)
    path = tmp_path / 'in.h5ad'
    a.write_h5ad(path)
    return path


def check(path, stage, **kw):
    kw.setdefault('batch', 'plate')
    kw.setdefault('sample', 'sample')
    with h5py.File(path, 'r') as f:
        return contracts.check(f, stage, contracts.Inputs(**kw))


MOUSE = species.load('mouse')


def test_a_good_qc_input_passes(tmp_path):
    r = check(make(tmp_path), 'qc', species=MOUSE)
    assert r.ok, r.problems
    assert any(line.startswith('mito genes (mouse): 2') for line in r.found)


def test_every_problem_is_listed_at_once(tmp_path):
    def spoil(a):
        a.obs = a.obs.drop(columns=['sample'])
        a.X = a.X * 0.5
        a.var_names = [g.replace('mt-', 'x-') for g in a.var_names]
    r = check(make(tmp_path, spoil), 'qc', species=MOUSE)
    text = ' '.join(r.problems)
    assert "'sample'" in text and 'not whole numbers' in text and 'no mitochondrial genes' in text


def test_rrna_genes_are_needed_only_with_an_rrna_cap(tmp_path):
    path = make(tmp_path, lambda a: setattr(a, 'var_names', [g.replace('Rn45s', 'Other') for g in a.var_names]))
    assert any('nuclear rRNA' in p for p in check(path, 'qc', species=MOUSE).problems)
    assert check(path, 'qc', species=MOUSE, rrna_max=0).ok


def test_gene_ids_with_a_symbols_column(tmp_path):
    def spoil(a):
        a.var['symbol'] = list(a.var_names)
        a.var_names = [f'ENSMUSG{i:011d}' for i in range(a.n_vars)]
    path = make(tmp_path, spoil)
    assert not check(path, 'qc', species=MOUSE).ok
    assert check(path, 'qc', species=MOUSE, gene_symbols='symbol').ok


def test_qc_needs_the_metric_columns(tmp_path):
    # the v1 QC code in the qc stage plots reads, transcripts and genes per nucleus
    path = make(tmp_path, lambda a: setattr(a, 'obs', a.obs.drop(columns='tscp_count')))
    assert any("'tscp_count'" in p for p in check(path, 'qc', species=MOUSE).problems)


def test_outliers_needs_the_qc_columns_and_map(tmp_path):
    def spoil(a):
        a.obs = a.obs.drop(columns=['doublet', 'pct_rrna'])
        del a.obsm['X_projection_qc']
    r = check(make(tmp_path, spoil), 'outliers')
    text = ' '.join(r.problems)
    assert "'doublet'" in text and "'pct_rrna'" in text and "'X_projection_qc'" in text
    assert any('ambient' in w for w in r.warnings)


def test_doublets_needs_the_hvgs_and_the_unit_but_not_the_calls(tmp_path):
    def no_calls(a):
        a.obs = a.obs.drop(columns=['doublet'])
    path = make(tmp_path, no_calls)
    r = check(path, 'doublets', doublet_unit='well')
    text = ' '.join(r.problems)
    assert "'highly_variable_qc'" in text and "'well'" in text and "'doublet'" not in text

    def with_hvgs(a):
        no_calls(a)
        a.var['highly_variable_qc'] = True
    assert check(make(tmp_path, with_hvgs), 'doublets').ok


def test_outliers_uses_the_metric_names_given(tmp_path):
    path = make(tmp_path, lambda a: setattr(a, 'obs', a.obs.rename(columns={'mread_count': 'n_reads'})))
    assert not check(path, 'outliers').ok
    metrics = {'reads': 'n_reads', 'transcripts': 'tscp_count', 'genes': 'gene_count'}
    assert check(path, 'outliers', metrics=metrics).ok


def test_clusters_without_qc_pass_uses_every_nucleus(tmp_path):
    r = check(make(tmp_path), 'clusters')
    assert r.ok
    assert any('qc_pass' in w for w in r.warnings)


@pytest.mark.parametrize('stage', ['clusters', 'programmes', 'communication'])
def test_qc_pass_is_optional_for_the_stages_after_outliers(stage):
    """Clusters, programmes and communication keep the nuclei that pass QC: without qc_pass, a launch warning."""
    assert 'qc_pass' in contracts.needs(stage, contracts.Inputs(batch='plate', sample='sample'))['optional']


def test_clusters_need_no_qc_clusters_but_need_a_named_dispersion_column(tmp_path):
    path = make(tmp_path, lambda a: a.obs.drop(columns=['cluster_qc'], inplace=True))
    r = check(path, 'clusters')
    assert r.ok and not any('cluster_qc' in w for w in r.warnings)    # the stage makes its own dispersion groups
    assert not check(path, 'clusters', settings_obs={'dispersion groups': 'cell_type'}).ok


def test_clusters_check_the_dispersion_column_for_presence_only(tmp_path):
    """Blank values are checked per scope by clusters.py prepare: an empty group name, or no label for a nucleus
    outside the run, does not stop the launch. A column that another setting also names keeps its value check."""
    def labels(a):
        a.obs['qc_pass'] = [False] + [True] * (a.n_obs - 1)
        a.obs['cell_type'] = [None] + [''] * 5 + ['HC'] * (a.n_obs - 6)
    path = make(tmp_path, labels)
    assert check(path, 'clusters', settings_obs={'dispersion groups': 'cell_type'}).ok
    assert not check(path, 'clusters', settings_obs={'dispersion groups': 'cell_type',
                                                     'describe column': 'cell_type'}).ok


def as_stage_output(a):
    """As the clusters stage writes it: counts in layers['counts'], X log-normalised."""
    a.layers['counts'] = a.X.copy()
    log_norm(a)


def test_programmes_names_follow_the_scope(tmp_path):
    def spoil(a):
        as_stage_output(a)
        a.obs['cluster_mature'] = ['a', 'b'] * 5 + [None, None]
        a.obsm['X_basis_mature'] = np.zeros((a.n_obs, 3))
        a.obsm['X_projection_mature'] = np.zeros((a.n_obs, 2))
        a.var['highly_variable_mature'] = True
    path = make(tmp_path, spoil)
    r = check(path, 'programmes', scope='mature')
    assert r.ok, r.problems
    assert any('empty for 2 nuclei' in w for w in r.warnings)
    whole = ' '.join(check(path, 'programmes').problems)
    assert "'cluster'" in whole and "'X_basis'" in whole



def test_a_programmes_start_checks_every_scope(tmp_path):
    def spoil(a):
        as_stage_output(a)
        for s in ('', '_coastal'):
            a.obs[f'cluster{s}'] = ['a', 'b'] * (a.n_obs // 2)
            a.obsm[f'X_basis{s}'] = np.zeros((a.n_obs, 3))
            a.obsm[f'X_projection{s}'] = np.zeros((a.n_obs, 2))
        a.var['highly_variable'] = True
    path = make(tmp_path, spoil)
    problems = ' '.join(check(path, 'programmes', subsets=['coastal']).problems)
    assert "'highly_variable_coastal'" in problems and "'cluster'" not in problems     # the subset's HVGs are missing
    assert check(path, 'programmes', subsets=['coastal'], hvgs_given=True).ok       # a gene list needs no HVGs
    r = check(path, 'programmes', settings_obs={'order column': 'season'})
    assert "'season'" in ' '.join(r.problems)


def test_a_programmes_start_needs_log_normalised_x(tmp_path):
    # the marker and programme genes and the scores read X: raw counts there would give wrong lists, silently
    def spoil(a):
        a.obs['cluster'] = ['a', 'b'] * (a.n_obs // 2)
        a.obsm['X_basis'] = np.zeros((a.n_obs, 3))
        a.obsm['X_projection'] = np.zeros((a.n_obs, 2))
        a.var['highly_variable'] = True
    r = check(make(tmp_path, spoil), 'programmes')
    assert 'raw counts' in ' '.join(r.problems)

    def logged_without_counts(a):          # log-normalised X, but no raw counts anywhere else
        spoil(a)
        log_norm(a)
    problems = check(make(tmp_path, logged_without_counts), 'programmes').problems
    assert problems == ["the programmes stage reads raw counts from layers['counts'] or .raw, and "
                        f"{contracts.LOG_NORM}: put the raw counts in layers['counts']"]


def log_norm(a, base=None):
    x = np.asarray(a.X.toarray())
    x = x / x.sum(axis=1, keepdims=True) * 1e4
    a.X = sp.csr_matrix(np.log1p(x) if base is None else np.log1p(x) / np.log(base))


def test_communication_accepts_natural_log_counts(tmp_path):
    path = make(tmp_path, lambda a: (log_norm(a), a.obs.__setitem__('cell_type', 'A')))
    r = check(path, 'communication', label_options=CELL_TYPE)
    assert r.ok, r.problems
    assert any('natural log1p' in line and '10,000' in line for line in r.found)


@pytest.mark.parametrize('spoil, message', [
    (lambda a: None, 'raw counts'),
    (lambda a: log_norm(a, base=2), 'log2'),
    (lambda a: setattr(a, 'X', a.X * 100.5), 'too large'),
])
def test_communication_refuses_other_scales(tmp_path, spoil, message):
    path = make(tmp_path, lambda a: (spoil(a), a.obs.__setitem__('cell_type', 'A')))
    r = check(path, 'communication', label_options=CELL_TYPE)
    assert any(message in p for p in r.problems), r.problems


def test_communication_needs_a_labels_column(tmp_path):
    path = make(tmp_path, log_norm)
    assert "'cell_type'" in ' '.join(check(path, 'communication', label_options=CELL_TYPE).problems)


def test_communication_with_csv_labels_only(tmp_path):
    """Labels from CSVs only (no column-labelled scope): the stage joins them in later; the contract asks for none."""
    r = check(make(tmp_path, log_norm), 'communication', label_options={})
    assert r.ok, r.problems


def test_communication_labels_per_scope(tmp_path):
    """Each labelled scope needs one of its columns: a subset's own column first, then the whole data's."""
    def labelled(a):
        log_norm(a)
        a.obs['cell_type'] = 'A'
        a.obs['cell_type_mature'] = ['M', ''] * (len(a) // 2)
        a.obs['empty'] = ''
    path = make(tmp_path, labelled)
    r = check(path, 'communication', label_options={'whole data': ['cell_type'],
                                                     'mature': ['cell_type_mature', 'cell_type']})
    assert r.ok, r.problems
    assert any("mature: labels from obs['cell_type_mature'], 6 nuclei" in line for line in r.found)
    r = check(path, 'communication', label_options={'young': ['cell_type_young', 'missing'], 'other': ['empty']})
    assert r.problems == ["young: obs has no labels column 'cell_type_young' or 'missing'",
                          "other: obs['empty'] (labels) is empty for every nucleus"]
    # a subset that takes the whole data's labels and has none is skipped by the stage: a warning only
    r = check(path, 'communication', label_options={'whole data': ['cell_type'], 'other': ['empty']},
              labels_inherited=['other'])
    assert r.ok and any('other' in w and 'skipped' in w for w in r.warnings), (r.problems, r.warnings)


def test_contract_names_are_in_the_column_glossary():
    """Every column the contracts name is described in assets/columns.yaml (the docs glossary)."""
    glossary = yaml.safe_load((ROOT / 'assets' / 'columns.yaml').read_text())
    known = {name.replace('{scope}', '') for group in glossary.values() for name in group}
    inp = contracts.Inputs(batch='batch', sample='sample', replicate='replicate',
                           metrics={'reads': 'reads', 'transcripts': 'transcripts', 'genes': 'genes'},
                           ambient_column='background_fraction')
    for stage in contracts.STAGES:
        need = contracts.needs(stage, inp)
        for name in need['obs'] + need['optional'] + need['obsm'] + need['var']:
            assert name in known, f'{stage}: {name} is not in assets/columns.yaml'


def test_the_command_line_writes_the_report_and_fails(tmp_path):
    path = make(tmp_path, lambda a: setattr(a, 'obs', a.obs.drop(columns=['plate'])))
    r = subprocess.run([sys.executable, str(SCRIPT), '--adata', str(path), '--stage', 'qc', '--batch', 'plate',
                        '--sample', 'sample', '--species', 'mouse'], capture_output=True, text=True, cwd=tmp_path)
    assert r.returncode == 1
    assert "'plate'" in r.stderr
    report = (tmp_path / 'contract_check.txt').read_text()
    assert 'check: FAILED' in report and re.search(r'mito genes \(mouse\): 2', report)


def test_a_species_file_problem_or_a_bad_gtf_is_listed_not_raised(tmp_path):
    path = make(tmp_path)
    gtf = tmp_path / 'exons.gtf'
    gtf.write_text('1\tx\texon\t1\t9\t.\t+\t.\tgene_id "G1";\n')
    r = check(path, 'qc', species=MOUSE, genes_gtf=str(gtf), sample='missing')
    text = ' '.join(r.problems)
    assert 'cannot read its gene records' in text and "'missing'" in text


def test_a_missing_symbols_column_is_one_problem(tmp_path):
    r = check(make(tmp_path), 'qc', species=MOUSE, gene_symbols='symbol')
    assert len(r.problems) == 1 and "'symbol'" in r.problems[0]


def test_log1p_of_raw_counts_is_refused(tmp_path):
    path = make(tmp_path, lambda a: (setattr(a, 'X', sp.csr_matrix(np.log1p(a.X.toarray()))),
                                     a.obs.__setitem__('cell_type', 'A')))
    assert any('not normalised' in p for p in check(path, 'communication', label_options=CELL_TYPE).problems)


def test_duplicate_gene_names_are_found_for_communication(tmp_path):
    def spoil(a):
        log_norm(a)
        a.obs['cell_type'] = 'A'
        a.var_names = ['Gm1', 'Gm1'] + list(a.var_names[2:])
    r = check(make(tmp_path, spoil), 'communication', label_options=CELL_TYPE)
    assert any('more than once' in p for p in r.problems)


def test_outliers_reads_counts_from_x_not_raw(tmp_path):
    # a saved qc AnnData has its counts in X; a non-count .raw (e.g. from the input) must not stop a restart
    def spoil(a):
        a.raw = ad.AnnData(X=a.X * 0.5, var=a.var)
    r = check(make(tmp_path, spoil), 'outliers', doublet_column='doublet', qc_clusters='cluster_qc')
    assert not any('.raw' in p for p in r.problems) and 'counts read from: X' in r.found


def test_a_species_file_without_rrna_needs_an_rrna_cap_of_zero(tmp_path):
    f = tmp_path / 'fish.yaml'
    f.write_text("name: fish\ngene_sets:\n  mito: {prefix: ['mt-']}\n")
    fish = species.load(f)
    path = make(tmp_path)
    assert check(path, 'qc', species=fish, rrna_max=0).ok
    assert check(path, 'qc', species=fish).problems[0].startswith('the fish species file has no rrna gene set')


def test_gtf_and_symbol_column_problems_are_listed_together(tmp_path):
    gtf = tmp_path / 'exons.gtf'
    gtf.write_text('1\tx\texon\t1\t9\t.\t+\t.\tgene_id "G1";\n')
    r = check(make(tmp_path), 'qc', species=MOUSE, genes_gtf=str(gtf), gene_symbols='symbol')
    assert len(r.problems) == 2
    assert sorted(p.split(' ')[0] for p in r.problems) == ['genes_gtf', 'var']


def test_required_names_that_were_not_given_are_problems(tmp_path):
    path = make(tmp_path, log_norm)
    assert 'no column name given for the batch' in check(path, 'outliers', batch=None).problems
    assert any('reads metric' in p for p in check(path, 'outliers', metrics={'genes': 'gene_count'}).problems)


def test_qc_needs_a_species(tmp_path):
    assert any('no species given' in p for p in check(make(tmp_path), 'qc').problems)
    assert check(make(tmp_path), 'clusters').ok           # later stages don't


def test_equal_values_in_every_gene_leave_the_base_unconfirmed():
    """Each nucleus with one value in every gene: every log base gives equal totals, so none is confirmed."""
    rows = np.log1p(np.repeat([[100.0], [100.0]], 100, axis=1))      # normalised to 10,000 over 100 genes
    problems, warnings, _ = contracts.log_normalised_problems(rows)
    assert not problems and 'cannot be confirmed' in warnings[0]


def test_an_empty_x_is_not_called_raw_counts():
    """X with no values (e.g. counts only in a layer): "looks empty", not "raw counts"."""
    problems, _, _ = contracts.log_normalised_problems(np.zeros((5, 40)))
    assert len(problems) == 1 and 'looks empty' in problems[0]


def test_log_thresholds_are_settings():
    rows = np.log1p(np.random.default_rng(0).poisson(3, (50, 40)) / 120 * 1e4)
    assert contracts.log_normalised_problems(rows, log_max=20)[0] == []
    assert 'too large' in contracts.log_normalised_problems(rows, log_max=1)[0][0]


def test_metrics_option_merges_and_checks():
    import check_contract
    assert check_contract.parse_metrics('{"reads": "n_reads"}')['genes'] == 'gene_count'
    for bad in ('[]', '{"reads": ""}', '{"umis": "x"}', 'not json'):
        with pytest.raises(ValueError):
            check_contract.parse_metrics(bad)


def test_gtf_matches_through_the_symbols_column(tmp_path):
    gtf = tmp_path / 'genes.gtf'
    gtf.write_text('MT\tx\tgene\t1\t9\t.\t+\t.\tgene_id "G1"; gene_name "COX1"; gene_biotype "protein_coding";\n')

    def spoil(a):
        a.var['symbol'] = ['COX1'] + [g.replace('mt-', 'x-') for g in a.var_names[1:]]   # mito only through the GTF
        a.var_names = ['G1.1'] + [f'ID{i}' for i in range(1, a.n_vars)]
    r = check(make(tmp_path, spoil), 'qc', species=MOUSE, genes_gtf=str(gtf), gene_symbols='symbol')
    assert any(line.startswith('mito genes (mouse): 1') for line in r.found), r.found


def test_later_stages_need_no_batch_or_sample(tmp_path):
    path = make(tmp_path, lambda a: (log_norm(a), a.obs.__setitem__('cell_type', 'A')))
    assert check(path, 'communication', batch=None, sample=None, label_options=CELL_TYPE).ok
