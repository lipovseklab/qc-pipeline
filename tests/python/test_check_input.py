"""bin/check_input.py: the input AnnData check that runs before every step that reads the input."""
import subprocess
import sys
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
import scipy.sparse as sp

SCRIPT = Path(__file__).resolve().parents[2] / 'bin' / 'check_input.py'


def make(tmp_path, spoil=None):
    rng = np.random.default_rng(0)
    genes = ['mt-Co1', 'mt-Nd1'] + [f'Gene{i}' for i in range(18)]
    obs = pd.DataFrame({'plate': ['B1'] * 5 + ['B2'] * 5, 'sample': ['s1'] * 10,
                        'tscp_count': 100, 'mread_count': 200, 'gene_count': 50},
                       index=[f'bc{i}' for i in range(10)])
    a = ad.AnnData(X=sp.csr_matrix(rng.poisson(2, (10, 20)).astype(np.float32)), obs=obs,
                   var=pd.DataFrame(index=genes))
    if spoil:
        spoil(a)
    path = tmp_path / 'in.h5ad'
    a.write_h5ad(path)
    return path


def run(path, *extra):
    return subprocess.run([sys.executable, str(SCRIPT), '--adata', str(path), '--step', 'qc', *extra],
                          capture_output=True, text=True, cwd=path.parent)


QC = ['--columns', 'plate,sample,tscp_count,mread_count,gene_count', '--mito']


def test_a_good_input_passes(tmp_path):
    r = run(make(tmp_path), *QC)
    assert r.returncode == 0, r.stderr
    assert 'check: passed' in (tmp_path / 'input_check.txt').read_text()


def test_every_problem_is_listed_at_once(tmp_path):
    def spoil(a):
        a.X = sp.csr_matrix(np.log1p(a.X.toarray()))
        a.var_names = [g.upper() for g in a.var_names]
        a.obs_names = ['bc0', 'bc0'] + list(a.obs_names[2:])
        del a.obs['plate']
    r = run(make(tmp_path, spoil=spoil), *QC)
    assert r.returncode == 1
    for text in ('occur more than once', "no column 'plate'", 'not whole numbers', 'starts with mt-'):
        assert text in r.stderr
    assert 'check: FAILED' in (tmp_path / 'input_check.txt').read_text()


def test_counts_are_read_where_the_step_reads_them(tmp_path):
    # outliers read .raw: normalised X with raw counts in .raw passes
    def raw(a):
        a.raw = a.copy()
        a.X = sp.csr_matrix(np.log1p(a.X.toarray()))
    path = make(tmp_path, spoil=raw)
    assert run(path, '--counts', 'raw', '--mito').returncode == 0
    assert run(path, '--counts', 'x').returncode == 1


def test_empty_values_in_a_needed_column(tmp_path):
    def gap(a):
        a.obs['sample'] = a.obs['sample'].astype(object)
        a.obs.iloc[0, a.obs.columns.get_loc('sample')] = None
    r = run(make(tmp_path, spoil=gap), '--columns', 'sample')
    assert r.returncode == 1 and 'empty values' in r.stderr


def test_column_layout_and_blank_text(tmp_path):
    def csc_and_blank(a):
        a.X = sp.csc_matrix(a.X)
        a.obs['plate'] = a.obs['plate'].astype(str)
        a.obs.iloc[0, a.obs.columns.get_loc('plate')] = 'nan'      # a plain-string write of a missing value
    r = run(make(tmp_path, spoil=csc_and_blank), *QC)
    assert r.returncode == 1 and "obs['plate'] has 1 empty values" in r.stderr
    assert 'not whole numbers' not in r.stderr                     # CSC counts read and accepted


def test_normalised_csc_counts_are_caught(tmp_path):
    def csc_log(a):
        a.X = sp.csc_matrix(np.log1p(a.X.toarray()))
    r = run(make(tmp_path, spoil=csc_log), *QC)
    assert r.returncode == 1 and 'not whole numbers' in r.stderr


def test_every_count_problem_is_listed(tmp_path):
    def spoil(a):
        X = a.X.toarray()
        X[0, 0], X[1, 1], X[2, 2] = np.nan, -1, 0.5
        a.X = sp.csr_matrix(X)
    r = run(make(tmp_path, spoil), *QC)
    assert r.returncode == 1
    for text in ('not finite', 'negative values', 'not whole numbers'):
        assert text in r.stderr, text


def test_no_count_matrix_is_reported(tmp_path):
    path = tmp_path / 'in.h5ad'
    obs = pd.DataFrame({'plate': ['B1', 'B2']}, index=['bc0', 'bc1'])
    ad.AnnData(obs=obs, var=pd.DataFrame(index=['mt-Co1', 'Gene1'])).write_h5ad(path)
    r = run(path, '--columns', 'plate,sample', '--mito')
    assert r.returncode == 1 and 'Traceback' not in r.stderr, r.stderr
    assert 'no count matrix' in r.stderr and "'sample'" in r.stderr


def test_counts_layer_read_in_blocks(tmp_path):
    def spoil(a):
        a.layers['counts'] = a.X.copy()
        a.X = sp.csr_matrix(a.X.multiply(0.5))          # normalised X; the counts layer is raw
    r = run(make(tmp_path, spoil), '--counts', 'raw_or_layer')
    assert r.returncode == 0, r.stderr
    assert "counts read from: layers['counts']" in (tmp_path / 'input_check.txt').read_text()


def test_qc_with_raw_still_needs_x(tmp_path):
    def raw_only(a):
        a.raw = a.copy()
        a.X = None
    path = make(tmp_path, spoil=raw_only)
    r = run(path, '--counts', 'raw', '--mito')
    assert r.returncode == 1 and 'later steps read X' in r.stderr, r.stderr
    # a cNMF input may hold its counts in .raw only
    r = subprocess.run([sys.executable, str(SCRIPT), '--adata', str(path), '--step', 'cnmf', '--counts', 'raw_or_layer'],
                       capture_output=True, text=True, cwd=path.parent)
    assert r.returncode == 0, r.stderr
