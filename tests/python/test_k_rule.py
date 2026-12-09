"""Tests of bin/k_rule.py (k rule and GEP reliability): `pytest tests/python`.

Data: simulated here. Merged replicate spectra are written the way cNMF writes them
(<run>/cnmf_tmp/<run>.spectra.k_<k>.merged.df.npz, rows 'iter<i>_topic<j>'), from a known set of programmes.
"""
import hashlib
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / 'bin'))

import k_rule   # noqa: E402

N_GENES, N_ITER, TRUE_K = 300, 20, 4


def programmes(seed=0):
    """TRUE_K distinct programmes, each concentrated on its own block of genes."""
    rng = np.random.default_rng(seed)
    p = rng.gamma(0.3, size=(TRUE_K, N_GENES)) * 0.05
    block = N_GENES // TRUE_K
    for i in range(TRUE_K):
        p[i, i * block:(i + 1) * block] += rng.gamma(2, size=block)
    return p / p.sum(1, keepdims=True)


def write_merged(run_dir, name, k, seed=1):
    """Replicate components for k: the true programmes (with noise); above TRUE_K, random halves of programme 0."""
    rng = np.random.default_rng(seed + k)
    P = programmes()
    rows, index = [], []
    for it in range(N_ITER):
        comps = [P[i] for i in range(min(k, TRUE_K))]
        for _ in range(k - TRUE_K):          # extra components: random halves of a programme, different each run
            mask = rng.random(N_GENES) < 0.5
            comps.append(P[0] * mask + 1e-6)
        for j, c in enumerate(comps):
            rows.append(c * rng.lognormal(0, 0.05, N_GENES))
            index.append(f'iter{it}_topic{j + 1}')
    genes = np.array([f'g{i}' for i in range(N_GENES)], dtype=object)
    path = Path(run_dir) / 'cnmf_tmp' / f'{name}.spectra.k_{k}.merged.df.npz'
    path.parent.mkdir(parents=True, exist_ok=True)
    np.savez(path, data=np.array(rows), index=np.array(index, dtype=object), columns=genes)


@pytest.fixture
def run(tmp_path):
    for k in (2, 3, 4, 5, 6):
        write_merged(tmp_path, 'run', k)
    return tmp_path


def test_grid_suggests_the_true_k(run, tmp_path):
    out = tmp_path / 'k_rule'
    k_rule.main(['grid', '--run-dir', str(run), '--name', 'run', '--k', '2', '3', '4', '5', '6', '--out', str(out),
                 '--threshold', '2'])
    info = json.loads((out / 'k_rule.json').read_text())
    assert info['suggested k'] == {'0.8': TRUE_K, '0.9': TRUE_K}
    assert info['grid steps'] == [1]
    new = pd.read_csv(out / 'new_reliable.csv', index_col=0)
    assert new.loc[5].tolist() == [0, 0]          # the split components are not reproducible
    assert (out / 'k_rule.png').exists()
    table = pd.read_csv(out / 'per_gep.csv')
    assert len(table) == 2 + 3 + 4 + 5 + 6


def test_grid_with_one_k_does_nothing(run, tmp_path):
    out = tmp_path / 'k_rule'
    k_rule.main(['grid', '--run-dir', str(run), '--name', 'run', '--k', '4', '--out', str(out)])
    assert json.loads((out / 'k_rule.json').read_text())['k requested'] == [4]
    assert not (out / 'per_gep.csv').exists()


def test_pick_is_none_when_every_step_adds_a_gep():
    t = pd.DataFrame({'k': [2, 2, 3, 3, 3], 'gep': [1, 2, 1, 2, 3], 'reproducibility': [1.0] * 5,
                      'cosine at previous k': [np.nan, np.nan, 0.99, 0.99, 0.2]})
    assert k_rule.pick_k(t, 0.8, 0.9) is None


def test_reliability_uses_cnmf_numbers(run, tmp_path):
    # cNMF's own consensus file, with its GEPs in another order than the rebuild's
    reps = k_rule.merged_spectra(run, 'run', 4)
    cons, _ = k_rule.build_consensus(reps, 4, 2)
    stored = cons.iloc[[2, 0, 3, 1]].copy()
    stored.index = [1, 2, 3, 4]
    stored.to_csv(run / 'run.spectra.k_4.dt_2_0.consensus.txt', sep='\t')
    out = tmp_path / 'gep_checks'
    k_rule.main(['reliability', '--run-dir', str(run), '--name', 'run', '--selected-k', '4', '--threshold', '2',
                 '--neighbour-threshold', '2', '--k', '2', '3', '4', '5', '6', '--out', str(out)])
    rel = pd.read_csv(out / 'reliability.csv')
    assert rel['gep'].tolist() == [1, 2, 3, 4]
    assert (rel['cosine to cNMF consensus'] > 0.999).all()
    assert (rel['reproducibility'] == 1).all()
    assert 'cosine at k 3 (previous)' in rel and 'cosine at k 5 (next)' in rel
    assert not (out / 'meta.json').exists()                 # meta.json stays the user's own file
    rec = json.loads((out / 'reliability.json').read_text())
    assert rec['selected_k'] == 4 and rec['threshold'] == 2.0 and rec['written'].endswith('Z')
    assert rec['reliability.csv sha256'] == hashlib.sha256((out / 'reliability.csv').read_bytes()).hexdigest()
    assert rec['description'].startswith('k = 4')


def test_report_takes_the_reliability_description_from_reliability_json(tmp_path):
    from gep_lib import checks
    (tmp_path / 'meta.json').write_text(json.dumps({'eta2': 'mine', 'reliability': 'stale'}))
    (tmp_path / 'reliability.json').write_text(json.dumps({'selected_k': 4, 'description': 'k = 4, current'}))
    meta = checks._meta(tmp_path)
    assert meta == {'eta2': 'mine', 'reliability': 'k = 4, current'}


def test_reliability_needs_the_consensus_file(run, tmp_path):
    with pytest.raises(SystemExit, match='run step consensus'):
        k_rule.main(['reliability', '--run-dir', str(run), '--name', 'run', '--selected-k', '4', '--threshold', '0.1',
                     '--out', str(tmp_path / 'x')])


def test_missing_k_is_reported(run, tmp_path):
    with pytest.raises(SystemExit, match='did cnmf combine run for k = 9'):
        k_rule.main(['grid', '--run-dir', str(run), '--name', 'run', '--k', '4', '9', '--out', str(tmp_path / 'x')])


def test_a_k_with_too_few_components_is_left_out(run, tmp_path, monkeypatch):
    real = k_rule.build_consensus

    def strict(reps, k, threshold):
        if k == 6:
            raise k_rule.TooFewComponents('k = 6: only 3 replicate components below density threshold 2')
        return real(reps, k, threshold)

    monkeypatch.setattr(k_rule, 'build_consensus', strict)
    out = tmp_path / 'k_rule'
    k_rule.main(['grid', '--run-dir', str(run), '--name', 'run', '--k', '2', '3', '4', '5', '6', '--out', str(out),
                 '--threshold', '2'])
    info = json.loads((out / 'k_rule.json').read_text())
    assert info['k used'] == [2, 3, 4, 5] and info['k requested'] == [2, 3, 4, 5, 6] and '6' in info['skipped k']
    assert info['suggested k']['0.8'] == TRUE_K


def test_reliability_neighbours_pass_over_unusable_k(run, tmp_path, monkeypatch):
    reps = k_rule.merged_spectra(run, 'run', 4)
    cons, _ = k_rule.build_consensus(reps, 4, 2)
    cons.to_csv(run / 'run.spectra.k_4.dt_2_0.consensus.txt', sep='\t')
    real = k_rule.build_consensus

    def strict(reps, k, threshold):
        if k == 3:
            raise k_rule.TooFewComponents('k = 3: only 2 replicate components below density threshold 2')
        return real(reps, k, threshold)

    monkeypatch.setattr(k_rule, 'build_consensus', strict)
    out = tmp_path / 'gep_checks'
    # k 3 is unusable and k 5 has no merged spectra: the neighbours are 2 (previous) and 6 (next)
    (run / 'cnmf_tmp' / 'run.spectra.k_5.merged.df.npz').unlink()
    k_rule.main(['reliability', '--run-dir', str(run), '--name', 'run', '--selected-k', '4', '--threshold', '2',
                 '--neighbour-threshold', '2', '--k', '2', '3', '4', '5', '6', '--out', str(out)])
    cols = pd.read_csv(out / 'reliability.csv').columns
    assert 'cosine at k 2 (previous)' in cols and 'cosine at k 6 (next)' in cols


def test_reliability_at_the_edge_of_the_grid(run, tmp_path):
    reps = k_rule.merged_spectra(run, 'run', 2)
    cons, _ = k_rule.build_consensus(reps, 2, 2)
    cons.to_csv(run / 'run.spectra.k_2.dt_2_0.consensus.txt', sep='\t')
    out = tmp_path / 'gep_checks'
    k_rule.main(['reliability', '--run-dir', str(run), '--name', 'run', '--selected-k', '2', '--threshold', '2',
                 '--neighbour-threshold', '2', '--k', '2', '3', '9', '--out', str(out)])
    cols = pd.read_csv(out / 'reliability.csv').columns
    assert not any('previous' in c for c in cols)
    assert 'cosine at k 3 (next)' in cols
