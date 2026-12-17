"""Tests of bin/programme_rules/k_rule.py (the k rule, the density threshold of each k, GEP reliability):
`pytest tests/python`.

Data: simulated here. Merged replicate spectra are written the way cNMF writes them
(<run>/cnmf_tmp/<run>.spectra.k_<k>.merged.df.npz, rows 'iter<i>_topic<j>'), from a known set of programmes.
"""
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

from programme_rules import k_rule

ROOT = Path(__file__).resolve().parents[2]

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


def test_grid_suggests_the_true_k(run):
    res = k_rule.grid(run, 'run', [2, 3, 4, 5, 6], [0.8, 0.9], cosine=0.9, fixed_threshold=2)
    assert res['picks'] == {0.8: TRUE_K, 0.9: TRUE_K}
    steps = res['steps'].set_index('k')
    assert steps.loc[5, 'new reliable (r >= 0.8)'] == 0          # the split components are not reproducible
    assert len(res['per_gep']) == 2 + 3 + 4 + 5 + 6
    assert set(res['histograms']) == {2, 3, 4, 5, 6} and sum(res['histograms'][4]['counts']) == 4 * N_ITER
    assert set(steps['method']) == {'programmes_threshold setting'} and set(steps['threshold']) == {2}


def test_grid_at_first_gap_thresholds_suggests_the_true_k(run):
    """The default: each k judged at its own threshold (first gap, or keep all)."""
    res = k_rule.grid(run, 'run', [2, 3, 4, 5, 6], [0.8, 0.9], cosine=0.9)
    assert res['picks'] == {0.8: TRUE_K, 0.9: TRUE_K}


def test_grid_with_one_k_picks_nothing(run):
    res = k_rule.grid(run, 'run', [4], [0.8], cosine=0.9, fixed_threshold=2)
    assert res['picks'] == {0.8: None} and res['per_gep'].empty and list(res['steps']['k']) == [4]


def test_pick_is_none_when_every_step_adds_a_gep():
    t = pd.DataFrame({'k': [2, 2, 3, 3, 3], 'gep': [1, 2, 1, 2, 3], 'reproducibility': [1.0] * 5,
                      'cosine at previous k': [np.nan, np.nan, 0.99, 0.99, 0.2]})
    assert k_rule.pick_k(t, 0.8, 0.9) is None


@pytest.mark.parametrize('picks, selected, expected', [
    ({0.8: 30, 0.9: 20}, None, (20, 'k rule at r = 0.9')),            # the largest r gives k
    ({0.9: 20, 0.8: 30}, None, (20, 'k rule at r = 0.9')),            # whatever the order
    ({0.8: None, 0.9: None}, None, (60, 'last usable k: every step added a new reliable GEP')),
    ({0.8: 30, 0.9: 20}, 50, (50, 'selected_k setting')),             # selected_k wins
])
def test_choose(picks, selected, expected):
    chosen = k_rule.choose([10, 20, 30, 40, 50, 60], picks, selected)
    assert (chosen['k'], chosen['how']) == expected and 'extend' not in chosen


def test_the_largest_r_never_picks_a_larger_k():
    """A GEP reliable at a larger r is reliable at a smaller one, so the largest r stops first: its pick is the
    smallest pick over r (the k rule before 2.0.1 used the smallest pick)."""
    rng = np.random.default_rng(444)
    for _ in range(200):
        ks = [2, 3, 4, 5, 6]
        t = pd.DataFrame([{'k': k, 'gep': g, 'reproducibility': rng.uniform(0.6, 1),
                           'cosine at previous k': np.nan if k == 2 else rng.uniform(0.7, 1)}
                          for k in ks for g in range(1, k + 1)])
        picks = {r: k_rule.pick_k(t, r, 0.9) for r in (0.8, 0.9)}
        found = [p for p in picks.values() if p is not None]
        expected = min(found) if found else 6
        assert k_rule.choose(ks, picks, None)['k'] == expected


def test_default_grid_starts_at_the_clusters_rounded_up():
    assert k_rule.default_grid(23, 10, 6) == [30, 40, 50, 60, 70, 80]
    assert k_rule.default_grid(30, 10, 3) == [30, 40, 50]
    assert k_rule.default_grid(1, 10, 2) == [10, 20]
    assert k_rule.default_grid(1, 1, 3) == [2, 3, 4]                 # never below 2


def test_density_threshold_cuts_off_an_outlier_mode():
    rng = np.random.default_rng(0)
    density = np.r_[rng.normal(0.02, 0.005, 190), rng.normal(0.4, 0.02, 10)]
    t = k_rule.density_threshold(density, k=5)
    assert t['method'] == 'first gap' and 0.05 < t['threshold'] < 0.38 and t['kept'] == pytest.approx(0.95)


def test_the_cut_is_the_first_gap_above_the_peak_not_a_later_one():
    # 60 bins of 0.01 from 0 to 0.6. Main mass 0-0.1; a one-bin gap at 0.1 (no cut); a tail 0.11-0.2; a gap
    # 0.2-0.3; a small mode at 0.3; a second gap 0.31-0.59; the last value at 0.6
    density = np.r_[np.repeat(np.arange(10) * 0.01 + 0.005, 30), np.arange(11, 20) * 0.01 + 0.005,
                    np.full(5, 0.305), 0.6, 0.0]
    assert k_rule.first_gap(density) == pytest.approx(0.25)      # the middle of 0.20-0.30, not the one-bin gap
    t = k_rule.density_threshold(density, k=5)
    assert t['method'] == 'first gap' and t['threshold'] == 0.25 and t['kept'] == pytest.approx(1 - 6 / len(density))


def test_density_threshold_keeps_everything_without_a_gap():
    rng = np.random.default_rng(0)
    density = rng.normal(0.1, 0.01, 2000)                          # one mode, no empty bins above its peak
    assert np.isnan(k_rule.first_gap(density))
    t = k_rule.density_threshold(density, k=5)
    assert t == {'threshold': k_rule.KEEP_ALL, 'method': 'keep all (no gap)', 'kept': 1.0}


def test_density_threshold_never_drops_the_larger_group():
    # a tall peak of 40 at 0.005 and a spread group of 60 above a gap: the search starts at the median (in the spread
    # group), so the gap below it is not a cut, and everything is kept
    density = np.r_[np.full(40, 0.005), np.linspace(0.2, 0.6, 60)]
    t = k_rule.density_threshold(density, k=5)
    assert t == {'threshold': k_rule.KEEP_ALL, 'method': 'keep all (no gap)', 'kept': 1.0}


def test_density_threshold_keeps_everything_when_fewer_than_k_would_stay():
    density = np.r_[np.full(6, 0.01), np.full(4, 0.5)]
    t = k_rule.density_threshold(density, k=8)
    assert t == {'threshold': k_rule.KEEP_ALL, 'method': 'keep all (no outlier mode)', 'kept': 1.0}


def test_reliability_uses_cnmf_numbers(run):
    # cNMF's own consensus file, with its GEPs in another order than the rebuild's
    reps = k_rule.merged_spectra(run, 'run', 4)
    cons, _ = k_rule.build_consensus(reps, 4, 2)
    stored = cons.iloc[[2, 0, 3, 1]].copy()
    stored.index = [1, 2, 3, 4]
    stored.to_csv(run / 'consensus.txt', sep='\t')
    rel = k_rule.reliability(run, 'run', 4, {k: 2 for k in range(2, 7)}, run / 'consensus.txt', [2, 3, 4, 5, 6], 0.9)
    assert rel['gep'].tolist() == [1, 2, 3, 4]
    assert (rel['cosine to cNMF consensus'] > 0.999).all()
    assert (rel['reproducibility'] == 1).all()
    assert rel['previous k'].eq(3).all() and rel['next k'].eq(5).all()


def test_missing_k_is_reported(run):
    with pytest.raises(SystemExit, match='did cnmf combine run for k = 9'):
        k_rule.grid(run, 'run', [4, 9], [0.8], cosine=0.9, fixed_threshold=2)


def test_a_k_with_too_few_components_is_left_out(run, monkeypatch):
    real = k_rule.build_consensus

    def strict(reps, k, threshold, density=None):
        if k == 6:
            raise k_rule.TooFewComponents('k = 6: only 3 replicate components below density threshold 2')
        return real(reps, k, threshold, density)

    monkeypatch.setattr(k_rule, 'build_consensus', strict)
    res = k_rule.grid(run, 'run', [2, 3, 4, 5, 6], [0.8], cosine=0.9, fixed_threshold=2)
    assert 6 in res['skipped'] and res['picks'][0.8] == TRUE_K


def test_reliability_neighbours_pass_over_unusable_k(run, monkeypatch):
    reps = k_rule.merged_spectra(run, 'run', 4)
    cons, _ = k_rule.build_consensus(reps, 4, 2)
    cons.to_csv(run / 'consensus.txt', sep='\t')
    real = k_rule.build_consensus

    def strict(reps, k, threshold, density=None):
        if k == 3:
            raise k_rule.TooFewComponents('k = 3: only 2 replicate components below density threshold 2')
        return real(reps, k, threshold, density)

    monkeypatch.setattr(k_rule, 'build_consensus', strict)
    # k 3 is unusable and k 5 has no merged spectra: the neighbours are 2 (previous) and 6 (next)
    (run / 'cnmf_tmp' / 'run.spectra.k_5.merged.df.npz').unlink()
    rel = k_rule.reliability(run, 'run', 4, {k: 2 for k in range(2, 7)}, run / 'consensus.txt', [2, 3, 4, 6], 0.9)
    assert rel['previous k'].eq(2).all() and rel['next k'].eq(6).all()


def test_reliability_at_the_edge_of_the_grid(run):
    reps = k_rule.merged_spectra(run, 'run', 2)
    cons, _ = k_rule.build_consensus(reps, 2, 2)
    cons.to_csv(run / 'consensus.txt', sep='\t')
    rel = k_rule.reliability(run, 'run', 2, {k: 2 for k in range(2, 7)}, run / 'consensus.txt', [2, 3], 0.9)
    assert 'cosine at previous k' not in rel and rel['next k'].eq(3).all()


def test_equal_densities_keep_every_component():
    # every component equally dense (one value): no gap, so nothing is an outlier
    assert np.isnan(k_rule.first_gap(np.full(50, 0.2)))
    t = k_rule.density_threshold(np.full(50, 0.2), 3)
    assert t['threshold'] == k_rule.KEEP_ALL and t['kept'] == 1.0


def test_one_usable_k_is_used_without_the_rule():
    # one k with a consensus (programmes_k with one value, or the others skipped): nothing to extend
    chosen = k_rule.choose([30], {0.8: None, 0.9: None}, None)
    assert chosen == {'k': 30, 'how': 'the only usable k of the grid (no k rule)'}
    assert k_rule.choose([20, 30], {0.8: None}, None)['k'] == 30         # a skipped k (40) is never chosen


def test_the_rule_judges_each_k_at_its_own_threshold(run, monkeypatch):
    """Without a fixed threshold, each k's consensus for the rule is built at that k's own threshold."""
    used = {}
    build = k_rule.build_consensus

    def spy(reps, k, threshold, *a, **kw):
        used[k] = threshold
        return build(reps, k, threshold, *a, **kw)
    monkeypatch.setattr(k_rule, 'build_consensus', spy)
    res = k_rule.grid(run, 'run', [2, 3, 4, 5, 6], [0.8], cosine=0.9)
    assert used == dict(zip(res['steps']['k'], res['steps']['threshold'], strict=True))
    assert set(res['steps']['method']) <= {'first gap', 'keep all (no gap)', 'keep all (no outlier mode)'}


def test_selected_k_must_be_usable():
    """A selected k that is not in the grid, or that a fixed threshold left with too few components, stops the run."""
    with pytest.raises(SystemExit, match='programmes_selected_k 40 has no consensus'):
        k_rule.choose([20, 30], {0.8: 20}, 40)
    assert k_rule.choose([20, 30], {0.8: 20}, 30) == {'k': 30, 'how': 'selected_k setting'}


def test_the_search_starts_in_the_main_mode_when_a_tight_outlier_group_has_the_tallest_bin():
    # broad main mode over 0-0.3 (no bin taller than 20), a gap, then 40 outliers in one bin at 0.55 (tallest bin)
    density = np.r_[np.linspace(0.0, 0.3, 200), np.full(40, 0.55), 0.6]
    t = k_rule.density_threshold(density, k=5)
    assert t['method'] == 'first gap' and 0.3 < t['threshold'] < 0.55 and t['kept'] == pytest.approx(200 / 241)


def test_a_narrow_range_keeps_the_cut_inside_the_gap():
    # the whole range is 0.006 wide: 3 decimals would put the cut on a component
    density = np.r_[np.linspace(0.1, 0.1035, 100), 0.106]
    lo, hi = k_rule.gap_bounds(density)
    t = k_rule.density_threshold(density, k=5)
    assert lo < t['threshold'] < hi and t['kept'] == pytest.approx(100 / 101)
