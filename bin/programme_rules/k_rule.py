"""Choosing k for cNMF, the density threshold at each k, and how reliable each GEP is.

Everything here reads cNMF's merged replicate spectra (<run>/cnmf_tmp/<name>.spectra.k_<k>.merged.df.npz: one row per
replicate component, rows 'iter<i>_topic<j>', one column per gene).

Consensus GEPs are rebuilt the way cnmf.consensus() builds them: L2-normalise the replicate components, drop those with
local density >= the threshold of that k, KMeans(k, random_state=1), median per cluster. The rule judges each k on the
consensus the stage would keep at that k (its own threshold, below), so a reliable GEP is also a clean one. Then:
- A GEP's reproducibility is the share of the replicate runs that have a component at cosine >= `cosine` to it.
- A GEP is reliable if its reproducibility is >= r.
- A reliable GEP is new at k if no GEP at the previous k of the grid matches it at cosine >= `cosine`.
- The rule picks the k before the first step of the grid that adds no new reliable GEP. The grid step matters (finer
  grids stop earlier), so the step is reported with the choice.
- The largest r gives k. The picks at the other r are reported for information. A reliable GEP at a larger r is also
  reliable at a smaller one, so the largest r always stops first: this is the smallest pick over r.
- If the rule does not stop inside the grid, the last usable k is used.

Density threshold per k (the consensus that is kept): the first gap above the main peak of the local density
histogram (first_gap: HIST_BINS bins, as the report draws them; at least GAP_BINS empty bins in a row). With no gap,
nothing is dropped (threshold 2.0, the largest distance between unit vectors). The same happens when the upper side
would hold half of the components or more (no outlier mode), or when fewer than k components would stay. The rule is
permissive on purpose: a cut in the tail keeps a few outliers, a cut in the main mass drops real components. A fixed
threshold (programmes_threshold) replaces it at every k.
See docs/concepts/choosing-k.md.
"""
from __future__ import annotations

import logging
from pathlib import Path
from typing import Dict, List, Optional, Sequence

import numpy as np
import pandas as pd

log = logging.getLogger(__name__)

KEEP_ALL = 2.0          # a density threshold that keeps every component (unit vectors are at most 2 apart)
OUTLIER_SHARE = 0.5     # a cut with at least this share above it is not an outlier mode
CNMF_N_INIT = 10        # KMeans restarts of cnmf.consensus() (cNMF 1.7.1), so the rebuilt consensus is cNMF's
HIST_BINS = 60          # bins of the density histograms in the report, and of the threshold's histogram
GAP_BINS = 2            # empty bins in a row that make a gap (first_gap)
PER_GEP_COLUMNS = ['k', 'gep', 'reproducibility', 'cosine at previous k', 'cosine at next k']   # per_gep's table


class TooFewComponents(Exception):
    pass


def unit(m) -> np.ndarray:
    m = np.asarray(m, dtype=float)
    norm = np.linalg.norm(m, axis=1, keepdims=True)
    norm[norm == 0] = 1
    return m / norm


def merged_spectra(run_dir, name: str, k: int) -> pd.DataFrame:
    """cNMF's merged replicate spectra of one k (replicate components x genes)."""
    path = Path(run_dir) / 'cnmf_tmp' / f'{name}.spectra.k_{k}.merged.df.npz'
    if not path.exists():
        raise SystemExit(f'{path} not found: did cnmf combine run for k = {k}?')
    z = np.load(path, allow_pickle=True)   # cNMF stores index and columns as object arrays
    return pd.DataFrame(z['data'], index=z['index'], columns=z['columns'])


def local_density(l2: np.ndarray, k: int, neighbourhood: float = 0.30, chunk: int = 2000) -> np.ndarray:
    """cNMF's local density: mean distance to the n nearest neighbours (self included at distance 0)."""
    n = max(int(neighbourhood * l2.shape[0] / k), 1)
    sq = (l2 ** 2).sum(1)
    out = np.empty(l2.shape[0])
    for s in range(0, l2.shape[0], chunk):
        d = np.sqrt(np.clip(sq[s:s + chunk, None] + sq[None, :] - 2 * l2[s:s + chunk] @ l2.T, 0, None))
        out[s:s + chunk] = np.partition(d, n, axis=1)[:, :n + 1].sum(1) / n
    return out


def gap_bounds(values: np.ndarray, bins: int = HIST_BINS, gap: int = GAP_BINS):
    """(low, high) edges of the first run of at least `gap` empty bins above the main mode, with components above it;
    None if there is no such run. The search starts at the bin that holds the median: outliers are fewer than half of
    the components (OUTLIER_SHARE), so that bin is in the main mode even when a tight outlier group has the tallest
    bin."""
    counts, edges = np.histogram(values, bins=bins)
    i = min(int(np.searchsorted(edges, np.median(values), side='right')) - 1, len(counts) - 1)
    while i < len(counts):
        if counts[i]:
            i += 1
            continue
        j = i
        while j < len(counts) and not counts[j]:
            j += 1
        if j - i >= gap and j < len(counts):         # a gap has components above it
            return float(edges[i]), float(edges[j])
        i = j
    return None


def first_gap(values: np.ndarray, bins: int = HIST_BINS, gap: int = GAP_BINS) -> float:
    """The middle of the first gap above the main mode (gap_bounds); NaN if there is none. The middle, not an end: a
    cut at either end sits on a component."""
    b = gap_bounds(values, bins, gap)
    return float('nan') if b is None else (b[0] + b[1]) / 2


def density_threshold(density: np.ndarray, k: int) -> dict:
    """The threshold for one k (module docstring), how it was found, and the share of components it keeps. The cut is
    rounded to 3 decimals, or more when the gap is so narrow that 3 would move the cut out of it."""
    b = gap_bounds(density)
    if b is None:
        cut, method = KEEP_ALL, 'keep all (no gap)'
    else:
        mid = (b[0] + b[1]) / 2
        cut = next((round(mid, d) for d in range(3, 10) if b[0] < round(mid, d) < b[1]), mid)
        method = 'first gap'
        if (density >= cut).mean() >= OUTLIER_SHARE or (density < cut).sum() < k:
            cut, method = KEEP_ALL, 'keep all (no outlier mode)'
    return {'threshold': cut, 'method': method, 'kept': float((density < cut).mean())}


def build_consensus(reps: pd.DataFrame, k: int, threshold: float, density=None):
    """Consensus spectra (rows 1..k, in KMeans cluster-size order) and the share of components kept."""
    from sklearn.cluster import KMeans
    l2 = unit(reps.to_numpy())
    keep = (local_density(l2, k) if density is None else density) < threshold
    if keep.sum() < k:
        raise TooFewComponents(f'k = {k}: only {keep.sum()} replicate components below density threshold {threshold}')
    lab = KMeans(n_clusters=k, n_init=CNMF_N_INIT, random_state=1).fit_predict(l2[keep])
    med = pd.DataFrame(l2[keep], columns=reps.columns).groupby(lab).median()
    med = med.div(med.sum(axis=1), axis=0).loc[pd.Series(lab).value_counts().index]
    med.index = np.arange(1, k + 1)
    return med, float(keep.mean())


def reproducibility(reps: pd.DataFrame, cons: pd.DataFrame, cosine: float) -> np.ndarray:
    """Share of the replicate runs with a component at cosine >= `cosine` to each consensus GEP."""
    run = pd.Index(reps.index.astype(str)).str.split('_').str[0].to_numpy()
    sim = pd.DataFrame(unit(reps.to_numpy()) @ unit(cons.to_numpy()).T)
    return (sim.groupby(run).max() >= cosine).mean(axis=0).to_numpy()


def per_gep(repro: Dict[int, np.ndarray], cons: Dict[int, pd.DataFrame]) -> pd.DataFrame:
    """One row per GEP and k: reproducibility, best cosine to a GEP at the previous and the next k of the grid. GEP
    numbers are the rebuilt consensus's own (KMeans cluster size), not cNMF's."""
    ks = sorted(cons)
    U = {k: unit(cons[k].to_numpy()) for k in ks}
    rows = []
    for i, k in enumerate(ks):
        prev = ks[i - 1] if i else None
        nxt = ks[i + 1] if i + 1 < len(ks) else None
        for g in range(k):
            rows.append({'k': k, 'gep': g + 1, 'reproducibility': repro[k][g],
                         'cosine at previous k': float((U[prev] @ U[k][g]).max()) if prev else np.nan,
                         'cosine at next k': float((U[nxt] @ U[k][g]).max()) if nxt else np.nan})
    return pd.DataFrame(rows, columns=PER_GEP_COLUMNS)


def new_reliable(table: pd.DataFrame, r: float, cosine: float) -> pd.Series:
    """Per k (except the first): reliable GEPs with no match at the previous k of the grid."""
    ks = sorted(table['k'].unique())
    t = table[table['k'] != ks[0]]
    new = t[(t['reproducibility'] >= r) & (t['cosine at previous k'] < cosine)]
    return new.groupby('k').size().reindex(ks[1:], fill_value=0)


def pick_k(table: pd.DataFrame, r: float, cosine: float) -> Optional[int]:
    """The k before the first step that adds no new reliable GEP; None if every step adds one."""
    new = new_reliable(table, r, cosine)
    ks = sorted(table['k'].unique())
    for k_prev, k in zip(ks[:-1], ks[1:], strict=True):
        if new[k] == 0:
            return int(k_prev)
    return None


def grid(run_dir, name: str, ks: Sequence[int], rs: Sequence[float], cosine: float,
         fixed_threshold: Optional[float] = None) -> dict:
    """The density threshold of every k (first gap, or `fixed_threshold` if given) and the k rule over the consensus
    built at it. Returns
    {'per_gep': table, 'steps': table (k, new reliable per r, threshold, method, kept), 'picks': {r: k or None},
     'histograms': {k: {'edges', 'counts'}}, 'skipped': {k: why}, 'usable': the k values with a consensus}."""
    repro, cons, steps, hists, skipped = {}, {}, [], {}, {}
    for k in sorted(set(ks)):            # one k's replicate matrix in memory at a time
        reps = merged_spectra(run_dir, name, k)
        density = local_density(unit(reps.to_numpy()), k)
        counts, edges = np.histogram(density, bins=HIST_BINS)
        hists[k] = {'edges': edges.round(4).tolist(), 'counts': counts.tolist()}
        th = (density_threshold(density, k) if fixed_threshold is None else
              {'threshold': fixed_threshold, 'method': 'programmes_threshold setting',
               'kept': float((density < fixed_threshold).mean())})
        steps.append({'k': k, 'components': len(reps), **th})
        try:
            cons[k], _ = build_consensus(reps, k, th['threshold'], density)
            repro[k] = reproducibility(reps, cons[k], cosine)
            log.info(f'k = {k}: threshold {th["threshold"]} ({th["method"]}) keeps {th["kept"]:.1%} of components')
        except TooFewComponents as e:
            log.warning(f'{e}: left out of the k rule')
            skipped[k] = str(e)
        del reps
    steps = pd.DataFrame(steps).set_index('k')
    if len(cons) < 2:
        # one usable k: no step to judge. The empty table keeps its columns, so the finish step can read it
        return {'per_gep': pd.DataFrame(columns=PER_GEP_COLUMNS), 'steps': steps.reset_index(),
                'picks': {r: None for r in rs}, 'histograms': hists, 'skipped': skipped, 'usable': sorted(cons)}
    table = per_gep(repro, cons)
    for r in rs:
        steps[f'new reliable (r >= {r})'] = new_reliable(table, r, cosine)
    return {'per_gep': table, 'steps': steps.reset_index(), 'picks': {r: pick_k(table, r, cosine) for r in rs},
            'histograms': hists, 'skipped': skipped, 'usable': sorted(cons)}


def choose(usable: Sequence[int], picks: Dict[float, Optional[int]], selected_k: Optional[int]) -> dict:
    """The k the stage uses: `selected_k` if given, else the pick at the largest r, else the last usable k.
    `usable`: the k values with enough components for a consensus. The picks at the other r are for information."""
    rule_r = max(picks) if picks else None
    pick = picks[rule_r] if picks else None
    if selected_k and selected_k not in usable:
        # not in the grid (prepare's grid, checked at launch), or below programmes_threshold too few components stay
        raise SystemExit(f'programmes_selected_k {selected_k} has no consensus: it is not a usable k of the grid '
                         f'{list(usable)}. Check that it is in the grid; with programmes_threshold set, raise it')
    if selected_k:
        return {'k': int(selected_k), 'how': 'selected_k setting'}
    if pick is not None:
        return {'k': int(pick), 'how': f'k rule at r = {rule_r:g}'}
    if not usable:
        # only with a fixed threshold: per k, the first-gap rule keeps every component when fewer than k would stay
        raise SystemExit('no k of the grid keeps k replicate components below programmes_threshold: raise it, or '
                         'leave it unset (threshold per k by the first gap)')
    if len(usable) == 1:            # one k: no step for the rule to judge
        return {'k': int(usable[0]), 'how': 'the only usable k of the grid (no k rule)'}
    return {'k': int(max(usable)), 'how': 'last usable k: every step added a new reliable GEP'}


def reliability(run_dir, name: str, k: int, thresholds: Dict[int, float], consensus_file, ks: Sequence[int],
                cosine: float, match_cosine: float = 0.99) -> pd.DataFrame:
    """One row per GEP of k, numbered as cNMF numbers them (matched to its consensus spectra): reproducibility, the
    match to cNMF's spectra, and the best cosine at the nearest usable k below and above. `thresholds`: the density
    threshold of each k, as the grid found it, so each consensus is rebuilt as the k rule built it."""
    from scipy.optimize import linear_sum_assignment
    stored = pd.read_csv(consensus_file, sep='\t', index_col=0)
    reps = merged_spectra(run_dir, name, k)
    cons, _ = build_consensus(reps, k, thresholds[k])
    genes = cons.columns.intersection(stored.columns)
    sim = unit(stored[genes].to_numpy()) @ unit(cons[genes].to_numpy()).T
    row, col = linear_sum_assignment(-sim)
    order = pd.Series(col, index=stored.index[row])            # cNMF GEP -> rebuilt GEP (0-based)
    rebuilt = cons.iloc[order.to_numpy()]
    rebuilt.index = order.index
    res = pd.DataFrame({'gep': order.index.astype(int), 'reproducibility': reproducibility(reps, rebuilt, cosine),
                        'cosine to cNMF consensus': sim[row, col]})
    del reps
    others = sorted(set(ks) - {k})
    for label, side in (('previous', [x for x in reversed(others) if x < k]), ('next', [x for x in others if x > k])):
        for other in side:
            try:
                oc, _ = build_consensus(merged_spectra(run_dir, name, other), other, thresholds[other])
            except TooFewComponents as e:
                log.warning(f'{e}: passed over')
                continue
            res[f'cosine at {label} k'] = (unit(rebuilt.to_numpy()) @ unit(oc.to_numpy()).T).max(1)
            res[f'{label} k'] = other
            break
    low = res['cosine to cNMF consensus'] < match_cosine
    if low.any():
        log.warning(f'{low.sum()} GEP(s) matched cNMF\'s consensus at cosine < {match_cosine}')
    return res.sort_values('gep').reset_index(drop=True)


def default_grid(n_clusters: int, step: int, n_steps: int) -> List[int]:
    """`n_steps` k values from the number of clusters rounded up to the step (at least 2), in steps of `step`."""
    start = max(2, -(-n_clusters // step) * step)
    return [start + i * step for i in range(n_steps)]
