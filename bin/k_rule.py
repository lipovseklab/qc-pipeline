#!/usr/bin/env python
"""Choosing k for cNMF, and how reliable each GEP is.

Two subcommands, both reading cNMF's merged replicate spectra (<run>/cnmf_tmp/<run>.spectra.k_<k>.merged.df.npz):

  grid         step cnmf, after combine: the k rule over the run's k values. Writes k_rule/per_gep.csv,
               new_reliable.csv, k_rule.json and k_rule.png. It suggests a k; selected_k stays the user's choice.
  reliability  step consensus: one row per GEP of the chosen k, numbered as cNMF numbers them, for the report's
               programme tab (gep_checks/reliability.csv, reliability.json with the k and threshold it is for, and
               meta.json: the published meta.json, if any, with the 'reliability' description added).
A k with too few replicate components below the density threshold is left out (and named in the outputs).

Consensus GEPs are rebuilt the way cnmf.consensus() builds them: L2-normalise the replicate components, drop those
with local density >= the threshold, KMeans(k, n_init=10, random_state=1), median per cluster.
- A GEP's reproducibility is the share of the replicate runs that have a component at cosine >= `cosine` to it.
- A GEP is reliable if its reproducibility is >= r.
- A reliable GEP is new at k if no GEP at the previous k of the grid matches it at cosine >= `cosine`.
- The rule suggests the k before the first step of the grid that adds no new reliable GEP. The grid step matters
  (finer grids stop earlier), so report it with the choice.
See docs/cnmf-reference.md, "Choosing k".
"""
import argparse
import hashlib
import itertools
import json
import logging
import sys
from pathlib import Path

import numpy as np
import pandas as pd

handler = logging.StreamHandler()
handler.setFormatter(logging.Formatter('{asctime} {levelname} {message}', style='{'))
log = logging.getLogger('k_rule')
log.addHandler(handler)
log.setLevel(logging.INFO)


def unit(m):
    m = np.asarray(m, dtype=float)
    norm = np.linalg.norm(m, axis=1, keepdims=True)
    norm[norm == 0] = 1
    return m / norm


def merged_spectra(run_dir, name, k):
    """cNMF's <name>.spectra.k_<k>.merged.df.npz: replicate components (rows 'iter<i>_topic<j>') x genes."""
    path = Path(run_dir) / 'cnmf_tmp' / f'{name}.spectra.k_{k}.merged.df.npz'
    if not path.exists():
        raise SystemExit(f'{path} not found: did cnmf combine run for k = {k}?')
    z = np.load(path, allow_pickle=True)   # cNMF stores index and columns as object arrays
    return pd.DataFrame(z['data'], index=z['index'], columns=z['columns'])


def local_density(l2, k, neighbourhood=0.30, chunk=2000):
    """cNMF's local density: mean distance to the n nearest neighbours (self included at distance 0)."""
    n = max(int(neighbourhood * l2.shape[0] / k), 1)
    sq = (l2 ** 2).sum(1)
    out = np.empty(l2.shape[0])
    for s in range(0, l2.shape[0], chunk):
        d = np.sqrt(np.clip(sq[s:s + chunk, None] + sq[None, :] - 2 * l2[s:s + chunk] @ l2.T, 0, None))
        out[s:s + chunk] = np.partition(d, n, axis=1)[:, :n + 1].sum(1) / n
    return out


class TooFewComponents(Exception):
    pass


def build_consensus(reps, k, threshold):
    """Consensus spectra (rows 1..k, in KMeans cluster-size order) and the share of components kept."""
    from sklearn.cluster import KMeans
    l2 = unit(reps.to_numpy())
    keep = local_density(l2, k) < threshold
    if keep.sum() < k:
        raise TooFewComponents(f'k = {k}: only {keep.sum()} replicate components below density threshold {threshold}')
    lab = KMeans(n_clusters=k, n_init=10, random_state=1).fit_predict(l2[keep])
    med = pd.DataFrame(l2[keep], columns=reps.columns).groupby(lab).median()
    med = med.div(med.sum(axis=1), axis=0).loc[pd.Series(lab).value_counts().index]
    med.index = np.arange(1, k + 1)
    return med, float(keep.mean())


def reproducibility(reps, cons, cosine):
    """Share of the replicate runs with a component at cosine >= `cosine` to each consensus GEP."""
    run = pd.Index(reps.index.astype(str)).str.split('_').str[0].to_numpy()
    sim = pd.DataFrame(unit(reps.to_numpy()) @ unit(cons.to_numpy()).T)
    return (sim.groupby(run).max() >= cosine).mean(axis=0).to_numpy()


def per_gep(repro, cons):
    """One row per GEP and k: reproducibility (computed per k, see cmd_grid), best cosine to a GEP at the previous and
    the next k of the grid."""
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
    return pd.DataFrame(rows)


def new_reliable(table, r, cosine):
    """Per k (except the first): reliable GEPs with no match at the previous k of the grid."""
    ks = sorted(table['k'].unique())
    t = table[table['k'] != ks[0]]
    new = t[(t['reproducibility'] >= r) & (t['cosine at previous k'] < cosine)]
    return new.groupby('k').size().reindex(ks[1:], fill_value=0)


def pick_k(table, r, cosine):
    """The k before the first step that adds no new reliable GEP; None if every step adds one."""
    new = new_reliable(table, r, cosine)
    ks = sorted(table['k'].unique())
    for k_prev, k in zip(ks[:-1], ks[1:]):   # noqa: B905 (Python of the cNMF image unknown; equal lengths)
        if new[k] == 0:
            return int(k_prev)
    return None


def plot(new, picks, out):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    colours = itertools.cycle(['#4b2e83', '#c4512a', '#8a7fa6', '#1c6e8c', '#d9a38a', '#333333'])
    fig, ax = plt.subplots(figsize=(6, 3.6))
    for (r, s), col in zip(new.items(), colours):   # noqa: B905 (colours cycle)
        ax.plot(s.index, s.to_numpy(), '-o', color=col, ms=4, lw=1.2, label=f'reproducibility >= {r}')
        if picks[r] is not None:
            ax.axvline(picks[r], color=col, lw=0.8, ls='--')
    ax.set(xlabel='k (step from the previous k of the grid)', ylabel='new reliable GEPs',
           title='k rule: new reliable GEPs per step (dashed: suggested k)')
    ax.set_xticks(list(new.values())[0].index)
    ax.spines[['top', 'right']].set_visible(False)
    ax.legend(frameon=False, fontsize=8)
    fig.tight_layout()
    fig.savefig(out, dpi=200)
    plt.close(fig)


def cmd_grid(a):
    ks = requested = sorted(set(a.k))
    if len(ks) < 2:
        log.info(f'k rule needs at least two k values (got {ks}): nothing to do')
        out = Path(a.out)
        out.mkdir(parents=True, exist_ok=True)
        (out / 'k_rule.json').write_text(json.dumps({'k requested': ks, 'k used': [],
                                                     'note': 'fewer than two k values'}, indent=1) + '\n')
        return
    repro, cons, kept, skipped = {}, {}, {}, {}
    for k in ks:   # one k's replicate matrix in memory at a time
        r = merged_spectra(a.run_dir, a.name, k)
        try:
            cons[k], kept[k] = build_consensus(r, k, a.threshold)
        except TooFewComponents as e:
            log.warning(f'{e}: left out of the k rule')
            skipped[k] = str(e)
            continue
        repro[k] = reproducibility(r, cons[k], a.cosine)
        del r
        log.info(f'k = {k}: {kept[k]:.1%} of components kept at density < {a.threshold}')
    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=True)
    if len(cons) < 2:
        (out / 'k_rule.json').write_text(json.dumps({'k requested': ks, 'k used': sorted(cons), 'skipped k': skipped,
                                                     'note': 'fewer than two usable k values'}, indent=1) + '\n')
        log.warning('fewer than two usable k values: no k rule')
        return
    ks = sorted(cons)
    table = per_gep(repro, cons)
    new = {r: new_reliable(table, r, a.cosine) for r in a.r}
    picks = {r: pick_k(table, r, a.cosine) for r in a.r}
    table.round(4).to_csv(out / 'per_gep.csv', index=False)
    pd.DataFrame({f'new reliable (reproducibility >= {r})': s for r, s in new.items()}).rename_axis('k').to_csv(
        out / 'new_reliable.csv')
    steps = sorted({b - a_ for a_, b in zip(ks[:-1], ks[1:])})   # noqa: B905
    (out / 'k_rule.json').write_text(json.dumps({
        'k requested': requested, 'k used': ks, 'grid steps': steps, 'density threshold': a.threshold,
        'cosine': a.cosine,
        'components kept': {str(k): round(v, 4) for k, v in kept.items()},
        'skipped k': {str(k): v for k, v in skipped.items()},
        'suggested k': {str(r): picks[r] for r in a.r},
        'note': 'suggested k = the k before the first step of the grid with no new reliable GEP; null = every step '
                'added one (extend k). GEP numbers in per_gep.csv are internal, not cNMF\'s.'}, indent=1) + '\n')
    plot(new, picks, out / 'k_rule.png')
    for r in a.r:
        log.info(f'reproducibility >= {r}: new reliable per step {new[r].to_dict()} -> suggested k = {picks[r]}')


def cmd_reliability(a):
    """Reliability of the chosen k's GEPs, with cNMF's own GEP numbers (matched to its consensus spectra)."""
    from scipy.optimize import linear_sum_assignment
    k = a.selected_k
    dt = f'{float(a.threshold)}'.replace('.', '_')
    stored_path = Path(a.run_dir) / f'{a.name}.spectra.k_{k}.dt_{dt}.consensus.txt'
    if not stored_path.exists():
        raise SystemExit(f'{stored_path} not found: run step consensus for k = {k}, threshold {a.threshold} first')
    stored = pd.read_csv(stored_path, sep='\t', index_col=0)
    reps = merged_spectra(a.run_dir, a.name, k)
    try:
        cons, _ = build_consensus(reps, k, a.threshold)
    except TooFewComponents as e:
        raise SystemExit(f'{e} (the threshold step consensus used)') from None
    genes = cons.columns.intersection(stored.columns)
    sim = unit(stored[genes].to_numpy()) @ unit(cons[genes].to_numpy()).T
    row, col = linear_sum_assignment(-sim)
    order = pd.Series(col, index=stored.index[row])            # cNMF GEP -> rebuilt GEP (0-based)
    rebuilt = cons.iloc[order.to_numpy()]
    rebuilt.index = order.index
    repro = reproducibility(reps, rebuilt, a.cosine)
    res = pd.DataFrame({'gep': order.index, 'reproducibility': repro,
                        'cosine to cNMF consensus': sim[row, col]})
    # neighbours: the nearest k below and above that the k rule can use (as its grid builds them, its threshold),
    # so the two tables agree; a k with too few components is passed over, as the grid passes over it
    ks = sorted(set(a.k) - {k})
    for label, side in (('previous', [x for x in reversed(ks) if x < k]), ('next', [x for x in ks if x > k])):
        for other in side:
            try:
                oc, _ = build_consensus(merged_spectra(a.run_dir, a.name, other), other, a.neighbour_threshold)
            except (TooFewComponents, SystemExit) as e:   # too few components, or no merged spectra for it
                log.warning(f'{e}: passed over')
                continue
            res[f'cosine at k {other} ({label})'] = (unit(rebuilt.to_numpy()) @ unit(oc.to_numpy()).T).max(1)
            break
    low = res['cosine to cNMF consensus'] < a.match_cosine
    if low.any():
        log.warning(f'{low.sum()} GEP(s) matched cNMF\'s consensus at cosine < {a.match_cosine}: check the threshold')
    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=True)
    res.round(4).to_csv(out / 'reliability.csv', index=False)
    # the CSV's checksum binds this record to it: step analysis checks it before using the folder
    digest = hashlib.sha256((out / 'reliability.csv').read_bytes()).hexdigest()
    (out / 'reliability.json').write_text(json.dumps({'selected_k': k, 'threshold': a.threshold,
                                                      'reliability.csv sha256': digest}, indent=1) + '\n')
    # meta.json: keep what the published folder already has (the user's own tables), add our description
    m = {}
    if a.meta and Path(a.meta).is_file():
        m = json.loads(Path(a.meta).read_text())
    m.pop('reliability.csv', None)   # the key an earlier version used
    m['reliability'] = (f'k = {k}, density threshold {a.threshold}: reproducibility = share of the cNMF runs with a '
                        f'component at cosine >= {a.cosine} to the GEP; cosine at the neighbouring k of the grid = '
                        f'best match there (rebuilt at threshold {a.neighbour_threshold}; >= {a.cosine}: the GEP '
                        f'persists)')
    (out / 'meta.json').write_text(json.dumps(m, indent=1) + '\n')
    log.info(f'k = {k}: reproducibility median {np.median(repro):.2f}; >= 0.8: {(repro >= 0.8).sum()} of {k} GEPs')


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = p.add_subparsers(dest='cmd', required=True)
    for name in ('grid', 'reliability'):
        s = sub.add_parser(name)
        s.add_argument('--run-dir', required=True, help='the cNMF run folder (<outdir>/cnmf/<tag>/<run_name>)')
        s.add_argument('--name', required=True, help='the cNMF run name')
        s.add_argument('--threshold', type=float, default=0.1, help='local density threshold for the rebuilt consensus')
        s.add_argument('--cosine', type=float, default=0.9, help='cosine at which two GEPs count as the same')
        s.add_argument('--out', required=True)
    g = sub.choices['grid']
    g.add_argument('--k', type=int, nargs='+', required=True, help='the run\'s k values')
    g.add_argument('--r', type=float, nargs='+', default=[0.8, 0.9], help='reproducibility cut-offs')
    rl = sub.choices['reliability']
    rl.add_argument('--selected-k', type=int, required=True)
    rl.add_argument('--k', type=int, nargs='*', default=[],
                    help='the run\'s k values: the nearest usable k below and above selected_k are the neighbours')
    rl.add_argument('--match-cosine', type=float, default=0.99,
                    help='warn when a rebuilt GEP matches cNMF\'s consensus below this cosine')
    rl.add_argument('--neighbour-threshold', type=float, default=0.1,
                    help='density threshold for the consensus at the previous and next k (the k rule\'s)')
    rl.add_argument('--meta', default=None, help='the published meta.json to keep and add to (optional)')
    a = p.parse_args(argv)
    {'grid': cmd_grid, 'reliability': cmd_reliability}[a.cmd](a)


if __name__ == '__main__':
    sys.exit(main())
