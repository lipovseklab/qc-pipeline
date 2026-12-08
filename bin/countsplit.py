#!/usr/bin/env python3
"""Cluster checks by negative binomial count splitting (step cluster_checks).

Each count is split into two halves (Neufeld et al.): clusters are found on half A and tested on half B, so the test
does not reuse the counts that made the clusters. Three commands, one per task:

  split    one split (one seed): split the counts, run TopOMetry on half A (multiscale Leiden clusters), and for each
           candidate start resolution write the half-B pseudobulk (cluster x replicate) and the neighbouring cluster
           pairs on the half-A graph. The edgeR test of the pairs is bin/countsplit_edger.R.
  combine  all splits: choose the start resolution, merge clusters within each split (rule 1), take the medoid split
           (rule 2), keep the clusters found in enough splits (rule 3), then write the final clustering, the evidence
           tables and the half-B pseudobulk of the final clusters (medoid split) for the cluster DGEs.

The rules, and why, are in docs/clusters.md.

Count splitting:
- Neufeld A, Gao LL, Popp J, Battle A, Witten D (2024). Inference after latent variable estimation for single-cell
  RNA sequencing data. Biostatistics 25(1):270-287. doi:10.1093/biostatistics/kxac047
- Neufeld A, Popp J, Gao LL, Battle A, Witten D (2023). Negative binomial count splitting for single-cell RNA
  sequencing data. arXiv:2307.12985
"""
import argparse
import itertools
import json
import logging
import sys
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
import scipy.sparse as sp

sys.path.insert(0, str(Path(__file__).resolve().parent))
from obs_table import ObsTableError, read_obs_table   # noqa: E402
from plain_strings import plain_strings   # noqa: E402

logging.basicConfig(level=logging.INFO)
for h in logging.getLogger().handlers:
    h.setFormatter(logging.Formatter('{asctime} {levelname} {message}', style='{'))
log = logging.getLogger('countsplit')

RESOLUTIONS = (0.2, 0.4, 0.6, 0.8, 1, 1.2)      # the TopOMetry multiscale resolutions (bin/topometry.py)
GRAPH = 'topometry_connectivities_ms'


def key(res):
    """The obs column TopOMetry writes for a multiscale resolution, e.g. topo_clusters_ms_res0.6 (1.0 -> res1)."""
    return f'topo_clusters_ms_res{float(res):g}'


def candidates(start, max_start):
    """Start resolutions to test, from `start` up to `max_start`, among the TopOMetry resolutions."""
    c = [r for r in RESOLUTIONS if float(start) - 1e-9 <= r <= float(max_start) + 1e-9]
    if not c:
        raise SystemExit(f'no TopOMetry resolution between {start} and {max_start} (choose from {RESOLUTIONS})')
    return c


# ---- the split -------------------------------------------------------------------------------------------------
def theta_within(X, codes, size, min_theta=0.01):
    """Method-of-moments NB size per gene; the mean of each count is its group's rate x the nucleus's size factor.

    1/theta = sum[(x - mu)^2 - mu] / sum mu^2; theta = inf where there is no excess variance.
    """
    X = sp.csr_matrix(X, dtype=np.float64)
    n_groups = codes.max() + 1
    G = sp.csr_matrix((np.ones(len(codes)), (codes, np.arange(len(codes)))), shape=(n_groups, len(codes)))
    S = np.asarray(G @ size).ravel()
    S2 = np.asarray(G @ size ** 2).ravel()
    T = np.asarray((G @ X).todense())
    rate = np.divide(T, S[:, None], out=np.zeros_like(T), where=S[:, None] > 0)   # a group with no counts adds 0
    sum_x2 = np.asarray(X.multiply(X).sum(0)).ravel()
    sum_xmu = (rate * np.asarray((G @ sp.diags(size) @ X).todense())).sum(0)
    sum_mu2 = (rate ** 2 * S2[:, None]).sum(0)
    sum_mu = T.sum(0)
    with np.errstate(divide='ignore', invalid='ignore'):
        phi = (sum_x2 - 2 * sum_xmu + sum_mu2 - sum_mu) / sum_mu2
        theta = np.where(phi > 0, 1 / phi, np.inf)
    return np.maximum(theta, min_theta)


def nb_split(X, theta, rng):
    """X_A | X ~ BetaBinomial(X, theta/2, theta/2) per entry; theta = inf: Binomial(X, 1/2). As countsplit::countsplit."""
    X = sp.csr_matrix(X, dtype=np.int64)
    X.sum_duplicates()
    th = theta[X.indices]
    p = np.full(X.data.size, 0.5)
    finite = np.isfinite(th)
    p[finite] = rng.beta(th[finite] / 2, th[finite] / 2)
    a = rng.binomial(X.data, p)
    A = sp.csr_matrix((a, X.indices.copy(), X.indptr.copy()), shape=X.shape)
    B = sp.csr_matrix((X.data - a, X.indices.copy(), X.indptr.copy()), shape=X.shape)
    assert (B.data >= 0).all() and np.array_equal(A.data + B.data, X.data)
    A.eliminate_zeros()
    B.eliminate_zeros()
    return A, B


def load_counts(counts, adata, replicate, theta_groups):
    """Raw counts of the subset (counts_<tag>.h5ad) and, from its TopOMetry AnnData, the replicate and theta groups."""
    c = ad.read_h5ad(counts)
    obs = ad.read_h5ad(adata, backed='r').obs
    for col in (replicate, theta_groups):
        if col not in obs.columns:
            raise SystemExit(f'{adata}: no obs column {col!r} (replicate / countsplit_theta_groups)')
    missing = c.obs_names.difference(obs.index)
    if len(missing):
        raise SystemExit(f'{len(missing)} nuclei of {counts} are not in {adata}')
    obs = obs.loc[c.obs_names, list(dict.fromkeys([replicate, theta_groups]))].astype(str)   # may be one column
    if obs[replicate].str.contains('|', regex=False).any():
        raise SystemExit(f'{adata}: values of {replicate!r} must not contain "|" (it separates cluster and replicate)')
    X = sp.csr_matrix(c.X)
    for i in range(0, X.data.size, 10_000_000):          # every stored value, in chunks to bound memory
        d = X.data[i:i + 10_000_000]
        if not (np.isfinite(d).all() and (d >= 0).all() and (d == np.round(d)).all()):
            raise SystemExit(f'{counts}: X is not raw counts (needs finite, non-negative whole numbers)')
    return X.astype(np.int64), obs, pd.Index(c.var_names.astype(str))


def split_counts(X, obs, replicate, theta_groups, seed):
    size = np.asarray(X.sum(1)).ravel().astype(float)
    size /= size.mean()
    codes = pd.Categorical(obs[theta_groups] + ' | ' + obs[replicate]).codes
    theta = theta_within(X, codes, size)
    A, B = nb_split(X, theta, np.random.default_rng(seed))
    log.info(f'seed {seed}: theta {np.isinf(theta).mean():.1%} of genes Poisson-like, median finite '
             f'{np.median(theta[np.isfinite(theta)]):.2f}; half A {A.sum():,} counts, half B {B.sum():,}')
    return A, B


def pseudobulk(B, labels, rep, var):
    group = np.char.add(np.char.add(labels.astype('U'), '|'), rep.astype('U'))
    codes, uniq = pd.factorize(group)
    ind = sp.csr_matrix((np.ones(len(codes)), (codes, np.arange(len(codes)))), shape=(len(uniq), len(codes)))
    pb = pd.DataFrame((ind @ B).toarray().T, index=var, columns=uniq)
    n = pd.Series(np.bincount(codes), index=uniq, name='nuclei').rename_axis('sample')
    return pb, n


def neighbour_pairs(labels, G, min_share):
    """Pairs of clusters whose share of either one's half-A graph weight going to the other is above min_share."""
    names = pd.Index(sorted(pd.unique(labels), key=lambda x: (len(x), x)))
    oh = sp.csr_matrix((np.ones(len(labels)), (np.arange(len(labels)), names.get_indexer(labels))),
                       shape=(len(labels), len(names)))
    W = (oh.T @ G @ oh).toarray()
    share = W / W.sum(1, keepdims=True)
    return pd.DataFrame([(names[i], names[j], round(max(share[i, j], share[j, i]), 3))
                         for i in range(len(names)) for j in range(i + 1, len(names))
                         if max(share[i, j], share[j, i]) > min_share], columns=['a', 'b', 'graph_share'])


def half_a_clusters(A, obs, var, cpus):
    """TopOMetry on half A, as bin/topometry.py does for a cNMF subset (preprocess, multiscale Leiden), without the
    projections' evaluation and plots: the clusters and the multiscale graph only. The Leiden seed is fixed (42) on
    purpose: the splits differ only in how the counts are split."""
    import scanpy as sc
    import topo as tp
    a = ad.AnnData(X=A.astype(np.float32), obs=obs.copy(), var=pd.DataFrame(index=var))
    a.raw = a.copy()
    sc.pp.filter_genes(a, min_cells=3)
    a = tp.sc.preprocess(a, save_to_raw=False)
    tp.sc.fit_adata(a, projections=('MAP',), do_leiden=True, leiden_resolutions=RESOLUTIONS, n_jobs=cpus, verbosity=0,
                    random_state=42)
    return a.obs[[key(r) for r in RESOLUTIONS]].astype(str), sp.csr_matrix(a.obsp[GRAPH])


def cmd_split(args):
    X, obs, var = load_counts(args.counts, args.adata, args.replicate, args.theta_groups)
    A, B = split_counts(X, obs, args.replicate, args.theta_groups, args.seed)
    clusters, G = half_a_clusters(A, obs, var, args.cpus)
    clusters.to_csv('clusters_A.csv.gz')
    rep = obs[args.replicate].to_numpy()
    for r in candidates(args.start, args.max_start):
        k = key(r)
        lab = clusters[k].to_numpy()
        pb, n = pseudobulk(B, lab, rep, var)
        pb.to_csv(f'pb_B_{k}.csv.gz')
        n.to_csv(f'nuclei_{k}.csv')
        pairs = neighbour_pairs(lab, G, args.min_share)
        pairs.to_csv(f'pairs_{k}.csv', index=False)
        log.info(f'{k}: {pd.unique(lab).size} clusters, {len(pairs)} neighbouring pairs, smallest {n.min()} nuclei per sample')


# ---- the rules ---------------------------------------------------------------------------------------------------
def union_find(labels, pairs):
    """Merge each pair, transitively; a merged group keeps its lowest cluster number."""
    parent = {c: c for c in labels}

    def find(x):
        while parent[x] != x:
            x = parent[x]
        return x
    for a, b in pairs:
        ra, rb = find(a), find(b)
        if ra != rb:
            parent[max(ra, rb, key=int)] = min(ra, rb, key=int)
    return {c: find(c) for c in labels}


def merge_split(labels, tested):
    """Rule 1: merge the neighbouring pairs with no gene beyond the fold change (de_treat == 0); untested pairs
    (too few shared replicates) are never merged."""
    weak = tested[tested['de_treat'] == 0]
    m = union_find(sorted(labels.unique(), key=int), list(zip(weak['a'].astype(str), weak['b'].astype(str))))
    return labels.map(m), weak


def choose_start(merges_by_res):
    """The first candidate start resolution at which the median number of merged pairs across splits is above 0;
    the highest candidate if none is."""
    for r, n in merges_by_res.items():
        if np.median(n) > 0:
            return r, True
    return list(merges_by_res)[-1], False


def best_jaccard(ref, other):
    t = pd.crosstab(ref, other)
    inter = t.to_numpy()
    union = t.sum(1).to_numpy()[:, None] + t.sum(0).to_numpy()[None, :] - inter
    return pd.Series((inter / union).max(1), index=t.index)


def ari_matrix(lab):
    from sklearn.metrics import adjusted_rand_score
    seeds = list(lab)
    ari = pd.DataFrame(np.nan, index=seeds, columns=seeds)
    for a, b in itertools.combinations(seeds, 2):
        ari.loc[a, b] = ari.loc[b, a] = adjusted_rand_score(lab[a], lab[b])
    return ari


def reproducible(lab, medoid, min_jaccard, min_found):
    """Rule 3: keep a medoid cluster found (best Jaccard >= min_jaccard) in >= min_found splits, itself included;
    merge every other into the kept cluster that receives most of its nuclei in the other splits."""
    med = lab[medoid]
    others = [s for s in lab if s != medoid]
    js = pd.concat({s: best_jaccard(med, lab[s]) for s in others}, axis=1)
    found = (js >= min_jaccard).sum(1) + 1
    keep = sorted(found.index[found >= min_found], key=int)
    if not keep:
        raise SystemExit(f'no cluster of the medoid split is found in {min_found} splits: lower countsplit_min_found')
    target = {c: c for c in keep}
    stand = {}
    for s in others:                                   # each cluster of split s stands for a kept medoid cluster
        ct = pd.crosstab(lab[s], med).reindex(columns=keep, fill_value=0)
        stand[s] = ct[ct.sum(1) > 0].idxmax(axis=1)
    for c in sorted(set(med.unique()) - set(keep), key=int):
        votes = pd.Series(0, index=keep, dtype=float)
        for s in others:
            votes = votes.add(lab[s][med == c].map(stand[s]).value_counts(), fill_value=0)
        if votes.sum() == 0:
            raise SystemExit(f'medoid cluster {c}: none of its nuclei fall in a cluster that overlaps a kept one')
        target[c] = votes.idxmax()
    return js, found, target


def describe(labels, names):
    """The two most common values of `names` (e.g. cell types) in each cluster, with their shares (>= 10%)."""
    t = pd.crosstab(labels, names, normalize='index')
    return t.apply(lambda r: '; '.join(f'{k} {v:.0%}' for k, v in r.nlargest(2).items() if v >= 0.1), axis=1)


def read_clusters(folder):
    """Half-A clusters of one split; barcodes and labels kept as written (no NA parsing, leading zeros kept)."""
    table = read_obs_table(folder / 'clusters_A.csv.gz')
    if table.index.has_duplicates:   # splits are aligned by barcode below (.loc), where a repeat would add rows
        raise ObsTableError(f'{folder}/clusters_A.csv.gz: barcodes occur more than once')
    return table


def cmd_combine(args):
    seeds = sorted(int(p.name.split('_')[1]) for p in args.splits)
    folders = {int(p.name.split('_')[1]): p for p in args.splits}
    cand = candidates(args.start, args.max_start)
    merges_by_res, tables = {}, {}
    for r in cand:
        k = key(r)
        tables[r] = {s: pd.read_csv(folders[s] / f'edger2_pairs_{k}.csv', dtype={'a': str, 'b': str}) for s in seeds}
        merges_by_res[r] = [int((t['de_treat'] == 0).sum()) for t in tables[r].values()]
    start, merged_any = choose_start(merges_by_res)
    k = key(start)
    if not merged_any:
        log.warning(f'no merges at any start resolution from {args.start} to {args.max_start}: using {start}')
    log.info('pairs merged per split: ' + '; '.join(f'res {r:g}: {v}' for r, v in merges_by_res.items()) +
             f' -> start resolution {start:g}')

    lab, per_split, merged_pairs = {}, [], {}
    for s in seeds:
        cl = read_clusters(folders[s])[k]
        lab[s], weak = merge_split(cl, tables[start][s])
        merged_pairs[s] = weak
        t = tables[start][s]
        per_split.append({'split': s, 'clusters': cl.nunique(), 'pairs tested': int(t['de_treat'].notna().sum()),
                          'pairs with 0 genes': len(weak), 'untested (too few shared replicates)': int(t['de_treat'].isna().sum()),
                          'clusters after merging': lab[s].nunique()})
    idx = lab[seeds[0]].index
    lab = {s: lab[s].loc[idx] for s in seeds}

    ari = ari_matrix(lab)
    mean_ari = ari.mean(1)
    medoid = int(mean_ari.idxmax())
    js, found, target = reproducible(lab, medoid, args.min_jaccard, args.min_found)
    med = lab[medoid]
    final = med.map(target)

    out = Path('.')
    names = ad.read_h5ad(args.adata, backed='r').obs
    names = names[args.describe].astype(str).reindex(idx) if args.describe in names.columns else pd.Series('', index=idx)
    pd.DataFrame(per_split).to_csv(out / 'merges_per_split.csv', index=False)
    pd.DataFrame({'start resolution': list(merges_by_res), 'median pairs merged': [np.median(v) for v in merges_by_res.values()]}
                 ).to_csv(out / 'start_resolution.csv', index=False)
    ari.round(3).to_csv(out / 'ari.csv')
    rep = pd.DataFrame({'nuclei': med.value_counts(), 'cell types': describe(med, names),
                        'median best Jaccard': js.median(1).round(2), f'found in (of {len(seeds)})': found,
                        'kept': pd.Series({c: c == target[c] for c in found.index}), 'merged into': pd.Series(target)})
    rep = rep.loc[sorted(rep.index, key=int)].rename_axis('cluster').reset_index()
    rep.to_csv(out / 'clusters.csv', index=False)
    # lineage: every starting cluster of the medoid split -> step 1 -> step 2 -> final
    start_cl = read_clusters(folders[medoid])[k].loc[idx]
    step1 = union_find(sorted(start_cl.unique(), key=int),
                       list(zip(merged_pairs[medoid]['a'], merged_pairs[medoid]['b'])))
    r3 = rep.set_index('cluster')
    lineage = []
    for c in sorted(start_cl.unique(), key=int):
        mid = step1[c]
        lineage.append({'starting cluster': c, 'cells': int((start_cl == c).sum()),
                        'step 1: merged with neighbours into': mid if mid != c else '–', 'cluster after step 1': mid,
                        f'found in (of {len(seeds)})': int(r3.loc[mid, f'found in (of {len(seeds)})']),
                        'median best Jaccard': r3.loc[mid, 'median best Jaccard'],
                        'step 2: kept': 'kept' if r3.loc[mid, 'kept'] else f'merged into {target[mid]}',
                        'final cluster': target[mid]})
    pd.DataFrame(lineage).to_csv(out / 'lineage.csv', index=False)
    merges = [{'cluster': c, 'cells': int((start_cl == c).sum()), 'merged into': step1[c],
               'rule': 'no gene beyond the fold change with a neighbour (within the split)'}
              for c in sorted(start_cl.unique(), key=int) if step1[c] != c]
    merges += [{'cluster': c, 'cells': int(r3.loc[c, 'nuclei']), 'merged into': target[c],
                'rule': f'found in {found[c]} of {len(seeds)} splits (< {args.min_found})'}
               for c in sorted(target, key=int) if target[c] != c]
    pd.DataFrame(merges, columns=['cluster', 'cells', 'merged into', 'rule']).to_csv(out / 'merges.csv', index=False)
    pd.DataFrame({'clusters_countsplit': final}).rename_axis('barcode').to_csv(out / 'clusters_countsplit.csv')
    log.info(f'medoid split {medoid} (mean ARI {mean_ari[medoid]:.3f}); final: {final.nunique()} clusters')

    # half B of the medoid split, pseudobulk of the final clusters, for the cluster DGEs
    X, obs, var = load_counts(args.counts, args.adata, args.replicate, args.theta_groups)
    _, B = split_counts(X, obs, args.replicate, args.theta_groups, medoid)
    pos = pd.Index(obs.index).get_indexer(idx)
    if (pos < 0).any():
        raise SystemExit(f'{(pos < 0).sum()} nuclei of the splits are not in {args.counts}')
    pb, n = pseudobulk(B[pos], final.to_numpy(), obs[args.replicate].to_numpy()[pos], var)
    pb.to_csv(out / 'pb_B_clusters_countsplit.csv.gz')
    n.to_csv(out / 'nuclei_per_sample.csv')

    (out / 'meta.json').write_text(json.dumps({
        'splits': len(seeds), 'medoid split': medoid, 'start resolution': start,
        'start resolution rule': f'first of {[float(r) for r in cand]} where the median number of merged pairs across '
                                 f'splits is above 0' + ('' if merged_any else ' (none: the highest used)'),
        'clustering': 'negative binomial count splitting; TopOMetry multiscale Leiden clusters on half A, tested on '
                      'half B (Neufeld et al. 2024; arXiv:2307.12985)',
        'merge rule': f'neighbouring clusters (half-A graph share > {args.min_share}) merged when edgeR glmTreat '
                      f'(lfc {args.lfc}) finds 0 genes beyond the fold change at FDR < {args.fdr}; pairs with fewer than '
                      f'{args.min_replicates} shared replicates are not tested or merged; clusters kept if found '
                      f'(best Jaccard >= {args.min_jaccard}) in >= {args.min_found} of {len(seeds)} splits',
        'dge': 'edgeR quasi-likelihood on the half-B pseudobulk (cluster x replicate) of the medoid split, design '
               '~ 0 + cluster + replicate; every pair with glmQLFTest and glmTreat; camera (GO BP) on the same design. A new fit on '
               'the final clusters after the merges were chosen on the same half B: descriptive comparisons after '
               'selection (only passing neighbour pairs, inflated fold changes near the cut-off), not a second test',
        'fdr': args.fdr, 'lfc': args.lfc,
        'replicate': args.replicate, 'theta groups': f'{args.theta_groups} x {args.replicate}',
        'seeds': seeds,
    }, indent=1))


def main():
    p = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    sub = p.add_subparsers(dest='command', required=True)
    for name in ('split', 'combine'):
        s = sub.add_parser(name)
        s.add_argument('--counts', type=Path, required=True, help='raw counts of the subset (counts_<tag>.h5ad)')
        s.add_argument('--adata', type=Path, required=True, help='TopOMetry AnnData of the subset (replicate, theta groups)')
        s.add_argument('--replicate', required=True, help='obs column with the biological replicate')
        s.add_argument('--theta_groups', required=True, help='obs column with the groups theta is estimated within')
        s.add_argument('--start', type=float, default=0.6)
        s.add_argument('--max_start', type=float, default=1.0)
        s.add_argument('--min_share', type=float, default=0.02)
    sub.choices['split'].add_argument('--seed', type=int, required=True)
    sub.choices['split'].add_argument('--cpus', type=int, default=1, help='cores for TopOMetry (the task cpus)')
    c = sub.choices['combine']
    c.add_argument('--splits', type=Path, nargs='+', required=True, help='folders split_<seed> with the split outputs')
    c.add_argument('--min_jaccard', type=float, default=0.6)
    c.add_argument('--min_found', type=int, default=6)
    c.add_argument('--lfc', type=float, default=1)
    c.add_argument('--fdr', type=float, default=0.05)
    c.add_argument('--min_replicates', type=int, default=3)
    c.add_argument('--describe', default='ctype', help='obs column that names the clusters in clusters.csv')
    args = p.parse_args()
    cmd_split(args) if args.command == 'split' else cmd_combine(args)


if __name__ == '__main__':
    main()
