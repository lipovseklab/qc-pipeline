#!/usr/bin/env python3
"""Clusters stage: count-split clustering of one scope (the whole data, or a subset), in six steps.

Each count is split into two halves by negative binomial count splitting (Neufeld et al.): clusters are found on
half A and tested on half B, so the tests do not reuse the counts that made the clusters.

  prepare  the scope's nuclei (qc_pass, then the subset) and genes (detected in >= --min-cells of them); raw counts in
           X. bin/topometry.py then builds the scope's basis, graph and map on these full counts.
  groups   the dispersion groups: Leiden on the scope's graph, or a column the user names (see dispersion_codes).
  split    one split (one seed): split the counts; TopOMetry on half A with the scope's basis (bin/topometry.py
           fit_graph); Leiden at each start resolution; for each, the neighbouring cluster pairs and the half-B counts
           the edgeR merge test needs (bin/clusters_edger.R pairs).
  gate     after the tests of one start resolution in every split: whether its median merged pairs is above 0. If
           it is, that is the start resolution and the later resolutions are not tested.
  combine  all splits: the start resolution, the merge rule within each split (rule 1), the medoid split (rule 2), the
           clusters found in enough splits (rule 3); the final clusters, their lineage, and the medoid's half-B counts
           of the final clusters for the cluster DGEs (bin/clusters_edger.R dge).
  finish   the scope's AnnData (log-normalised X, raw counts in layers['counts'], clusters, support, colours, record),
           the long tables (CSV.gz, a subset column in each) and an Excel workbook with one tab per cluster.

The tests use the replicate column when there is one: pseudobulk (cluster x replicate) samples. Without one, each
nucleus is a sample (at most --max-nuclei per cluster, a seeded random sample): a nucleus-level test, labelled so.

Count splitting:
- Neufeld A, Gao LL, Popp J, Battle A, Witten D (2024). Inference after latent variable estimation for single-cell
  RNA sequencing data. Biostatistics 25(1):270-287. doi:10.1093/biostatistics/kxac047
- Neufeld A, Popp J, Gao LL, Battle A, Witten D (2023). Negative binomial count splitting for single-cell RNA
  sequencing data. arXiv:2307.12985. doi:10.48550/arXiv.2307.12985
"""
import argparse
import gzip
import itertools
import json
import logging
import re
from decimal import ROUND_HALF_UP, Context, Decimal
from importlib.metadata import version
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
import scipy.io
import scipy.sparse as sp

from core.contracts import counts_of, key, refuse_missing
from core.graph_args import add_graph_args
from core.log import setup_logging
from core.obs_table import ObsTableError, read_obs_table
from core.plain_strings import write_plain

log = logging.getLogger('clusters')

# what one test sample is (combine.json). The label of each pair test comes from clusters_edger.R, in the `test`
# column of the tables (reports.clusters_tables.TESTS lists them for the report); NUCLEUS is the same string.
PSEUDOBULK = 'pseudobulk'               # the nuclei of one cluster in one replicate
NUCLEUS = 'nucleus-level'               # no replicate column: one sample per nucleus (p-values too small)
SEP = '|'                               # separates cluster and replicate in a pseudobulk sample name
NO_GMT = 'GO BP sets in the GMT 0'      # clusters_edger.R's fit_info line when no GMT was given
SETTING = 'setting '                   # clusters_edger.R's fit_info lines of its fixed settings
DESCRIBE_MIN = 0.1                      # a cluster's name lists the describe values with at least this share


def res_key(r: float) -> str:
    """The name of a start resolution in file and column names: res0.6, res1. The value is rounded half up to 6
    significant digits; clustersCombineArgs (utils_pipeline) uses the same rule to refuse two values with one name."""
    d = Decimal(repr(float(r))).normalize(Context(prec=6, rounding=ROUND_HALF_UP))
    return f'res{d:f}'


# ---- prepare ---------------------------------------------------------------------------------------------------
def check_counts(X, what: str):
    """Stop unless every stored value is a finite, non-negative whole number (checked in chunks: X may be large)."""
    data = X.data if sp.issparse(X) else np.asarray(X).ravel()
    for i in range(0, data.size, 10_000_000):
        d = data[i:i + 10_000_000]
        if not (np.isfinite(d).all() and (d >= 0).all() and (d == np.round(d)).all()):
            raise SystemExit(f'{what} is not raw counts (needs finite, non-negative whole numbers)')


def cmd_prepare(args):
    from core.subsets import qc_pass, select
    adata = ad.read_h5ad(args.adata)
    n_in, g_in = adata.n_obs, adata.n_vars
    keep = qc_pass(adata.obs)                   # a missing qc_pass counts as failed, as in the later stages
    if 'qc_pass' not in adata.obs:
        log.warning('no qc_pass column: every nucleus is used')
    n_pass = int(keep.sum())
    where = json.loads(args.where) if args.where else {}
    if where:
        keep &= select(adata.obs, {c: v if isinstance(v, list) else [v] for c, v in where.items()})
    if not keep.any():
        raise SystemExit(f'scope {args.scope or "whole data"}: no nucleus left (qc_pass, then {where or "no subset"})')
    # the replicate and the dispersion groups need a value for every nucleus of the scope: checked here, before the
    # long TopOMetry fit (groups checks the dispersion groups again)
    scoped = adata.obs.iloc[np.flatnonzero(keep)]
    if args.replicate:
        refuse_missing(scoped, args.replicate, 'the replicate', args.scope)
    if args.dispersion_groups:
        refuse_missing(scoped, args.dispersion_groups, 'clusters_dispersion_groups', args.scope)
    X, genes = counts_of(adata)
    X = sp.csr_matrix(X)[keep]
    check_counts(X, 'the counts')
    detected = np.asarray((X > 0).sum(0)).ravel()
    gene_keep = detected >= args.min_cells
    var = (adata.raw.var if adata.raw is not None and 'counts' not in adata.layers else adata.var).loc[genes]
    out = ad.AnnData(X=X[:, gene_keep].astype(np.float32), obs=adata.obs.iloc[np.flatnonzero(keep)].copy(),
                     var=var.iloc[np.flatnonzero(gene_keep)].copy(), uns=dict(adata.uns),
                     obsm={k: np.asarray(v)[keep] for k, v in adata.obsm.items()})
    out.uns[key('clusters', args.scope)] = {'scope': args.scope or 'whole data', 'where': json.dumps(where),
        'nuclei': {'input': n_in, 'qc_pass': n_pass, 'scope': int(keep.sum())},
        'genes': {'input': int(g_in), 'kept': int(gene_keep.sum()), 'min_cells': args.min_cells}}
    log.info(f'scope {args.scope or "whole data"}: {int(keep.sum()):,} of {n_in:,} nuclei; '
             f'{int(gene_keep.sum()):,} of {len(genes):,} genes in >= {args.min_cells} of them')
    write_plain(out, args.out)


# ---- groups ----------------------------------------------------------------------------------------------------
def group_order(values) -> list:
    """Group names in a readable order: Leiden numbers by number, other names by length, then text."""
    return sorted(pd.unique(values), key=lambda x: (len(x), x))


def cmd_groups(args):
    """The dispersion groups of the scope, into obs dispersion_group[_<scope>], with their sizes in the record.

    Default: Leiden at --resolution on the scope's own graph (the filtered nuclei and genes, from topometry.py), with
    the seed and Leiden settings the splits use. With --column, that obs column instead (no Leiden). The groups only
    set the overdispersion of the count split: they are never merged or kept as clusters."""
    adata = ad.read_h5ad(args.adata)
    column = key('dispersion_group', args.scope)
    if args.replicate and args.replicate not in adata.obs:
        raise SystemExit(f'{args.adata}: no obs column {args.replicate!r} (the replicate)')
    if args.replicate == column:
        raise SystemExit(f'the replicate column {column!r} has the name of the dispersion groups column, '
                         'which this step writes: rename the replicate column')
    if args.column:
        refuse_missing(adata.obs, args.column, 'clusters_dispersion_groups', args.scope)
        groups = adata.obs[args.column].astype(str)
        source = {'source': 'obs column', 'column': args.column}
    else:
        import topometry as topo_script
        graph = adata.obsp[key('connectivities', args.scope)]
        tmp = ad.AnnData(obs=pd.DataFrame(index=adata.obs_names))
        cols = topo_script.leiden(tmp, graph, [args.resolution], args.leiden, args.seed, 'group')
        groups = tmp.obs[cols[0]].astype(str)
        source = {'source': 'Leiden', 'resolution': args.resolution, 'leiden': args.leiden, 'seed': args.seed}
    order = group_order(groups)
    adata.obs[column] = pd.Categorical(groups, categories=order)
    sizes = groups.value_counts().reindex(order)
    # names and sizes as two lists, not a dict: a user's group name can hold '/', which h5ad keys cannot
    info = {**source, 'obs column': column, 'groups': len(order), 'group names': [str(g) for g in order],
            'nuclei per group': [int(n) for n in sizes]}
    if args.replicate:
        cells = pd.crosstab(groups, adata.obs[args.replicate].astype(str)).to_numpy()
        info['group x replicate (with nuclei)'] = int((cells > 0).sum())
        info['smallest group x replicate'] = int(cells[cells > 0].min())
    record = key('clusters', args.scope)
    adata.uns[record] = {**dict(adata.uns.get(record, {})), 'dispersion': info}
    log.info(f'dispersion groups ({source["source"]}): {len(order)}, {sizes.min():,} to {sizes.max():,} nuclei')
    write_plain(adata, args.out)


# ---- split -----------------------------------------------------------------------------------------------------
THETA_MIN = 0.01        # floor of the NB size estimate: a numerical guard (tiny theta = extreme Beta draws), not a rule


def theta_within(X, codes, size, min_theta=THETA_MIN):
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
    """X_A | X ~ BetaBinomial(X, theta/2, theta/2) per entry; theta = inf: Binomial(X, 1/2).
    As the R package countsplit (countsplit::countsplit)."""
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


def dispersion_codes(obs: pd.DataFrame, scope: str, replicate: str) -> np.ndarray:
    """The groups the overdispersion is estimated within: dispersion group x replicate (the group alone without a
    replicate). Each nucleus's expected count is its group's rate x its size factor, so the groups must separate the
    cell types: with the replicate alone, cell-type differences count as noise, the overdispersion is too high, the
    halves are negatively correlated, and real differences shrink in half B (more merges; Neufeld et al. 2023)."""
    cols = [key('dispersion_group', scope)] + ([replicate] if replicate else [])
    return pd.Categorical(obs[cols].astype(str).agg(SEP.join, axis=1)).codes


def theta_summary(theta) -> dict:
    """The share of Poisson-like genes (theta = inf: no variance beyond Poisson) and the median finite theta."""
    finite = theta[np.isfinite(theta)]
    return {'poisson-like genes': round(float(np.isinf(theta).mean()), 4),
            'median theta': round(float(np.median(finite)), 3) if finite.size else None}


def split_counts(X, codes, seed, with_theta=False):
    """Half A and half B of the counts (seeded); with_theta: also the theta of each gene."""
    size = np.asarray(X.sum(1)).ravel().astype(float)
    size /= size.mean()
    theta = theta_within(X, codes, size)
    A, B = nb_split(X, theta, np.random.default_rng(seed))
    t = theta_summary(theta)
    log.info(f'seed {seed}: theta {t["poisson-like genes"]:.1%} of genes Poisson-like, median finite '
             f'{t["median theta"]}; half A {A.sum():,} counts, half B {B.sum():,}')
    return (A, B, theta) if with_theta else (A, B)


# the split check: does the split leave the halves independent? Within groups of like nuclei (half-A clusters x
# replicate), the half-A and half-B residuals of a gene are uncorrelated when theta is right. When a dispersion group
# holds more than one cell type, theta is too low (too variable) for the genes that differ, the Beta split is too
# uneven, and those genes' halves are negatively correlated (Neufeld et al. 2023).
CHECK_MAX_NUCLEI = 3000     # nuclei per dispersion group in the check (a seeded sample: the check is a summary)
CHECK_MAX_GENES = 2000      # the most-counted genes of the group
CHECK_MIN_NUCLEI = 20       # smallest half-A cluster x replicate used as a reference group
COARSE_SHARE = 0.05         # a group is flagged when more than this share of its genes is clearly negative
#                             (r < -3/sqrt(nuclei): about 0.1% of genes by chance)


def split_check(A, B, groups, ref, seed) -> dict:
    """Per dispersion group: the share of genes whose half-A and half-B residuals are clearly negatively correlated.
    `groups` are the dispersion groups, `ref` the finer groups the residuals are taken in (half-A clusters x
    replicate). Returns {group: {'nuclei', 'genes', 'negative share', 'coarse'}}."""
    rng = np.random.default_rng(seed)
    groups, ref = np.asarray(groups).astype(str), np.asarray(ref).astype(str)
    out = {}
    for g in pd.unique(groups):
        idx = np.flatnonzero(groups == g)
        if len(idx) > CHECK_MAX_NUCLEI:
            idx = np.sort(rng.choice(idx, CHECK_MAX_NUCLEI, replace=False))
        r = ref[idx]
        sizes = pd.Series(r).value_counts()
        idx = idx[np.isin(r, sizes.index[sizes >= CHECK_MIN_NUCLEI])]
        if len(idx) < CHECK_MIN_NUCLEI:
            continue
        a, b = A[idx], B[idx]
        both = (a + b).tocsc()
        both.eliminate_zeros()
        # genes seen often enough to correlate: detected in at least 10% of the nuclei, then the most counted
        seen = np.flatnonzero(np.diff(both.indptr) >= 0.1 * len(idx))
        if not seen.size:
            continue
        top = seen[np.argsort(-np.asarray(both[:, seen].sum(0)).ravel(), kind='stable')[:CHECK_MAX_GENES]]
        a, b = a[:, top].toarray().astype(float), b[:, top].toarray().astype(float)
        r = ref[idx]
        for c in pd.unique(r):                              # residuals: each reference group's own mean removed
            m = r == c
            a[m] -= a[m].mean(0)
            b[m] -= b[m].mean(0)
        den = np.sqrt((a ** 2).sum(0) * (b ** 2).sum(0))
        corr = np.divide((a * b).sum(0), den, out=np.zeros(a.shape[1]), where=den > 0)
        share = float((corr < -3 / np.sqrt(len(idx))).mean())
        out[g] = {'nuclei': int(len(idx)), 'genes': int(a.shape[1]), 'negative share': round(share, 4),
                  'coarse': share > COARSE_SHARE}
    return out


def test_samples(B, labels, replicate, max_nuclei, seed) -> tuple:
    """The samples of an edgeR test: (counts genes x samples, table sample, cluster, replicate, nuclei).

    With a replicate (an array): one pseudobulk sample per cluster x replicate (half-B counts summed). Without
    (None): one sample per nucleus, at most max_nuclei per cluster (a random sample, seeded), replicate empty."""
    labels = np.asarray(labels).astype(str)
    if replicate is not None:
        group = np.char.add(np.char.add(labels, SEP), np.asarray(replicate).astype(str))
        codes, uniq = pd.factorize(group)
        ind = sp.csr_matrix((np.ones(len(codes)), (codes, np.arange(len(codes)))), shape=(len(uniq), len(codes)))
        counts = (ind @ B).T.tocsr()
        table = pd.DataFrame({'sample': uniq, 'cluster': [u.split(SEP, 1)[0] for u in uniq],
                              'replicate': [u.split(SEP, 1)[1] for u in uniq], 'nuclei': np.bincount(codes)})
        return counts, table
    rng = np.random.default_rng(seed)
    take = []
    for c in pd.unique(labels):
        idx = np.flatnonzero(labels == c)
        take.append(np.sort(rng.choice(idx, max_nuclei, replace=False)) if len(idx) > max_nuclei else idx)
    take = np.concatenate(take)
    table = pd.DataFrame({'sample': [f'n{i}' for i in take], 'cluster': labels[take], 'replicate': '', 'nuclei': 1})
    return B[take].T.tocsr(), table


def write_test_input(prefix: str, counts, table: pd.DataFrame):
    """<prefix>_counts.mtx.gz (genes x samples, Matrix Market) and <prefix>_samples.csv, for clusters_edger.R."""
    with gzip.open(f'{prefix}_counts.mtx.gz', 'wb') as f:
        scipy.io.mmwrite(f, sp.csr_matrix(counts, dtype=np.int64))
    table.to_csv(f'{prefix}_samples.csv', index=False)


def neighbour_pairs(labels, G, min_share):
    """Pairs of clusters whose share of either one's half-A graph weight going to the other is above min_share."""
    labels = np.asarray(labels).astype(str)
    names = pd.Index(sorted(pd.unique(labels), key=lambda x: (len(x), x)))
    oh = sp.csr_matrix((np.ones(len(labels)), (np.arange(len(labels)), names.get_indexer(labels))),
                       shape=(len(labels), len(names)))
    W = (oh.T @ G @ oh).toarray()
    share = W / W.sum(1, keepdims=True)
    return pd.DataFrame([(names[i], names[j], round(max(share[i, j], share[j, i]), 3))
                         for i in range(len(names)) for j in range(i + 1, len(names))
                         if max(share[i, j], share[j, i]) > min_share], columns=['a', 'b', 'graph_share'])


def read_scope(path, replicate: str, scope: str) -> tuple:
    """The scope's counts (X), obs, genes and record (from prepare, topometry.py and groups)."""
    a = ad.read_h5ad(path)
    if replicate and replicate not in a.obs:
        raise SystemExit(f'{path}: no obs column {replicate!r} (the replicate)')
    if key('dispersion_group', scope) not in a.obs:
        raise SystemExit(f'{path}: no obs column {key("dispersion_group", scope)!r} (clusters.py groups writes it)')
    if replicate and a.obs[replicate].astype(str).str.contains(SEP, regex=False).any():
        raise SystemExit(f'values of {replicate!r} must not contain "{SEP}" (it separates cluster and replicate)')
    X = sp.csr_matrix(a.X).astype(np.int64)
    return X, a.obs, a.var_names.astype(str), a.uns


def topometry_args(args, n_hvgs: int):
    """The settings bin/topometry.py's fit_graph reads: this script's arguments, its cores and the full fit's HVGs."""
    return argparse.Namespace(**vars(args), n_jobs=args.cpus, n_hvgs=n_hvgs)


def cmd_split(args):
    import topometry as topo_script
    X, obs, genes, uns = read_scope(args.adata, args.replicate, args.scope)
    record = uns[key('clusters', args.scope)]
    basis = record['basis']
    A, B, theta = split_counts(X, dispersion_codes(obs, args.scope, args.replicate), args.split_seed, with_theta=True)
    half = ad.AnnData(X=A.astype(np.float32), obs=pd.DataFrame(index=obs.index), var=pd.DataFrame(index=genes))
    prepped, graph, tg = topo_script.fit_graph(half, basis, topometry_args(args, int(record['settings']['n_hvgs'])))
    out = Path(f'split_{args.split_seed}')
    out.mkdir()
    topo_script.save_topograph(tg, str(out / 'topograph.pkl'))
    resolutions = [float(r) for r in args.resolutions.split(',')]
    cols = topo_script.leiden(prepped, graph, resolutions, args.leiden, args.seed, 'cluster')
    clusters = prepped.obs[cols].astype(str)
    clusters.columns = [res_key(r) for r in resolutions]
    clusters.rename_axis('barcode').to_csv(out / 'clusters_A.csv.gz')
    rep = obs[args.replicate].to_numpy() if args.replicate else None
    # the split check, in the half-A clusters of the finest resolution (x replicate)
    finest = clusters[res_key(max(resolutions))].to_numpy().astype(str)
    ref = np.char.add(np.char.add(finest, SEP), rep.astype(str)) if rep is not None else finest
    check = split_check(A, B, obs[key('dispersion_group', args.scope)].to_numpy(), ref, args.split_seed)
    coarse = [g for g, v in check.items() if v['coarse']]
    log.info(f'split check: {len(coarse)} of {len(check)} dispersion groups look too coarse'
             + (f' ({", ".join(coarse)})' if coarse else ''))
    (out / 'split_check.json').write_text(json.dumps({'seed': args.split_seed, **theta_summary(theta),
                                                      'half A min nuclei per gene': topo_script.HALF_MIN_CELLS,
                                                      'groups': check}, indent=1))
    for r in resolutions:
        lab = clusters[res_key(r)].to_numpy()
        counts, table = test_samples(B, lab, rep, args.max_nuclei, args.seed)
        write_test_input(str(out / res_key(r)), counts, table)
        pairs = neighbour_pairs(lab, graph, args.min_share)
        pairs.to_csv(out / f'{res_key(r)}_pairs.csv', index=False)
        log.info(f'{res_key(r)}: {pd.unique(lab).size} clusters, {len(pairs)} neighbouring pairs, '
                 f'{len(table)} test samples')
    pd.Series(genes).to_csv(out / 'genes.txt', index=False, header=False)


# ---- combine: the rules ----------------------------------------------------------------------------------------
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
    (too few shared replicates, or no residual degrees of freedom) are never merged."""
    weak = tested[tested['de_treat'] == 0]
    pairs = list(zip(weak['a'].astype(str), weak['b'].astype(str), strict=True))
    m = union_find(sorted(labels.unique(), key=int), pairs)
    return labels.map(m), weak


def test_folders_by_seed(paths) -> dict:
    """{seed: [test folders]}: tests_<seed> (every resolution) or tests_<seed>_<res> (one resolution each)."""
    out = {}
    for p in paths:
        out.setdefault(int(p.name.split('_')[1]), []).append(p)
    return out


def read_tests(folders, rk):
    """The <rk>_edger.csv of one split (in any of its test folders), or None if that resolution was not tested."""
    found = [f / f'{rk}_edger.csv' for f in folders if (f / f'{rk}_edger.csv').exists()]
    if len(found) > 1:
        raise SystemExit(f'{rk}_edger.csv is in more than one test folder: {found}')
    return pd.read_csv(found[0], dtype={'a': str, 'b': str}) if found else None


def merged_count(tested) -> int:
    """Rule 1's merges in one split: the pairs with 0 genes beyond the fold change."""
    return int((tested['de_treat'] == 0).sum())


def choose_start(merges_by_res):
    """The first start resolution at which the median number of merged pairs across splits is above 0; the last if
    none is."""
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
    ari = pd.DataFrame(1.0, index=seeds, columns=seeds)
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
        raise SystemExit(f'no cluster of the medoid split is found in {min_found} splits: lower clusters_min_found')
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


def describe(labels, obs: pd.DataFrame, column: str) -> pd.Series:
    """The two most common values of obs[column] in each cluster, with their shares (>= DESCRIBE_MIN); empty without
    the column (it is only a reading aid, so a missing column gives a warning, not an error)."""
    if not column:
        return pd.Series(dtype=str)
    if column not in obs:
        log.warning(f'clusters_describe: no obs column {column!r}; the clusters get no names')
        return pd.Series(dtype=str)
    t = pd.crosstab(labels, obs[column].astype(str).reindex(labels.index), normalize='index')
    return t.apply(lambda r: '; '.join(f'{k} {v:.0%}' for k, v in r.nlargest(2).items() if v >= DESCRIBE_MIN), axis=1)


def read_clusters(folder):
    """Half-A clusters of one split; barcodes and labels kept as written (no NA parsing, leading zeros kept)."""
    table = read_obs_table(folder / 'clusters_A.csv.gz')
    if table.index.has_duplicates:   # splits are aligned by barcode below (.loc), where a repeat would add rows
        raise ObsTableError(f'{folder}/clusters_A.csv.gz: barcodes occur more than once')
    return table


def renumber(final: pd.Series) -> dict:
    """Final cluster names 0, 1, ... by size (largest first; ties by the medoid number)."""
    sizes = final.value_counts()
    order = sorted(sizes.index, key=lambda c: (-sizes[c], int(c)))
    return {c: str(i) for i, c in enumerate(order)}


def split_check_summary(folders: dict) -> dict:
    """The split checks of every split (split_<seed>/split_check.json), flat so that uns can hold them: theta (the
    same in every split: it comes from all the counts) and the dispersion groups flagged as too coarse in at least
    half of the splits, with their median share of negative genes. Empty when the splits wrote no check."""
    checks = [json.loads((f / 'split_check.json').read_text()) for _, f in sorted(folders.items())
              if (f / 'split_check.json').exists()]
    if not checks:
        return {}
    groups = sorted({g for c in checks for g in c['groups']}, key=lambda x: (len(x), x))
    flagged = {g: sum(c['groups'].get(g, {}).get('coarse', False) for c in checks) for g in groups}
    coarse = [g for g in groups if flagged[g] * 2 >= len(checks)]
    theta = checks[0]['median theta']
    out = {'splits checked': len(checks), 'poisson-like genes': checks[0]['poisson-like genes'],
           'groups checked': len(groups),
           'coarse share': COARSE_SHARE, 'min nuclei': CHECK_MIN_NUCLEI, 'coarse groups': coarse,
           'coarse negative share': [round(float(np.median([c['groups'][g]['negative share'] for c in checks
                                                            if g in c['groups']])), 4) for g in coarse],
           'coarse splits': [flagged[g] for g in coarse],
           **({'half A min nuclei per gene': checks[0]['half A min nuclei per gene']}
              if 'half A min nuclei per gene' in checks[0] else {})}
    if theta is not None:                   # every gene Poisson-like: no median (uns holds no None, JSON no NaN)
        out['median theta'] = theta
    return out


def cmd_gate(args):
    """Print true when the median merged pairs across the splits at --resolution is above 0 (its start resolution:
    no later resolution is tested), else false."""
    by_seed = test_folders_by_seed(args.tests)
    n = [read_tests(f, res_key(args.resolution)) for f in by_seed.values()]
    if any(t is None for t in n):
        raise SystemExit(f'{res_key(args.resolution)}: a split has no tests')
    _, found = choose_start({args.resolution: [merged_count(t) for t in n]})
    print('true' if found else 'false')


def cmd_combine(args):
    # splits_summary.csv columns on the across-replicates pairs (not tested by rule 1; reported only). The names are
    # defined once, with the report table that reads them
    from reports.clusters_tables import NO_SHARED, UNPAIRED_ZERO
    folders = {int(p.name.split('_')[1]): p for p in args.splits}
    test_folders = test_folders_by_seed(args.tests)
    seeds = sorted(folders)
    if sorted(test_folders) != seeds:
        raise SystemExit(f'split folders {seeds} and test folders {sorted(test_folders)} do not match')
    resolutions = [float(r) for r in args.resolutions.split(',')]
    # the gate (clustersGate in the workflow) tests the resolutions in order and stops at the start resolution, so
    # the tested resolutions are the first ones, each in every split
    tests, merges_by_res = {}, {}
    for r in resolutions:
        t = {s: read_tests(test_folders[s], res_key(r)) for s in seeds}
        missing = [s for s, x in t.items() if x is None]
        if len(missing) == len(seeds):
            break
        if missing:
            raise SystemExit(f'{res_key(r)}: no tests for splits {missing}')
        tests[r] = t
        merges_by_res[r] = [merged_count(x) for x in t.values()]
    tested = list(tests)
    if not tested:
        raise SystemExit('no tests for any start resolution')
    start, merged_any = choose_start(merges_by_res)
    if not merged_any and len(tested) < len(resolutions):
        raise SystemExit(f'no start resolution in {[res_key(r) for r in tested]}, '
                         'and the later resolutions have no tests')
    tested = tested[:tested.index(start) + 1]             # tests after the start resolution (an older run) are unused
    rk = res_key(start)
    if not merged_any:
        log.warning(f'no split merges any pair at {args.resolutions}: using the last, {start:g}')
    log.info('pairs merged per split: ' + '; '.join(f'{res_key(r)}: {v}' for r, v in merges_by_res.items()) +
             f' -> start resolution {start:g}' +
             (f' (not tested: {", ".join(res_key(r) for r in resolutions[len(tested):])})'
              if len(tested) < len(resolutions) else ''))

    start_lab, lab, merged_pairs = {}, {}, {}
    for s in seeds:
        start_lab[s] = read_clusters(folders[s])[rk]
        lab[s], merged_pairs[s] = merge_split(start_lab[s], tests[start][s])
    idx = lab[seeds[0]].index
    lab = {s: lab[s].loc[idx] for s in seeds}
    start_lab = {s: start_lab[s].loc[idx] for s in seeds}
    ari = ari_matrix(lab)
    mean_ari = (ari.sum(1) - 1) / max(len(seeds) - 1, 1)
    medoid = int(mean_ari.idxmax())
    js, found, target = reproducible(lab, medoid, args.min_jaccard, args.min_found)
    med = lab[medoid]
    names = renumber(med.map(target))
    final = med.map(target).map(names)
    support = found / len(seeds)

    # every pair test of every split and resolution, with whether it merged its pair
    merge_tests = pd.concat([t.assign(split=s, resolution=r, merged=t['de_treat'] == 0)
                             for r in tested for s, t in tests[r].items()], ignore_index=True)
    merge_tests = merge_tests.rename(columns={'a': 'group1', 'b': 'group2'})
    merge_tests.insert(0, 'subset', args.subset_name)
    merge_tests.to_csv('merge_tests.csv.gz', index=False)
    per_split = [{'subset': args.subset_name, 'split': s, 'resolution': r,
                  'clusters': read_clusters(folders[s])[res_key(r)].nunique(),
                  'pairs tested': int(t['de_treat'].notna().sum()), 'pairs merged': int((t['de_treat'] == 0).sum()),
                  'pairs not tested': int(t['de_treat'].isna().sum()),
                  # no replicate column: no pair is across replicates, so empty (not 0)
                  UNPAIRED_ZERO: int((t['de_treat_unpaired'] == 0).sum()) if args.replicate else None,
                  # 0 shared replicates is always below clusters_min_replicates (minimum 1), so always across
                  NO_SHARED: int((t['replicates'] == 0).sum()) if args.replicate else None,
                  'clusters after merging': lab[s].nunique() if r == start else None,
                  'mean ARI to the other splits': round(float(mean_ari[s]), 3) if r == start else None,
                  'medoid': s == medoid and r == start}
                 for r in tested for s, t in tests[r].items()]
    # the resolutions after the start resolution: not tested, so their test columns stay empty
    per_split += [{'subset': args.subset_name, 'split': s, 'resolution': r,
                   'clusters': read_clusters(folders[s])[res_key(r)].nunique(), 'medoid': False}
                  for r in resolutions[len(tested):] for s in seeds]
    # Int64 keeps the counts as integers next to the empty cells of the untested resolutions
    counts = ['pairs tested', 'pairs merged', 'pairs not tested', UNPAIRED_ZERO, NO_SHARED]
    pd.DataFrame(per_split).astype(dict.fromkeys(counts, 'Int64')).to_csv('splits_summary.csv', index=False)
    ari.round(3).rename_axis('split').to_csv('ari.csv')
    pd.concat([pd.DataFrame({'subset': args.subset_name, 'barcode': idx, 'split': s,
                             'cluster_start': start_lab[s].to_numpy(), 'cluster_split': lab[s].to_numpy()})
               for s in seeds]).to_csv('splits.csv.gz', index=False)

    # one row per medoid cluster after rule 1, and the lineage of every starting cluster of the medoid split
    X, obs_all, genes, _ = read_scope(args.adata, args.replicate, args.scope)
    desc = describe(med, obs_all, args.describe)
    summary = pd.DataFrame({'nuclei': med.value_counts(), 'median best Jaccard': js.median(1).round(2),
                            'found in': found, 'kept': pd.Series({c: c == target[c] for c in found.index}),
                            'merged into': pd.Series(target), 'final cluster': pd.Series(target).map(names)})
    if len(desc):
        summary[args.describe] = desc
    summary = summary.loc[sorted(summary.index, key=int)].rename_axis('cluster after rule 1').reset_index()
    summary.insert(0, 'subset', args.subset_name)
    summary.to_csv('clusters_summary.csv', index=False)
    step1 = union_find(sorted(start_lab[medoid].unique(), key=int),
                       list(zip(merged_pairs[medoid]['a'], merged_pairs[medoid]['b'], strict=True)))
    merged = lambda a, b: 'kept' if a == b else f'merged into {b}'     # noqa: E731
    lineage = [{'subset': args.subset_name, 'starting cluster': c, 'nuclei': int((start_lab[medoid] == c).sum()),
                'rule 1 (neighbours, 0 genes)': merged(c, step1[c]), 'cluster after rule 1': step1[c],
                'found in': int(found[step1[c]]), 'rule 3 (found in splits)': merged(step1[c], target[step1[c]]),
                'final cluster': names[target[step1[c]]]}
               for c in sorted(start_lab[medoid].unique(), key=int)]
    pd.DataFrame(lineage).to_csv('lineage.csv', index=False)
    pd.DataFrame({'cluster': final, 'support': final.map(
        {names[c]: support[c] for c in set(target.values())})}).rename_axis('barcode').to_csv('clusters.csv')

    # the medoid split's half B again (same seed, same split), as test samples of the final clusters
    _, B = split_counts(X, dispersion_codes(obs_all, args.scope, args.replicate), medoid)
    pos = obs_all.index.get_indexer(idx)
    if (pos < 0).any():
        raise SystemExit(f'{int((pos < 0).sum())} nuclei of the splits are not in {args.adata}')
    B = B[pos]
    rep = obs_all[args.replicate].to_numpy()[pos] if args.replicate else None
    counts, table = test_samples(B, final.to_numpy(), rep, args.max_nuclei, args.seed)
    write_test_input('dge', counts, table)
    pd.Series(genes).to_csv('genes.txt', index=False, header=False)
    # nuclei with the gene detected, per final cluster (half B): the markers' pct_in and pct_out
    oh = pd.get_dummies(final.to_numpy()).astype(float)
    det = ((B > 0).T @ sp.csr_matrix(oh.to_numpy())).toarray()
    pd.DataFrame(det.astype(int), index=genes, columns=oh.columns).rename_axis('gene').to_csv('detected.csv.gz')

    Path('combine.json').write_text(json.dumps({
        'splits': len(seeds), 'split seeds': seeds, 'medoid split': medoid,
        'medoid mean ARI': round(float(mean_ari[medoid]), 4), 'start resolution': start,
        'start resolution found': merged_any, 'resolutions tried': resolutions,
        'resolutions tested': tested,
        'clusters at start': int(start_lab[medoid].nunique()), 'clusters after rule 1': int(med.nunique()),
        'clusters final': int(final.nunique()), 'test': PSEUDOBULK if args.replicate else NUCLEUS,
        'split check': split_check_summary(folders),
    }, indent=1))
    log.info(f'medoid split {medoid} (mean ARI {mean_ari[medoid]:.3f}); final: {final.nunique()} clusters')


# ---- finish ----------------------------------------------------------------------------------------------------
def markers_with_detection(markers: pd.DataFrame, detected: pd.DataFrame, sizes: pd.Series) -> pd.DataFrame:
    """Add pct_in (share of the cluster's nuclei with the gene, half B) and pct_out (share of all other nuclei)."""
    if markers.empty:
        return markers.assign(pct_in=pd.Series(dtype=float), pct_out=pd.Series(dtype=float))
    total = detected.sum(1)
    c = markers['cluster'].astype(str)
    d_in = detected.to_numpy()[detected.index.get_indexer(markers['gene']), detected.columns.get_indexer(c)]
    n_in = sizes.reindex(c).to_numpy()
    out = markers.copy()
    out['pct_in'] = np.round(d_in / n_in, 3)
    out['pct_out'] = np.round((total.reindex(markers['gene']).to_numpy() - d_in) / (sizes.sum() - n_in), 3)
    return out


def log_normalise(X, target: float = 1e4):
    """Counts scaled to `target` per nucleus, then natural log1p (what the communication contract checks)."""
    X = sp.csr_matrix(X, dtype=np.float32)
    totals = np.asarray(X.sum(1)).ravel()
    scale = np.divide(target, totals, out=np.zeros_like(totals, dtype=float), where=totals > 0)
    X = sp.diags(scale.astype(np.float32)) @ X
    X.data = np.log1p(X.data)
    return X.tocsr()


def stable_signs(M: np.ndarray) -> np.ndarray:
    """Each column with its largest absolute value positive: eigenvector signs are arbitrary, so a re-run may flip
    them; this keeps a stored basis the same between runs (distances do not change)."""
    M = np.asarray(M)
    if M.ndim != 2 or not M.size:
        return M
    flip = np.sign(M[np.abs(M).argmax(0), np.arange(M.shape[1])])
    return M * np.where(flip == 0, 1, flip)


def tables_with_subset(subset: str, frames: dict):
    """Write each table as <name>.csv.gz with `subset` as its first column."""
    for name, df in frames.items():
        df = df.copy()
        if 'subset' not in df:
            df.insert(0, 'subset', subset)
        df.to_csv(f'{name}.csv.gz', index=False)


def dge_settings(fit_info: str) -> dict:
    """clusters_edger.R's fixed settings, from its fit_info 'setting' lines: the camera set size [min, max] and the
    expression filter in words. Empty for a fit_info without them (an older run)."""
    out = {}
    for line in fit_info.splitlines():
        if line.startswith(SETTING + 'camera set size '):
            out['camera set size'] = [int(v) for v in line.split()[-2:]]
        elif line.startswith(SETTING + 'expression filter '):
            out['expression filter'] = line.removeprefix(SETTING + 'expression filter ')
    return out


def cmd_finish(args):
    from reports.clusters_tables import REST
    from core.excel import write_sheets
    from reports.palette import projection_palette
    scope = args.scope
    k = lambda thing: key(thing, scope)          # noqa: E731
    adata = ad.read_h5ad(args.adata)
    labels = read_obs_table(args.clusters)                  # barcodes as written ('NA' stays a barcode)
    labels = labels.reindex(adata.obs_names)
    if labels['cluster'].isna().any():
        raise SystemExit(f'{int(labels["cluster"].isna().sum())} nuclei of the scope have no cluster')
    order = sorted(labels['cluster'].unique(), key=int)
    adata.obs[k('cluster')] = pd.Categorical(labels['cluster'], categories=order)
    adata.obs[k('cluster_support')] = labels['support'].astype(float)
    for b in [o for o in adata.obsm if o.startswith(('X_basis', 'X_ms_spectral', 'X_spectral'))]:
        adata.obsm[b] = stable_signs(adata.obsm[b])
    adata.layers['counts'] = sp.csr_matrix(adata.X, dtype=np.float32)    # no copy: X is replaced below
    adata.X = log_normalise(adata.X)
    try:
        palette = projection_palette(adata, k('cluster'), k('X_projection').removeprefix('X_'))
        adata.uns[f'{k("cluster")}_colors'] = [palette[str(c)] for c in order]
    except ValueError as e:                         # more clusters than the palette holds: scanpy's own colours
        log.warning(f'{e}; the clusters get scanpy\'s default colours')

    # the long tables: the R tables with the subset column, the markers with detection shares
    read = lambda f: pd.read_csv(f, dtype={'a': str, 'b': str, 'cluster': str, 'group1': str, 'group2': str})  # noqa
    detected = pd.read_csv(args.detected, index_col='gene')
    sizes = adata.obs[k('cluster')].value_counts().reindex(detected.columns).astype(float)
    markers = markers_with_detection(read(args.markers), detected, sizes)
    pairs, camera = read(args.pair_summary), read(args.camera)
    tables_with_subset(args.subset_name, {'dge_pairs': read(args.dge_pairs), 'dge_markers': markers,
                                          'camera_go': camera, 'pair_summary': pairs})
    # mean log CPM per cluster (gene x cluster), for dot plots
    pd.read_csv(args.logcpm, index_col=0).rename_axis('gene').to_csv('cluster_logcpm.csv.gz')

    # one Excel tab per cluster: its markers against the rest (unique markers first), and
    # camera GO for the same contrast, side by side
    combine = json.loads(Path(args.combine).read_text())
    sheets = {f'cluster {c}': [
        markers[markers['cluster'] == c].sort_values(['unique', 'logFC'], ascending=False).drop(columns='cluster'),
        camera[(camera['contrast'] == REST) & (camera['group1'] == c)].sort_values('p')
        .drop(columns=['contrast', 'group1', 'group2'])] for c in order}
    settings = json.loads(args.settings)
    fit_info = Path(args.fit_info).read_text()
    gmt = not re.search(f'^{NO_GMT}$', fit_info, re.M)                  # clusters_edger.R's fit_info line
    dge = dge_settings(fit_info)
    size = '-'.join(map(str, dge.get('camera set size', [])))
    go = ('camera, GO biological process, the same contrast' if len(camera) else
          f'none (no GO set of {size or "the allowed size of"} tested genes)' if gmt else 'none (no GO gene sets)')
    names = describe(adata.obs[k('cluster')].astype(str), adata.obs, settings.get('clusters_describe') or '')
    info = {'subset': args.subset_name, 'nuclei': adata.n_obs, 'clusters': len(order), 'test': combine['test'],
            'markers': ('each cluster against the pooled nuclei of the other clusters' if combine['test'] == NUCLEUS
                        else 'each cluster against the mean of the other clusters') +
                       ' (edgeR, half B of the medoid split); '
                       'unique = up against every other cluster it was tested against (a pair that shares no '
                       'replicate is not tested); min_logFC_vs_others covers the same clusters',
            'GO': go,
            **settings}
    write_sheets(f'{k("clusters")}.xlsx', sheets, info)

    # the record topometry.py started: its settings move to topometry_settings, the versions are merged
    rec = dict(adata.uns.get(k('clusters'), {}))
    rec['topometry_settings'] = rec.pop('settings', {})
    rec.update({'combine': combine, 'fit_info': fit_info, 'dge settings': dge,
                'settings': settings, 'names': names.to_dict(), 'columns': {'cluster': k('cluster'),
                'support': k('cluster_support'), 'projection': k('X_projection'), 'basis': k('X_basis'),
                'connectivities': k('connectivities')},
                'versions': {**dict(rec.get('versions', {})), 'scanpy': version('scanpy'),
                             'anndata': version('anndata')}})
    adata.uns[k('clusters')] = rec
    write_plain(adata, args.out)
    log.info(f'{adata.n_obs:,} nuclei, {len(order)} clusters -> {args.out}')


# ---- command line ----------------------------------------------------------------------------------------------
def build_parser():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = p.add_subparsers(dest='command', required=True)
    pr = sub.add_parser('prepare', help='the scope\'s nuclei and genes')
    pr.add_argument('--adata', required=True)
    pr.add_argument('--scope', default='', help='subset name; empty for the whole data')
    pr.add_argument('--where', default='', help='JSON {column: value or [values]}; empty for the whole data')
    pr.add_argument('--min-cells', type=int, default=3)
    pr.add_argument('--replicate', default='', help='obs column with the replicate; empty = none')
    pr.add_argument('--dispersion-groups', default='',
                    help='clusters_dispersion_groups column, checked here before TopOMetry')
    pr.add_argument('--out', required=True)
    g = sub.add_parser('groups', help='the dispersion groups of the count split')
    g.add_argument('--adata', required=True, help='the scope\'s AnnData (prepare + topometry.py)')
    g.add_argument('--scope', default='')
    g.add_argument('--replicate', default='', help='obs column of the replicate (for the group sizes in the record)')
    g.add_argument('--column', default='', help='obs column of the groups; empty = Leiden at --resolution')
    g.add_argument('--resolution', type=float, default=0.4)
    g.add_argument('--leiden', choices=('igraph', 'leidenalg'), default='igraph')
    g.add_argument('--seed', type=int, default=444)
    g.add_argument('--out', required=True)
    for name in ('split', 'combine'):
        s = sub.add_parser(name)
        s.add_argument('--adata', required=True, help='the scope\'s AnnData (prepare, topometry.py and groups)')
        s.add_argument('--scope', default='', help='subset name; empty for the whole data')
        s.add_argument('--replicate', default='', help='obs column of the replicate; empty = nucleus-level tests')
        s.add_argument('--resolutions', required=True, help='start resolutions, comma-separated, in order')
        s.add_argument('--max-nuclei', type=int, default=1000)
        s.add_argument('--seed', type=int, default=444)
    sp_ = sub.choices['split']
    sp_.add_argument('--split-seed', type=int, required=True)
    sp_.add_argument('--min-share', type=float, default=0.02)
    sp_.add_argument('--leiden', choices=('igraph', 'leidenalg'), default='igraph')
    sp_.add_argument('--cpus', type=int, default=1)
    add_graph_args(sp_)                 # the TopOMetry graph settings, as bin/topometry.py reads them
    c = sub.choices['combine']
    c.add_argument('--splits', type=Path, nargs='+', required=True, help='folders split_<seed> (clusters.py split)')
    c.add_argument('--tests', type=Path, nargs='+', required=True,
                   help='folders tests_<seed> or tests_<seed>_<res> (clusters_edger.R)')
    c.add_argument('--min-jaccard', type=float, default=0.6)
    c.add_argument('--min-found', type=int, default=5)
    c.add_argument('--describe', default='', help='obs column named next to each cluster (its two commonest values)')
    c.add_argument('--subset-name', default='all', help='the subset column of the tables')
    gt = sub.add_parser('gate', help='whether one start resolution is the start resolution (median merged pairs > 0)')
    gt.add_argument('--resolution', type=float, required=True)
    gt.add_argument('--tests', type=Path, nargs='+', required=True, help='every split\'s test folder of the resolution')
    f = sub.add_parser('finish')
    f.add_argument('--adata', required=True)
    f.add_argument('--scope', default='')
    f.add_argument('--subset-name', default='all')
    for name in ('clusters', 'detected', 'markers', 'dge-pairs', 'pair-summary', 'camera', 'logcpm', 'combine',
                 'fit-info'):
        f.add_argument(f'--{name}', required=True)
    f.add_argument('--settings', default='{}', help='JSON: the stage settings, for the record')
    f.add_argument('--out', required=True)
    return p


def main(argv=None):
    args = build_parser().parse_args(argv)
    commands = {'prepare': cmd_prepare, 'groups': cmd_groups, 'split': cmd_split, 'combine': cmd_combine,
                'gate': cmd_gate, 'finish': cmd_finish}
    commands[args.command](args)


if __name__ == '__main__':
    setup_logging()
    main()
