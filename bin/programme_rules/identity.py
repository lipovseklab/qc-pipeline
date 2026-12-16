"""What each GEP is: identity across clusters, or a state inside them.

The agreed rules (docs/concepts/interpreting-programmes.md, "Marker genes and programme genes"):
- eta²: the share of the variance of usage that the clusters explain (one-way ANOVA). Reported, never a filter.
- Active clusters: the clusters where the GEP is active, those before the knee of the cluster mean usages, sorted
  high to low (Kneedle).
- Marker genes: of the top genes by cNMF score, those whose group-mean expression follows group-mean usage across
  cluster (x order) groups (`membership.gep_membership`).
- Programme genes, per active cluster: of the same top genes, those whose expression follows usage across the nuclei of
  that cluster: Spearman rho > the cut-off. rho < -cut-off marks genes against the programme.
- Enrichment inside a cluster: decoupler ULM on the within-cluster rho of every gene detected in at least
  `MIN_DETECTED` of the cluster's nuclei, both directions.
- Scores per nucleus: scanpy.tl.score_genes of the marker genes (every nucleus) and of each cluster's programme genes
  (that cluster's nuclei only; NaN elsewhere).
"""
from __future__ import annotations

from typing import Dict, List, Sequence

import numpy as np
import pandas as pd
import scipy.sparse as sp
from scipy.stats import rankdata

MIN_DETECTED = 0.05     # genes in the within-cluster enrichment: detected in at least this share of the cluster
GENE_CHUNK = 2000       # genes ranked at a time (bounds the memory of the dense rank matrix)


def eta2(usage: pd.DataFrame, labels: pd.Series) -> pd.Series:
    """Per GEP (column of `usage`): between-cluster sum of squares / total sum of squares of usage."""
    means = usage.groupby(labels.to_numpy()).transform('mean')
    total = ((usage - usage.mean()) ** 2).sum()
    return ((means - usage.mean()) ** 2).sum() / total.replace(0, np.nan)


def knee_index(sorted_means: np.ndarray) -> int:
    """Number of clusters before the knee of cluster mean usages sorted high to low (Kneedle on the normalised curve).
    A curve that falls fast (convex): the clusters before the point furthest below the straight line from the first to
    the last value. A curve that stays high, then falls (concave): the clusters up to the point furthest above it,
    i.e. the last high one. At least 1."""
    y = np.asarray(sorted_means, dtype=float)
    if len(y) < 3 or y.max() == y.min():
        return 1
    x = np.linspace(0, 1, len(y))
    yn = (y - y.min()) / (y.max() - y.min())
    below, above = (1 - x) - yn, yn - (1 - x)          # distance below / above the line from (0, 1) to (1, 0)
    if above.max() > below.max():
        return int(np.argmax(above)) + 1
    return max(int(np.argmax(below)), 1)


def cluster_means(usage: pd.DataFrame, labels: pd.Series, min_cells: int) -> pd.DataFrame:
    """Mean usage per cluster (clusters x GEPs), clusters with at least `min_cells` nuclei only."""
    sizes = labels.value_counts()
    keep = labels.isin(sizes.index[sizes >= min_cells])
    return usage[keep.to_numpy()].groupby(labels[keep].to_numpy()).mean()


def using_clusters(means: pd.DataFrame) -> Dict[str, List[str]]:
    """Per GEP: the clusters before the knee of its sorted cluster means, highest first."""
    out = {}
    for gep in means.columns:
        s = means[gep].sort_values(ascending=False)
        out[gep] = [str(c) for c in s.index[:knee_index(s.to_numpy())]]
    return out


def _centred_ranks(m: np.ndarray) -> np.ndarray:
    r = rankdata(m, axis=0).astype(np.float32)
    r -= r.mean(axis=0)
    return r


def _rho(u: np.ndarray, X) -> np.ndarray:
    """Spearman rho of each column of `u` (nuclei x GEPs) with each column of `X` (nuclei x genes): GEPs x genes."""
    U = _centred_ranks(u)
    un = np.sqrt((U ** 2).sum(0))
    out = np.empty((u.shape[1], X.shape[1]), dtype=np.float32)
    for s in range(0, X.shape[1], GENE_CHUNK):
        block = X[:, s:s + GENE_CHUNK]
        R = _centred_ranks(block.toarray() if sp.issparse(block) else np.asarray(block))
        with np.errstate(invalid='ignore', divide='ignore'):
            out[:, s:s + GENE_CHUNK] = (U.T @ R) / (un[:, None] * np.sqrt((R ** 2).sum(0))[None, :])
    return out


def within_rho(X, genes: Sequence[str], usage: pd.DataFrame, labels: pd.Series, using: Dict[str, List[str]],
               top: Dict[str, Sequence[str]]) -> tuple:
    """Within-cluster Spearman rho of expression with usage, for every GEP and each of its active clusters.

    X: log-normalised expression (nuclei x genes, rows in the order of `usage`); `top`: the tested genes of each GEP.
    Returns (programme: long table gep, cluster, gene, rho, detected, nuclei for the top genes;
             ranking: {(gep, cluster): rho of every gene detected in >= MIN_DETECTED of the cluster}).
    """
    X = sp.csr_matrix(X) if not sp.issparse(X) else X.tocsr()
    genes = pd.Index(genes)
    by_cluster: Dict[str, List[str]] = {}
    for gep, clusters in using.items():
        for c in clusters:
            by_cluster.setdefault(c, []).append(gep)
    rows, ranking = [], {}
    lab = labels.astype(str).to_numpy()
    for c, geps in by_cluster.items():
        idx = np.flatnonzero(lab == c)
        Xc = X[idx]
        detected = np.asarray((Xc > 0).mean(axis=0)).ravel()
        wanted = set(np.flatnonzero(detected >= MIN_DETECTED))
        for gep in geps:
            wanted |= set(genes.get_indexer([g for g in top[gep] if g in genes]))
        cols = np.array(sorted(wanted), dtype=int)
        rho = _rho(usage.iloc[idx][geps].to_numpy(), Xc[:, cols])
        names = genes[cols]
        for i, gep in enumerate(geps):
            series = pd.Series(rho[i], index=names)
            ranking[(gep, c)] = series[detected[cols] >= MIN_DETECTED].dropna()
            t = [g for g in top[gep] if g in series.index]
            rows.append(pd.DataFrame({'gep': gep, 'cluster': c, 'gene': t, 'rho': series[t].to_numpy(),
                                      'detected': detected[genes.get_indexer(t)], 'nuclei': len(idx)}))
    programme = pd.concat(rows, ignore_index=True) if rows else pd.DataFrame(
        columns=['gep', 'cluster', 'gene', 'rho', 'detected', 'nuclei'])
    return programme, ranking


def score(adata, genes: Sequence[str], mask: np.ndarray | None = None, seed: int = 0) -> np.ndarray:
    """scanpy.tl.score_genes of `genes` on X (log-normalised), on the nuclei of `mask` (all if None); NaN outside it
    and when no gene is given."""
    import anndata as ad
    import scanpy as sc
    out = np.full(adata.n_obs, np.nan)
    genes = [g for g in genes if g in adata.var_names]
    if not genes:
        return out
    idx = np.arange(adata.n_obs) if mask is None else np.flatnonzero(mask)
    # a mask: an X-only AnnData of its nuclei (every gene stays, for the control genes), not a copy of the whole subset
    sub = adata if mask is None else ad.AnnData(X=adata.X[idx], var=pd.DataFrame(index=adata.var_names))
    # use_raw=False: scanpy uses .raw when it exists, and .raw may hold counts (the programmes contract allows it)
    sc.tl.score_genes(sub, genes, score_name='_score', random_state=seed, copy=False, use_raw=False)
    out[idx] = sub.obs['_score'].to_numpy()
    if mask is None:
        del adata.obs['_score']
    return out
