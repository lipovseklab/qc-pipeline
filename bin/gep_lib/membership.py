"""Which genes belong to a GEP: the membership rule.

A gene's cNMF score says how specific it is to a GEP, not whether its expression follows the GEP across the data. So
the top-scoring genes of each GEP are tested against the GEP's usage across groups of cells (cluster x age groups by
default): the group-mean log-normalised expression of the gene must follow the group-mean usage of the GEP, with a
linear-regression R² above `min_r2` and a positive slope, and a Spearman correlation above `min_rho` (as in
Tsukahara et al. 2021, Cell 184:6326, and Brann et al. 2026, Cell, doi 10.1016/j.cell.2026.03.051).
"""
from __future__ import annotations

from typing import Dict, List, Optional, Sequence, Tuple

import anndata as ad
import numpy as np
import pandas as pd
import scipy.sparse as sp
from scipy.stats import rankdata

from .io import gep_number

TOP_GENES = 200       # top genes per GEP (by cNMF gene score) that are tested
MIN_R2 = 0.5          # linear regression of group-mean expression on group-mean usage
MIN_RHO = 0.5         # Spearman correlation of the same values
MIN_GROUPS = 5        # fewer groups than this: the correlations mean little, so no gene is kept by the rule


def membership_groups(obs: pd.DataFrame, columns: Sequence[str], min_cells: int) -> pd.Series:
    """The group of every cell ('cluster | age'), or None for cells in groups with fewer than `min_cells` cells.
    Columns missing from `obs` are left out (e.g. no age column: groups are the clusters)."""
    present = [c for c in columns if c in obs]
    if not present:
        raise ValueError(f'none of {list(columns)} is a column of obs')
    labels = obs[present[0]].astype(str)
    for col in present[1:]:
        labels = labels + ' | ' + obs[col].astype(str)
    missing = obs[present].isna().any(axis=1)
    labels = labels.mask(missing)
    sizes = labels.value_counts()
    return labels.where(labels.isin(sizes.index[sizes >= min_cells]))


def group_means(values, labels: pd.Series) -> Tuple[np.ndarray, List[str]]:
    """Mean of each column of `values` (cells x features, dense or sparse) within each group of `labels` (None = not
    in any group). Returns (groups x features array, group names)."""
    codes, names = pd.factorize(labels, sort=True)      # None -> -1
    keep = codes >= 0
    n = len(names)
    rows = codes[keep]
    indicator = sp.csr_matrix((np.ones(len(rows)), (rows, np.flatnonzero(keep))), shape=(n, len(labels)))
    sizes = np.asarray(indicator.sum(axis=1)).ravel()
    sums = indicator @ values
    sums = sums.toarray() if sp.issparse(sums) else np.asarray(sums)
    return sums / sizes[:, None], [str(x) for x in names]


def _correlations(x: np.ndarray, y: np.ndarray) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
    """For one vector `x` (groups) against each column of `y` (groups x genes): R² of the linear regression, the sign of
    its slope (-1, 0, 1) and the Spearman correlation. NaN where a variable does not vary or there are < 3 groups."""
    n_genes = y.shape[1]
    nan = np.full(n_genes, np.nan)
    if len(x) < 3 or np.ptp(x) == 0:
        return nan, np.zeros(n_genes), nan.copy()

    def pearson(a, b):
        a = a - a.mean()
        b = b - b.mean(axis=0)
        denom = np.sqrt((a ** 2).sum() * (b ** 2).sum(axis=0))
        with np.errstate(invalid='ignore', divide='ignore'):
            return np.where(denom > 0, (a @ b) / denom, np.nan)

    r = pearson(x, y)
    rho = pearson(rankdata(x), rankdata(y, axis=0))
    return r ** 2, np.sign(np.nan_to_num(r)), rho


def gep_membership(logn: ad.AnnData, usage: pd.DataFrame, scores: pd.DataFrame, labels: pd.Series,
                   top: int = TOP_GENES, min_r2: float = MIN_R2, min_rho: float = MIN_RHO,
                   min_groups: int = MIN_GROUPS, min_cells: int = 20) -> pd.DataFrame:
    """The membership rule for every GEP.

    Parameters
    ----------
    logn : log-normalised expression of the cells (cells in the same order as `usage` and `labels`)
    usage : cells x GEPs usages (columns 'GEP_1'...); cells with missing usages are left out
    scores : genes x GEPs cNMF gene scores (gene_spectra_score)
    labels : the group of each cell (`membership_groups`); None = left out
    top : genes tested per GEP, by score
    min_r2, min_rho : a gene is kept if R² > min_r2 with a positive slope and Spearman rho > min_rho
    min_groups : with fewer groups than this, R² and rho are still reported but no gene is kept (every GEP then falls
        back to its top genes by score, see `gep_gene_lists`)
    min_cells : smallest group, counting only cells with a usage for every GEP (cells without one are left out first)

    Returns one row per tested gene: gep, gene, rank (by score), score, r2, spearman, slope_sign ('positive',
    'negative' or ''), kept; and the number of groups used (n_groups). Genes not in `logn` have no r2 and are not kept.
    """
    labels = pd.Series(np.asarray(labels, dtype=object), index=usage.index)
    labels = labels.where(usage.notna().all(axis=1).to_numpy())
    sizes = labels.value_counts()          # cells with usages only
    labels = labels.where(labels.isin(sizes.index[sizes >= min_cells]))
    mean_usage, groups = group_means(usage.fillna(0).to_numpy(dtype=float), labels)

    tested = {gep: scores[gep].dropna().sort_values(ascending=False).index[:top] for gep in scores.columns}
    genes = [g for g in dict.fromkeys(g for idx in tested.values() for g in idx) if g in logn.var_names]
    X = logn[:, genes].X
    mean_expr, _ = group_means(X if sp.issparse(X) else np.asarray(X, dtype=float), labels)
    column = {g: i for i, g in enumerate(genes)}

    enough = len(groups) >= min_groups
    rows = []
    for j, gep in enumerate(usage.columns):
        if gep not in tested:
            continue
        names = list(tested[gep])
        found = [g for g in names if g in column]
        r2, sign, rho = _correlations(mean_usage[:, j], mean_expr[:, [column[g] for g in found]])
        stats = {g: (r2[i], sign[i], rho[i]) for i, g in enumerate(found)}
        for rank, gene in enumerate(names, start=1):
            a, s, b = stats.get(gene, (np.nan, 0, np.nan))
            rows.append((gep_number(gep), gene, rank, float(scores.loc[gene, gep]), a, b,
                         {1: 'positive', -1: 'negative'}.get(int(s), ''),
                         bool(enough and a > min_r2 and s > 0 and b > min_rho)))
    table = pd.DataFrame(rows, columns=['gep', 'gene', 'rank', 'score', 'r2', 'spearman', 'slope_sign', 'kept'])
    table['n_groups'] = len(groups)
    return table


def kept_genes_table(membership: pd.DataFrame, geps: Optional[Sequence[int]] = None) -> pd.DataFrame:
    """The kept genes of each GEP in score order, in the layout of `io.top_genes`: one column per GEP ('GEP_1', ...),
    best gene first. Columns are padded with empty cells; a GEP that keeps no gene has an empty column (no fallback)."""
    geps = list(geps) if geps is not None else sorted(membership['gep'].unique())
    columns = {}
    for gep in geps:
        sub = membership[(membership['gep'] == gep) & membership['kept']].sort_values('rank')
        columns[f'GEP_{gep}'] = pd.Series(list(sub['gene']), dtype=object)
    return pd.DataFrame(columns).reindex(columns=list(columns))


def gep_gene_lists(membership: pd.DataFrame, geps: Optional[Sequence[int]] = None) -> Tuple[Dict[str, list], List[int]]:
    """The genes of each GEP, best score first: the kept genes, or, for a GEP that keeps none, every tested gene.

    Returns ({'GEP_1': [genes], ...}, [GEP numbers that fell back to the top genes by score]).
    """
    geps = list(geps) if geps is not None else sorted(membership['gep'].unique())
    lists, fallback = {}, []
    for gep in geps:
        sub = membership[membership['gep'] == gep].sort_values('rank')
        kept = list(sub.loc[sub['kept'], 'gene'])
        if not kept:
            fallback.append(int(gep))
        lists[f'GEP_{gep}'] = kept or list(sub['gene'])
    return lists, fallback
