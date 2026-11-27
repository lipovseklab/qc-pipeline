"""Diffusion smoothing of gene expression over a cell graph (as in MAGIC), for display only.

Smoothed values are averages over neighbouring cells. They are never used for statistics and never stored in the AnnData.
"""
from __future__ import annotations

from typing import Optional, Tuple

import anndata as ad
import numpy as np
import scanpy as sc
import scipy.sparse as sp

TOPOMETRY_GRAPH = 'topometry_connectivities_ms'   # row-normalised, it closely matches TopoMetry's msZ operator


def row_normalise(graph) -> sp.csr_matrix:
    """Turn a cell x cell affinity matrix into a Markov operator (each row sums to 1; empty rows keep their value)."""
    graph = sp.csr_matrix(graph, dtype=float)
    total = np.asarray(graph.sum(axis=1)).ravel()
    empty = total == 0
    scale = np.divide(1.0, total, out=np.zeros_like(total), where=~empty)
    return (sp.diags(scale) @ graph + sp.diags(empty.astype(float))).tocsr()


def smoothing_operator(adata: ad.AnnData, graph: str = 'auto') -> Tuple[Optional[sp.csr_matrix], str]:
    """(operator, name of the graph) for smoothing; (None, reason) if there is nothing to smooth over.

    `graph`: 'auto' (TopoMetry graph, else obsp['connectivities'], else nearest neighbours on obsm['X_pca']),
    or the name of an obsp affinity matrix, or of an obsm representation to find neighbours in.
    """
    if graph == 'auto':
        graph = next((g for g in (TOPOMETRY_GRAPH, 'connectivities') if g in adata.obsp),
                     'X_pca' if 'X_pca' in adata.obsm else None)
        if graph is None:
            return None, 'no TopoMetry graph, connectivities or X_pca in the AnnData'
    if graph in adata.obsp:
        return row_normalise(adata.obsp[graph]), graph
    if graph in adata.obsm:
        tmp = ad.AnnData(obs=adata.obs[[]].copy(), obsm={graph: adata.obsm[graph]})
        sc.pp.neighbors(tmp, use_rep=graph, n_neighbors=15)
        return row_normalise(tmp.obsp['connectivities']), f'neighbours on {graph}'
    return None, f'{graph!r} is neither in adata.obsp nor adata.obsm'


def smooth(operator: sp.csr_matrix, values, steps: int) -> np.ndarray:
    """Apply `operator` to `values` (cells x genes, dense or sparse) `steps` times. The input is not changed."""
    out = values.toarray() if sp.issparse(values) else np.array(values, dtype=float)
    for _ in range(int(steps)):
        out = operator @ out
    return np.asarray(out)


def smoothed_expression(expr: ad.AnnData, operator: sp.csr_matrix, steps: int) -> ad.AnnData:
    """A new AnnData like `expr` (same cells, genes and embeddings) holding smoothed values."""
    out = ad.AnnData(X=smooth(operator, expr.X, steps), obs=expr.obs.copy(), var=expr.var.copy())
    for key, value in expr.obsm.items():
        out.obsm[key] = value
    return out
