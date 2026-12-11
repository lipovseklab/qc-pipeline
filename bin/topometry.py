#!/usr/bin/env python3
"""TopOMetry on raw counts: bases, maps and their evaluation, then Leiden clusters on the graph of the chosen basis.

Order:
1. TopOMetry's preprocessing (normalise, log, highly variable genes, scale) on a copy; the counts stay in .raw.
2. PCA baseline (--pca-comps computed, --pca-npcs used for its graph and UMAP), for comparison.
3. TopOMetry's bases (spectral scaffolds, diffusion and multiscale diffusion) and maps (--projections).
4. Intrinsic dimension and the geometry-preservation scores of every basis and map (evaluate first).
5. The basis: --basis, or with 'auto' the basis with the best scores (SP, then PF1, then PJS). The map: the best-scoring
   map made from that basis. The graph: the basis's own graph (TopOMetry's refined diffusion operator; for PCA, a
   cosine kNN graph).
6. Leiden at every --resolutions on that graph only (seed --seed); the clusters at --resolution are cluster_<scope>.

Every name holds the scope: qc for the QC stage, the subset name later. So a later run on the same AnnData adds its
own set:
- var: highly_variable_<scope>
- obsm: X_basis_<scope>, X_projection_<scope>, and every map as X_<map>_<scope>
- obsp: connectivities_<scope>
- obs: cluster_<scope>_res<r> and cluster_<scope>
- uns[<scope>]: the choices, the scores, the intrinsic dimension and the eigenvalues
The script makes no figures. The reports draw them.
"""
import argparse
import json
import logging
import sys
from importlib.metadata import version
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
import scanpy as sc
import scipy.sparse as sp
import topo as tp

sys.path.insert(0, str(Path(__file__).resolve().parent))   # bin/ modules, wherever this runs from
from plain_strings import write_plain  # noqa: E402

log = logging.getLogger('topometry')

# each basis with the maps made from it and the graph its clusters use
BASES = {'ms_spectral_scaffold': {'maps': ('msTopoMAP', 'msTopoPaCMAP'), 'graph': 'P_of_msZ'},
         'spectral_scaffold': {'maps': ('TopoMAP', 'TopoPaCMAP'), 'graph': 'P_of_Z'},
         'pca': {'maps': ('UMAP_on_PCA',), 'graph': None}}


def build_parser():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument('--adata', required=True)
    p.add_argument('--scope', default='qc', help='name added to every key this run writes')
    p.add_argument('--basis', default='auto', choices=['auto', *BASES])
    p.add_argument('--resolutions', default='0.2,0.4,0.6,0.8,1,1.2', help='comma-separated Leiden resolutions')
    p.add_argument('--resolution', type=float, default=0.4, help='the resolution of cluster_<scope>')
    p.add_argument('--leiden', choices=('igraph', 'leidenalg'), default='igraph')
    p.add_argument('--n-neighbors', type=int, default=30)
    p.add_argument('--projections', default='MAP,PaCMAP')
    p.add_argument('--n-hvgs', type=int, default=0, help="0 = TopOMetry's own number")
    p.add_argument('--id-method', choices=('fsa', 'mle'), default='fsa')
    p.add_argument('--id-ks', type=int, default=50)
    p.add_argument('--id-quantile', type=float, default=0.99)
    p.add_argument('--id-min-components', type=int, default=128)
    p.add_argument('--id-max-components', type=int, default=1024)
    p.add_argument('--pca-comps', type=int, default=100)
    p.add_argument('--pca-npcs', type=int, default=40)
    p.add_argument('--n-jobs', type=int, default=-1, help='-1 = all cores')
    p.add_argument('--seed', type=int, default=444)
    p.add_argument('--cnmf-outputs', action='store_true',
                   help='also write hvgs_<scope>.csv and counts_<scope>.h5ad (raw counts, genes in >= --min-cells '
                        'nuclei) for cNMF; genes in fewer nuclei are removed before the HVGs are chosen')
    p.add_argument('--min-cells', type=int, default=3)
    p.add_argument('--out', default='')
    return p


def raw_counts(adata: ad.AnnData, scope: str) -> ad.AnnData:
    """A new AnnData with all genes' raw counts and nothing else (TopOMetry scores every obsm key it finds, so earlier
    embeddings stay out). Only the count matrix is copied. QC scope: X, the matrix the contract check tested (a .raw
    there may be anything). Other scopes: .raw if present, else the counts layer, else X. Stops if not counts."""
    if scope != 'qc' and adata.raw is not None:
        X, genes = adata.raw.X, adata.raw.var_names
    else:
        X = adata.layers['counts'] if scope != 'qc' and 'counts' in adata.layers else adata.X
        genes = adata.var_names
    sample = X.data[:1000] if sp.issparse(X) else np.asarray(X).ravel()[:1000]
    if not np.allclose(sample, np.round(sample)):
        raise SystemExit('TopOMetry needs raw counts (it chooses its own highly variable genes); X holds non-integers')
    return ad.AnnData(X=X.copy(), obs=pd.DataFrame(index=adata.obs_names), var=pd.DataFrame(index=genes))


def pca_baseline(adata, comps, npcs, n_neighbors, seed):
    """PCA on the scaled HVGs, its cosine kNN graph and a UMAP: the baseline the TopOMetry bases are compared with."""
    comps = min(comps, adata.n_obs - 1, adata.n_vars - 1)       # arpack needs fewer than min(nuclei, genes)
    sc.pp.pca(adata, n_comps=comps, random_state=seed)
    sc.pp.neighbors(adata, n_neighbors=n_neighbors, n_pcs=min(npcs, comps), use_rep='X_pca', metric='cosine',
                    key_added='pca', random_state=seed)
    sc.tl.umap(adata, neighbors_key='pca', random_state=seed)
    adata.obsm['X_UMAP_on_PCA'] = adata.obsm.pop('X_umap')


def choose(evaluation: pd.DataFrame, basis: str) -> tuple[str, str]:
    """The basis (given, or the best by SP, then PF1, then PJS) and the best map made from it (mean of the scores)."""
    ev = evaluation.set_index('representation') if 'representation' in evaluation else evaluation
    if basis == 'auto':
        bases = ev.loc[ev.index.isin(list(BASES))]
        basis = bases.sort_values(['SP', 'PF1', 'PJS'], ascending=False).index[0]
    maps = ev.loc[ev.index.isin(BASES[basis]['maps'])]
    projection = maps[['PF1', 'PJS', 'SP']].mean(axis=1).sort_values(ascending=False).index[0]
    return basis, projection


def eigenvalues(tg) -> dict:
    """Eigenvalues (descending) of every eigenbasis the TopOGraph holds, and its main settings, for the report."""
    out = {}
    for key, eb in getattr(tg, 'EigenbasisDict', {}).items():
        ev = getattr(eb, 'eigenvalues', None)
        if ev is not None:
            ev = np.sort(np.asarray(ev, float).ravel())[::-1]
            out[key] = {'eigenvalues': np.round(ev, 6).tolist(), 'n_components': int(len(ev))}
    out['_settings'] = {k: str(getattr(tg, k)) for k in ('n_eigs', 'base_knn', 'graph_knn', 'base_metric',
                                                         'graph_metric', 'current_eigenbasis') if hasattr(tg, k)}
    return out


def main():
    args = build_parser().parse_args()
    scope, seed = args.scope, args.seed
    resolutions = [float(r) for r in args.resolutions.split(',')]
    if args.resolution not in resolutions:
        raise SystemExit(f'--resolution {args.resolution:g} is not one of --resolutions {args.resolutions}')
    full = ad.read_h5ad(args.adata)
    adata = raw_counts(full, scope)
    adata.raw = adata.copy()                       # TopOMetry's preprocessing would replace .raw: keep the counts
    if args.cnmf_outputs:
        sc.pp.filter_genes(adata, min_cells=args.min_cells)   # the seurat_v3 HVG fit fails on very sparse subsets
    hvg = {'n_top_genes': args.n_hvgs} if args.n_hvgs else {}
    adata = tp.sc.preprocess(adata, save_to_raw=False, **hvg)
    log.info(f'{adata.n_obs:,} nuclei, {adata.n_vars:,} highly variable genes')

    pca_baseline(adata, args.pca_comps, args.pca_npcs, args.n_neighbors, seed)
    tg = tp.sc.fit_adata(
        adata, projections=tuple(args.projections.split(',')), do_leiden=False,
        base_knn=args.n_neighbors, graph_knn=args.n_neighbors, n_jobs=args.n_jobs, random_state=seed, verbosity=0,
        id_method=args.id_method, id_ks=args.id_ks, id_quantile=args.id_quantile,
        id_min_components=args.id_min_components, id_max_components=args.id_max_components)
    tp.sc.intrinsic_dim(adata, tg=tg, id_methods=[args.id_method], n_jobs=args.n_jobs)
    evaluation = tp.sc.evaluate_representations(adata, tg, return_df=True, plot_results=False,
                                                n_neighbors=args.n_neighbors, n_jobs=args.n_jobs)
    evaluation = evaluation.rename_axis('representation').reset_index() if 'representation' not in evaluation \
        else evaluation
    basis, projection = choose(evaluation, args.basis)
    log.info(f'basis: {basis}; map: {projection}')

    # the graph of the basis, and Leiden on it only
    if BASES[basis]['graph']:
        graph = sp.csr_matrix(getattr(tg, BASES[basis]['graph']))
    else:
        graph = adata.obsp['pca_connectivities']
    leiden = {'flavor': 'igraph', 'n_iterations': 2, 'directed': False} if args.leiden == 'igraph' \
        else {'flavor': 'leidenalg'}
    for r in resolutions:
        sc.tl.leiden(adata, resolution=r, adjacency=graph, random_state=seed, key_added=f'cluster_{scope}_res{r:g}',
                     **leiden)
    adata.obs[f'cluster_{scope}'] = adata.obs[f'cluster_{scope}_res{args.resolution:g}']

    # back onto the full AnnData (all genes, raw counts), every key with the scope
    maps = [m for m in ('UMAP_on_PCA', 'msTopoMAP', 'msTopoPaCMAP', 'TopoMAP', 'TopoPaCMAP')
            if f'X_{m}' in adata.obsm]
    for m in maps + ['ms_spectral_scaffold', 'spectral_scaffold', 'pca']:
        if f'X_{m}' in adata.obsm:
            full.obsm[f'X_{m}_{scope}'] = np.asarray(adata.obsm[f'X_{m}'])
    full.obsm[f'X_basis_{scope}'] = np.asarray(adata.obsm[f'X_{basis}'])
    full.obsm[f'X_projection_{scope}'] = np.asarray(adata.obsm[f'X_{projection}'])
    full.obsp[f'connectivities_{scope}'] = graph
    full.var[f'highly_variable_{scope}'] = full.var_names.isin(adata.var_names)   # the doublet callers use them
    full.uns[f'neighbors_{scope}'] = {'connectivities_key': f'connectivities_{scope}',
                                      'params': {'method': 'topometry' if BASES[basis]['graph'] else 'umap',
                                                 'basis': basis, 'n_neighbors': args.n_neighbors}}
    for c in [f'cluster_{scope}_res{r:g}' for r in resolutions] + [f'cluster_{scope}']:
        full.obs[c] = adata.obs[c].astype('category')
    local_id = [c for c in adata.obs if c.startswith(f'id_{args.id_method}_')]
    for c in local_id:
        full.obs[f'{c}_{scope}'] = adata.obs[c]
    est = adata.uns.get('intrinsic_dim_estimator', {})
    # added to uns[<scope>], which earlier steps of the stage may have started (the QC filter's step records)
    full.uns[scope] = {**dict(full.uns.get(scope, {})),
        'basis': basis, 'projection': projection, 'basis_setting': args.basis, 'maps': maps,
        'evaluation': evaluation,
        'global_id': json.dumps(est.get('global_id', {}), default=float),
        'local_id': f'{local_id[0]}_{scope}' if local_id else '',
        'eigen': json.dumps(eigenvalues(tg)),
        'resolutions': resolutions, 'resolution': args.resolution, 'leiden': args.leiden,
        'settings': {k: (v if v is not None else '') for k, v in vars(args).items() if k not in ('adata', 'out')},
        'versions': {'topometry': version('topometry'), 'scanpy': version('scanpy')},
    }

    if args.cnmf_outputs:
        pd.DataFrame(list(adata.var_names)).to_csv(f'hvgs_{scope}.csv', header=False, index=False)
        counts = raw_counts(full, scope)
        sc.pp.filter_genes(counts, min_cells=args.min_cells)
        write_plain(counts, f'counts_{scope}.h5ad')
    write_plain(full, args.out or f'adata_topometry_{scope}.h5ad')


if __name__ == '__main__':
    handler = logging.StreamHandler()
    handler.setFormatter(logging.Formatter('{asctime} {levelname} {message}', style='{'))
    logging.basicConfig(level=logging.INFO, handlers=[handler])
    main()
