#!/usr/bin/env python3
"""TopOMetry on raw counts: bases, maps and their evaluation, then Leiden clusters on the graph of the chosen basis.

Order:
1. TopOMetry's preprocessing (normalise, log, highly variable genes, scale) on a copy; the counts stay in .raw.
2. PCA baseline (--pca-comps computed, --pca-npcs used for its graph and UMAP), for comparison.
3. TopOMetry's bases (spectral scaffolds, diffusion and multiscale diffusion) and maps (--projections).
4. Intrinsic dimension and the geometry-preservation scores of every basis and map (evaluate first).
5. The basis and the map: with --basis auto, the basis-and-map pair with the best mean score (choose()); with a basis
   given, that basis and its best-scoring map. The graph: the basis's own graph (TopOMetry's refined diffusion
   operator; for PCA, a cosine kNN graph).
6. Leiden at every --resolutions on that graph only (seed --seed); the clusters at --resolution are cluster_<scope>.
   The clusters stage gives no resolutions: its clusters come from the count splits (bin/clusters.py split).

Every name holds the scope: qc for the QC stage, the subset name in the clusters stage, nothing for the whole data
there (names follow <thing>_<scope>, assets/columns.yaml). So a later run on the same AnnData adds its own set:
- var: highly_variable_<scope>
- obsm: X_basis_<scope>, X_projection_<scope>, and every map as X_<map>_<scope>
- obsp: connectivities_<scope>
- obs: cluster_<scope>_res<r> and cluster_<scope> (with --resolutions only)
- uns[--uns-key, default the scope]: the choices, the scores, the intrinsic dimension and the eigenvalues
--save-topograph keeps the fitted TopOGraph (pickle), so the graph and bases can be studied later without a re-run.
The script makes no figures. The reports draw them.

bin/clusters.py split calls fit_graph() and leiden() on each half A, so the splits use the same code.
"""
import argparse
import json
import logging
from importlib.metadata import version

import anndata as ad
import numpy as np
import pandas as pd
import scanpy as sc
import scipy.sparse as sp

from core.contracts import counts_of, key
from core.graph_args import add_graph_args
from core.log import setup_logging
from core.plain_strings import write_plain

log = logging.getLogger('topometry')

HALF_MIN_CELLS = 3      # half A: genes in fewer of its nuclei are left out before the HVGs (fit_graph)
BASIS_RULE = 'pair mean'  # choose()'s rule, in the record; a record without it used an older rule (best SP first)

# each basis with the maps made from it and the graph its clusters use
BASES = {'ms_spectral_scaffold': {'maps': ('msTopoMAP', 'msTopoPaCMAP'), 'graph': 'P_of_msZ'},
         'spectral_scaffold': {'maps': ('TopoMAP', 'TopoPaCMAP'), 'graph': 'P_of_Z'},
         'pca': {'maps': ('UMAP_on_PCA',), 'graph': None}}


def build_parser():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument('--adata', required=True)
    p.add_argument('--scope', default='qc', help="name added to every key this run writes; '' = none (whole data)")
    p.add_argument('--uns-key', default=None, help='uns key of the record; default: the scope')
    p.add_argument('--basis', default='auto', choices=['auto', *BASES])
    p.add_argument('--resolutions', default='0.2,0.4,0.6,0.8,1,1.2',
                   help="comma-separated Leiden resolutions; '' = no clusters")
    p.add_argument('--resolution', type=float, default=0.4, help='the resolution of cluster_<scope>')
    p.add_argument('--leiden', choices=('igraph', 'leidenalg'), default='igraph')
    add_graph_args(p)
    p.add_argument('--projections', default='MAP,PaCMAP')
    p.add_argument('--n-hvgs', type=int, default=0, help="0 = TopOMetry's own number")
    p.add_argument('--n-jobs', type=int, default=-1, help='-1 = all cores')
    p.add_argument('--seed', type=int, default=444)
    p.add_argument('--cnmf-outputs', action='store_true',
                   help='also write hvgs_<scope>.csv and counts_<scope>.h5ad (raw counts, genes in >= --min-cells '
                        'nuclei) for cNMF; genes in fewer nuclei are removed before the HVGs are chosen')
    p.add_argument('--min-cells', type=int, default=3)
    p.add_argument('--save-topograph', default='', help='write the fitted TopOGraph to this pickle file')
    p.add_argument('--out', default='')
    return p


def raw_counts(adata: ad.AnnData, scope: str) -> ad.AnnData:
    """A new AnnData with all genes' raw counts and nothing else (TopOMetry scores every obsm key it finds, so earlier
    embeddings stay out). Only the count matrix is copied. QC scope: X, the matrix the contract check tested (a .raw
    there may be anything). Other scopes: core.contracts.counts_of (the contract's order). Stops if not counts."""
    X, genes = counts_of(adata) if scope != 'qc' else (adata.X, adata.var_names)
    sample = X.data[:1000] if sp.issparse(X) else np.asarray(X).ravel()[:1000]   # a sample: X may be large
    if not np.allclose(sample, np.round(sample)):
        raise SystemExit('TopOMetry needs raw counts (it chooses its own highly variable genes); X holds non-integers')
    return ad.AnnData(X=X.copy(), obs=pd.DataFrame(index=adata.obs_names), var=pd.DataFrame(index=genes))


def pca_baseline(adata, comps, npcs, n_neighbors, seed, umap=True):
    """PCA on the scaled HVGs, its cosine kNN graph and a UMAP: the baseline the TopOMetry bases are compared with."""
    comps = min(comps, adata.n_obs - 1, adata.n_vars - 1)       # arpack needs fewer than min(nuclei, genes)
    sc.pp.pca(adata, n_comps=comps, random_state=seed)
    sc.pp.neighbors(adata, n_neighbors=n_neighbors, n_pcs=min(npcs, comps), use_rep='X_pca', metric='cosine',
                    key_added='pca', random_state=seed)
    if umap:
        sc.tl.umap(adata, neighbors_key='pca', random_state=seed)
        adata.obsm['X_UMAP_on_PCA'] = adata.obsm.pop('X_umap')


def choose(evaluation: pd.DataFrame, basis: str) -> tuple[str, str]:
    """The basis and the map. With 'auto': the basis-and-map pair with the best score, where a pair scores the mean of
    the basis's mean and the map's mean (mean = mean of PF1, PJS and SP); a map is paired only with the basis it is
    made from. With a basis given: that basis and its best map (by mean; by the map alone when the basis has no
    scores). A pair with no score (NaN) never wins."""
    ev = evaluation.set_index('representation') if 'representation' in evaluation else evaluation
    mean = ev[['PF1', 'PJS', 'SP']].mean(axis=1)
    if basis == 'auto':
        pairs = [((mean[b] + mean[m]) / 2, b, m) for b in BASES if b in mean for m in BASES[b]['maps'] if m in mean]
    else:
        pairs = [((mean[basis] + mean[m]) / 2 if basis in mean else mean[m], basis, m)
                 for m in BASES.get(basis, {}).get('maps', ()) if m in mean]
    pairs = [p for p in pairs if np.isfinite(p[0])]
    if not pairs:
        raise SystemExit(f'basis {basis}: no basis and map with scores in the TopOMetry evaluation '
                         f'(rows: {", ".join(map(str, ev.index))})')
    _, basis, projection = max(pairs, key=lambda p: p[0])      # max keeps the first of equal scores (BASES order)
    return basis, projection


def leiden(adata: ad.AnnData, graph, resolutions, flavour: str, seed: int, prefix: str) -> list:
    """Leiden on `graph` at each resolution, into obs[<prefix>_res<r>]; returns the column names."""
    settings = {'flavor': 'igraph', 'n_iterations': 2, 'directed': False} if flavour == 'igraph' \
        else {'flavor': 'leidenalg'}
    cols = []
    for r in resolutions:
        cols.append(f'{prefix}_res{r:g}')
        sc.tl.leiden(adata, resolution=r, adjacency=graph, random_state=seed, key_added=cols[-1], **settings)
    return cols


def topometry_kwargs(args) -> dict:
    """TopOGraph settings shared by the full fit and the half-A fits."""
    return dict(base_knn=args.n_neighbors, graph_knn=args.n_neighbors, n_jobs=args.n_jobs, random_state=args.seed,

                verbosity=0, id_method=args.id_method, id_ks=args.id_ks, id_quantile=args.id_quantile,
                id_min_components=args.id_min_components, id_max_components=args.id_max_components)


def fit_graph(counts: ad.AnnData, basis: str, args) -> tuple:
    """Preprocess raw counts and build the graph of one given basis, with no maps and no evaluation (the count
    splits: the basis was chosen on the full counts). Returns (preprocessed AnnData, graph, TopOGraph or None; None for
    the PCA basis, which has no TopOGraph)."""
    import topo as tp                              # here, so that importing this file does not load TopOMetry
    # genes in >= HALF_MIN_CELLS nuclei of this half only, as the v1 count split did: thinning leaves many genes of the
    # scope in 0-2 nuclei of a half, and the seurat_v3 HVG fit fails on very sparse genes
    # no .raw copy: TopOMetry 1.0.2 keeps the counts in layers['counts'] for the HVGs, and nothing here reads .raw
    adata = counts[:, np.asarray((counts.X > 0).sum(0)).ravel() >= HALF_MIN_CELLS].copy()
    adata = tp.sc.preprocess(adata, save_to_raw=False, **({'n_top_genes': args.n_hvgs} if args.n_hvgs else {}))
    if basis == 'pca':
        pca_baseline(adata, args.pca_comps, args.pca_npcs, args.n_neighbors, args.seed, umap=False)
        return adata, adata.obsp['pca_connectivities'], None
    # projection_methods=[]: TopOGraph.fit draws its maps (MAP and PaCMAP) by default, before fit_adata reads
    # `projections`; a split needs none. The graph is built before the maps, so it does not change.
    tg = tp.sc.fit_adata(adata, projections=(), do_leiden=False, projection_methods=[], **topometry_kwargs(args))
    return adata, sp.csr_matrix(getattr(tg, BASES[basis]['graph'])), tg


def save_topograph(tg, path: str):
    """The TopOGraph as a pickle, without its neighbour-search index (rebuilt on load, and large)."""
    if tg is not None and path:
        tg.write_pkl(path, remove_base_class=True)


def eigenvalues(tg) -> dict:
    """Eigenvalues (descending) of every eigenbasis the TopOGraph holds, and its main settings, for the report."""
    out = {}
    for name, eb in getattr(tg, 'EigenbasisDict', {}).items():
        ev = getattr(eb, 'eigenvalues', None)
        if ev is not None:
            ev = np.sort(np.asarray(ev, float).ravel())[::-1]
            out[name] = {'eigenvalues': np.round(ev, 6).tolist(), 'n_components': int(len(ev))}
    out['_settings'] = {k: str(getattr(tg, k)) for k in ('n_eigs', 'base_knn', 'graph_knn', 'base_metric',
                                                         'graph_metric', 'current_eigenbasis') if hasattr(tg, k)}
    return out


def main():
    import topo as tp
    args = build_parser().parse_args()
    scope, seed = args.scope, args.seed
    k = lambda thing: key(thing, scope)          # noqa: E731  (<thing>_<scope>, or <thing> for the whole data)
    resolutions = [float(r) for r in args.resolutions.split(',') if r.strip()]
    if resolutions and args.resolution not in resolutions:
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
    # projection_methods: TopOGraph.fit draws these maps itself (all of them by default, whatever `projections` says)
    projections = args.projections.split(',')
    tg = tp.sc.fit_adata(adata, projections=tuple(projections), do_leiden=False, projection_methods=projections,
                         **topometry_kwargs(args))
    tp.sc.intrinsic_dim(adata, tg=tg, id_methods=[args.id_method], n_jobs=args.n_jobs)
    evaluation = tp.sc.evaluate_representations(adata, tg, return_df=True, plot_results=False,
                                                n_neighbors=args.n_neighbors, n_jobs=args.n_jobs)
    evaluation = evaluation.rename_axis('representation').reset_index() if 'representation' not in evaluation \
        else evaluation
    basis, projection = choose(evaluation, args.basis)
    log.info(f'basis: {basis}; map: {projection}')

    # the graph of the basis, and Leiden on it only
    graph = sp.csr_matrix(getattr(tg, BASES[basis]['graph'])) if BASES[basis]['graph'] \
        else adata.obsp['pca_connectivities']
    clusters = leiden(adata, graph, resolutions, args.leiden, seed, k('cluster'))
    if resolutions:
        adata.obs[k('cluster')] = adata.obs[f'{k("cluster")}_res{args.resolution:g}']
        clusters.append(k('cluster'))
    save_topograph(tg, args.save_topograph)

    # back onto the full AnnData (all genes, raw counts), every key with the scope
    maps = [m for m in ('UMAP_on_PCA', 'msTopoMAP', 'msTopoPaCMAP', 'TopoMAP', 'TopoPaCMAP')
            if f'X_{m}' in adata.obsm]
    for m in maps + ['ms_spectral_scaffold', 'spectral_scaffold', 'pca']:
        if f'X_{m}' in adata.obsm:
            full.obsm[k(f'X_{m}')] = np.asarray(adata.obsm[f'X_{m}'])
    full.obsm[k('X_basis')] = np.asarray(adata.obsm[f'X_{basis}'])
    full.obsm[k('X_projection')] = np.asarray(adata.obsm[f'X_{projection}'])
    full.obsp[k('connectivities')] = graph
    full.var[k('highly_variable')] = full.var_names.isin(adata.var_names)   # the doublet callers use them
    full.uns[k('neighbors')] = {'connectivities_key': k('connectivities'),
                                'params': {'method': 'topometry' if BASES[basis]['graph'] else 'umap',
                                           'basis': basis, 'n_neighbors': args.n_neighbors}}
    for c in clusters:
        full.obs[c] = adata.obs[c].astype('category')
    local_id = [c for c in adata.obs if c.startswith(f'id_{args.id_method}_')]
    for c in local_id:
        full.obs[k(c)] = adata.obs[c]
    est = adata.uns.get('intrinsic_dim_estimator', {})
    # added to the record, which earlier steps of the stage may have started (the QC filter's step records)
    record = args.uns_key or scope
    full.uns[record] = {**dict(full.uns.get(record, {})),
        'basis': basis, 'projection': projection, 'basis_setting': args.basis, 'basis_rule': BASIS_RULE,
        'maps': maps,
        'evaluation': evaluation,
        'global_id': json.dumps(est.get('global_id', {}), default=float),
        'local_id': k(local_id[0]) if local_id else '',
        'eigen': json.dumps(eigenvalues(tg)),
        'resolutions': resolutions, 'resolution': args.resolution if resolutions else '', 'leiden': args.leiden,
        'settings': {s: (v if v is not None else '') for s, v in vars(args).items() if s not in ('adata', 'out')},
        # the libraries behind the graph, the clusters and the maps, for the reports' References
        'versions': {p: version(p) for p in ('topometry', 'scanpy', 'igraph', 'hnswlib', 'pacmap')}
                    | ({'leidenalg': version('leidenalg')} if args.leiden == 'leidenalg' else {}),
    }

    if args.cnmf_outputs:
        pd.DataFrame(list(adata.var_names)).to_csv(f'hvgs_{scope}.csv', header=False, index=False)
        counts = raw_counts(full, scope)
        sc.pp.filter_genes(counts, min_cells=args.min_cells)
        write_plain(counts, f'counts_{scope}.h5ad')
    write_plain(full, args.out or f'adata_topometry_{scope}.h5ad')


if __name__ == '__main__':
    setup_logging()
    main()
