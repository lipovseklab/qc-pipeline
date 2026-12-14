#!/usr/bin/env python3
"""The QC stage's first step: gene-set shares per nucleus, then the minimal filter.

1. Shares of each nucleus's counts from the species file's gene sets (%): pct_mito, pct_rrna, and pct_ribo / pct_hemo
   when the species has them. Computed on all genes, before any gene is removed. The damage panel (genes shown next to
   the QC metrics, never used to remove nuclei) goes to obsm['qc_damage_panel'] as % of counts per gene.
2. Minimal filter: nuclei with fewer than --min-genes genes, then genes in fewer than --min-cells nuclei, are removed.

The nuclei, reads and median genes / transcripts per batch, before and after the filter, go to uns['qc']['steps'] for
the QC report's Steps tab. X must hold raw counts (the contract check confirms this before the stage starts). An
input .raw is dropped: later stages read .raw before X, and the check did not test it.
"""
import argparse
import json
import logging
import sys
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
import scanpy as sc

sys.path.insert(0, str(Path(__file__).resolve().parent))   # bin/ modules, wherever this runs from
from core import species as species_mod  # noqa: E402
from core.plain_strings import write_plain  # noqa: E402

log = logging.getLogger('qc_filter')


def build_parser():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument('--adata', required=True)
    p.add_argument('--batch', required=True, help='obs column with the processing batch')
    p.add_argument('--species', required=True, help='species file (assets/species/<name>.yaml)')
    p.add_argument('--genes-gtf', default='', help='GTF adding chromosome and biotype to the genes')
    p.add_argument('--gene-symbols', default='', help='var column with the gene names, if var_names are gene IDs')
    p.add_argument('--metrics', required=True,
                   help='JSON: obs columns of reads, transcripts and genes per nucleus (reads may be null)')
    p.add_argument('--min-genes', type=int, default=200)
    p.add_argument('--min-cells', type=int, default=3)
    p.add_argument('--step', default='', help="name of the input's step in the report; default 'cell calling' when "
                   "CellBender called the nuclei (uns['cellbender']), else 'input'")
    p.add_argument('--out', default='adata_qc_filter.h5ad')
    return p


def step_stats(obs: pd.DataFrame, batch: str, metrics: dict, step: str) -> dict:
    """Nuclei, reads and median genes / transcripts, for all nuclei and per batch."""
    def one(o):
        return {'nuclei': int(len(o)),
                'reads': int(o[metrics['reads']].sum()) if metrics.get('reads') else None,
                'median_genes': float(o[metrics['genes']].median()) if len(o) else None,
                'median_transcripts': float(o[metrics['transcripts']].median()) if len(o) else None}
    return {'step': step, 'all': one(obs),
            'batches': {str(b): one(o) for b, o in obs.groupby(batch, observed=True)}}


def shares(adata: ad.AnnData, spec: dict, names: pd.Index) -> dict:
    """% of each nucleus's counts in each gene set of the species file; and the number of genes in each set."""
    total = np.asarray(adata.X.sum(axis=1)).ravel()
    total = np.where(total > 0, total, 1)                    # an empty barcode: 0%, not a division by zero
    n_genes = {}
    for name, mask in species_mod.gene_sets(adata.var, spec, names).items():
        part = np.asarray(adata.X[:, mask].sum(axis=1)).ravel()
        adata.obs[f'pct_{name}'] = 100 * part / total
        n_genes[name] = int(mask.sum())
    panel = species_mod.damage_panel(names, spec)
    if panel:
        # per symbol, the sum of all its gene rows (gene IDs can share a symbol); float before 100 * X: a narrow
        # integer type (e.g. uint8) would wrap
        X = np.column_stack([np.asarray(adata.X[:, np.asarray(names == g)].sum(axis=1), dtype=np.float64).ravel()
                             for g in panel])
        adata.obsm['qc_damage_panel'] = pd.DataFrame(100 * X / total[:, None], index=adata.obs_names,
                                                     columns=list(panel))
    return {'genes_per_set': n_genes, 'damage_panel': panel}


def main():
    args = build_parser().parse_args()
    metrics = json.loads(args.metrics)
    spec = species_mod.load(args.species)
    adata = ad.read_h5ad(args.adata)
    if adata.raw is not None:
        # the stage reads the counts from X (the contract check tested X, not .raw); later stages would read an old
        # .raw before X
        log.warning('the input has a .raw: it is dropped. The counts stay in X')
        adata.raw = None
    step = args.step or ('cell calling' if 'cellbender' in adata.uns else 'input')
    steps = [step_stats(adata.obs, args.batch, metrics, step)]

    # gene names for the gene sets: a symbols column when var_names are IDs; chromosome and biotype from a GTF
    names = pd.Index(adata.var[args.gene_symbols].astype(str) if args.gene_symbols else adata.var_names)
    if args.genes_gtf:
        adata.var = species_mod.annotate(adata.var, species_mod.read_gtf_genes(args.genes_gtf),
                                         names=pd.Series(names, index=adata.var_names))
    sets = shares(adata, spec, names)
    log.info('genes per set: ' + ', '.join(f'{k} {v}' for k, v in sets['genes_per_set'].items()))

    # minimal filter: nuclei first, then genes (the genes count only the nuclei that stay)
    n0, g0 = adata.n_obs, adata.n_vars
    sc.pp.filter_cells(adata, min_genes=args.min_genes)
    sc.pp.filter_genes(adata, min_cells=args.min_cells)
    log.info(f'minimal filter: {adata.n_obs:,} of {n0:,} nuclei, {adata.n_vars:,} of {g0:,} genes kept')
    steps.append(step_stats(adata.obs, args.batch, metrics, 'minimal filter'))

    adata.uns['qc'] = {
        'species': spec['name'], 'steps': json.dumps(steps),     # JSON text: nested per-batch records
        'minimal_filter': {'min_genes': args.min_genes, 'min_cells': args.min_cells,
                           'genes_before': int(g0), 'genes_after': int(adata.n_vars)},
        'gene_sets': sets['genes_per_set'],
        'damage_panel': sets['damage_panel'],
    }
    write_plain(adata, args.out)


if __name__ == '__main__':
    handler = logging.StreamHandler()
    handler.setFormatter(logging.Formatter('{asctime} {levelname} {message}', style='{'))
    logging.basicConfig(level=logging.INFO, handlers=[handler])
    main()
