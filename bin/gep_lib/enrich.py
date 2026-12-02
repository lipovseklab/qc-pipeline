"""Gene set enrichment of each GEP with decoupler's univariate linear model (ULM): PROGENy pathways, GO biological process
and CollecTRI transcription factors.

Every gene set is scored against each GEP's gene scores. The tables keep every set in both directions (positive score:
the set's genes score high in the GEP; negative: low); the plots show enriched sets only (`top_terms`)."""
from __future__ import annotations

from itertools import chain, repeat
from pathlib import Path

import numpy as np
import pandas as pd


def gmt_to_df(path: str | Path) -> pd.DataFrame:
    """Read a GMT file into the `source`/`target` (gene set, gene) table that decoupler expects."""
    pathways = {}
    with Path(path).open('r') as f:
        for line in f:
            name, _, *genes = line.strip().split('\t')
            pathways[name] = genes
    return pd.DataFrame.from_records(
        chain.from_iterable(zip(repeat(k), v) for k, v in pathways.items()),
        columns=['source', 'target'],
    )


def tidy_go_names(net: pd.DataFrame) -> pd.DataFrame:
    """'REGULATION OF X%GOBP%GO:0000001' -> 'Regulation Of X (0000001)'."""
    net = net.copy()
    net['source'] = [x.title().replace('%Gobp%Go:', ' (') + ')' for x in net['source']]
    return net


def filter_gene_set_sizes(net: pd.DataFrame, min_size: int = 15, max_size: int = 500) -> pd.DataFrame:
    """Drop gene sets with <= `min_size` genes (unstable scores) or >= `max_size` genes (too general).

    The defaults match fgsea.
    """
    size = net.groupby('source').size()
    keep = size.index[(size > min_size) & (size < max_size)]
    print(f'{(size <= min_size).sum():,} small and {(size >= max_size).sum():,} large gene sets removed; '
          f'{len(keep):,} remain')
    return net[net['source'].isin(keep)]


def load_gobp(gmt: str | Path) -> pd.DataFrame:
    """GO biological process network (source, target) from a GMT file, tidied and size-filtered."""
    return filter_gene_set_sizes(tidy_go_names(gmt_to_df(gmt)))


def load_collectri(path: str | Path) -> pd.DataFrame:
    """CollecTRI transcription factor network (source, target, weight) saved by bin/fetch_resources.py."""
    return pd.read_parquet(path)


def load_progeny(path: str | Path) -> pd.DataFrame:
    """PROGENy pathway footprints (source = pathway, target = gene, weight) saved by bin/fetch_resources.py."""
    net = pd.read_parquet(path)
    return net[['source', 'target', 'weight']]


def _bh(p: np.ndarray) -> np.ndarray:
    """Benjamini-Hochberg adjusted p-values over the finite p-values; a missing p-value stays missing (and does not
    count as a test)."""
    p = np.asarray(p, dtype=float)
    out = np.full(len(p), np.nan)
    finite = np.flatnonzero(np.isfinite(p))
    n = len(finite)
    if not n:
        return out
    order = finite[np.argsort(p[finite])]
    ranked = p[order] * n / np.arange(1, n + 1)
    out[order] = np.minimum.accumulate(ranked[::-1])[::-1].clip(max=1)
    return out


def run_ulm(scores: pd.DataFrame, net: pd.DataFrame, pval: float = 0.05) -> pd.DataFrame:
    """Score every gene set for every GEP at once.

    Parameters
    ----------
    scores : genes x GEPs gene scores (columns 'GEP_1'...)
    net : gene sets as a source/target(/weight) table (`load_progeny`, `load_gobp` or `load_collectri`)
    pval : gene sets with an adjusted p (Benjamini-Hochberg within the GEP) below this are marked `significant`

    Returns a long table of every gene set and GEP, with columns gep, geneset, score, pval, padj (Benjamini-Hochberg
    within each GEP) and significant, ordered by GEP number, then score (highest first).
    """
    import decoupler as dc

    mat = scores.dropna(axis='index').T          # GEPs x genes, as decoupler expects
    est, pvals = dc.mt.ulm(mat, net=net)

    long = pd.DataFrame({
        'gep': est.index.repeat(est.shape[1]),
        'geneset': list(est.columns) * est.shape[0],
        'score': est.to_numpy().ravel(),
        'pval': pvals.to_numpy().ravel(),
    })
    long['gep'] = long['gep'].map(lambda g: int(str(g).split('_')[-1]))
    long['padj'] = long.groupby('gep')['pval'].transform(lambda p: _bh(p.to_numpy()))
    long['significant'] = long['padj'] < pval      # NaN compares False
    return long.sort_values(['gep', 'score'], ascending=[True, False]).reset_index(drop=True)


def enriched(results: pd.DataFrame, gep: int) -> pd.DataFrame:
    """The enriched gene sets of one GEP: significant (if marked) and with a positive score, highest score first."""
    sub = results[(results['gep'] == gep) & (results['score'] > 0)]
    if 'significant' in sub:
        sub = sub[sub['significant']]
    return sub.sort_values('score', ascending=False)


def top_terms(results: pd.DataFrame, gep: int, n: int = 10) -> pd.DataFrame:
    """The `n` most enriched gene sets (`enriched`) for one GEP, as a one-row frame (columns = gene sets)."""
    sub = enriched(results, gep).head(n)
    return sub.set_index('geneset')['score'].to_frame(name=str(gep)).T
