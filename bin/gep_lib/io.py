"""Read cNMF consensus results and merge them into the AnnData."""
from __future__ import annotations

from pathlib import Path
from typing import Tuple

import anndata as ad
import pandas as pd


def _dt(threshold: float) -> str:
    """cNMF writes the density threshold into file names as e.g. 0.2 -> '0_2', 2 -> '2_0'."""
    return str(float(threshold)).replace('.', '_')


def load_gep_results(run_dir: str | Path, run_name: str, k: int, threshold: float) -> Tuple[pd.DataFrame, pd.DataFrame]:
    """Read the consensus usages and gene scores written by `cnmf consensus`.

    Parameters
    ----------
    run_dir : folder holding the cNMF results, e.g. results/cnmf/ctype_MEL/cnmf_ctype_MEL_20261124
    run_name : cNMF run name (the prefix of the files)
    k, threshold : the number of components and local density threshold given to `cnmf consensus`

    Returns
    -------
    usage : cells x GEPs, columns 'GEP_1'..'GEP_k', each row scaled to sum to 1 (as `cNMF.load_results` does)
    scores : genes x GEPs, columns 'GEP_1'..'GEP_k'; high values mean better marker genes
    """
    run_dir, dt = Path(run_dir), _dt(threshold)
    usage_file = run_dir / f'{run_name}.usages.k_{k}.dt_{dt}.consensus.txt'
    score_file = run_dir / f'{run_name}.gene_spectra_score.k_{k}.dt_{dt}.txt'
    for f in (usage_file, score_file):
        if not f.exists():
            raise FileNotFoundError(f'{f} not found. Has `cnmf consensus` been run for k={k}, threshold={threshold}?')

    # cell IDs as text: numeric IDs, leading zeros and IDs such as 'NA' stay as written, so they match obs names
    id_col = pd.read_csv(usage_file, sep='\t', nrows=0).columns[0]
    usage = pd.read_csv(usage_file, sep='\t', index_col=0, dtype={id_col: str}, keep_default_na=False)
    usage = usage.div(usage.sum(axis=1), axis=0)
    usage.columns = [f'GEP_{int(c)}' for c in usage.columns]

    scores = pd.read_csv(score_file, sep='\t', index_col=0).T
    scores.columns = [f'GEP_{int(c)}' for c in scores.columns]
    return usage, scores


def merge_gep_results(adata: ad.AnnData, usage: pd.DataFrame, scores: pd.DataFrame, run_name: str, k: int,
                      threshold: float) -> ad.AnnData:
    """Add GEP usages to `adata.obs` and GEP gene scores to `adata.varm['gep_scores']` (in place).

    Usages are joined on the cell barcode; cells without a usage get NaN. Gene scores are aligned to `adata.var_names`
    (NaN where the gene was not in the cNMF run). Any earlier GEP_ columns are replaced.
    """
    old = [c for c in adata.obs.columns if c.startswith('GEP_')]
    adata.obs = adata.obs.drop(columns=old).join(usage, how='left')

    missing = usage.index.difference(adata.obs_names)
    if len(missing):
        print(f'WARNING: {len(missing)} cells in the cNMF usages are not in the adata')
    print(f'{adata.obs[usage.columns[0]].notna().sum():,} of {adata.n_obs:,} cells have GEP usages')

    adata.varm['gep_scores'] = scores.reindex(adata.var_names).to_numpy()
    adata.uns['gep_names'] = list(scores.columns)
    adata.uns['cnmf'] = {'run_name': run_name, 'k': int(k), 'threshold': float(threshold)}
    return adata


def add_cluster_labels(adata: ad.AnnData, path: str | Path) -> list:
    """Join cell labels from a CSV into `adata.obs` (in place), e.g. clusters chosen or merged outside the pipeline.

    The CSV's first column holds the cell barcodes (`adata.obs_names`), each further column one labelling. Every cell
    of `adata` needs a non-empty label in every column (spaces around labels are dropped); barcodes not in `adata` are ignored (a file for a whole dataset
    can serve its subsets). A column already in `adata.obs`, or starting with `GEP_`, is an error rather than replaced;
    nothing is changed unless the whole file is valid. Labels are kept as plain
    strings in a categorical, in numeric order when they are all whole numbers; a label may not start with =, +, - or @
    (a spreadsheet would read it as a formula in the CSV tables). Returns the added column names.
    """
    # one parse with no header, so pandas neither renames repeated names ('x.1') nor reads the header elsewhere than
    # the checks below; utf-8-sig drops a byte-order mark
    raw = pd.read_csv(path, header=None, dtype=str, keep_default_na=False, encoding='utf-8-sig')
    if raw.empty:
        raise ValueError(f'{path}: empty file')
    header = [str(c).strip() for c in raw.iloc[0]]
    repeated = sorted({c for c in header if header.count(c) > 1})
    if repeated:
        raise ValueError(f'{path}: column name(s) {repeated} appear more than once')
    if adata.obs_names.duplicated().any():
        raise ValueError(f'{path}: the adata has repeated cell barcodes, so labels cannot be joined by barcode')
    cols = header[1:]
    labels = pd.DataFrame(raw.iloc[1:, 1:].to_numpy(), index=raw.iloc[1:, 0].str.strip().to_numpy(), columns=cols)
    if not cols:
        raise ValueError(f'{path}: no label columns (first column = cell barcodes, then one column per labelling)')
    if labels.index.duplicated().any():
        dup = labels.index[labels.index.duplicated()].unique()
        raise ValueError(f'{path}: {len(dup)} barcodes appear more than once, e.g. {list(dup[:3])}')
    bad = [c for c in cols if not c]
    if bad:
        raise ValueError(f'{path}: every label column needs a name')
    reserved = [c for c in cols if c.startswith('GEP_')]
    if reserved:
        raise ValueError(f'{path}: column(s) {reserved} start with GEP_, which is kept for the GEP usages')
    clash = [c for c in cols if c in adata.obs.columns]
    if clash:
        raise ValueError(f'{path}: column(s) {clash} already in adata.obs; rename them in the file')
    missing = adata.obs_names.difference(labels.index)
    if len(missing):
        raise ValueError(f'{path}: {len(missing):,} of {adata.n_obs:,} cells have no label, e.g. {list(missing[:3])}')
    extra = len(labels.index.difference(adata.obs_names))      # barcodes of other cells, ignored
    labels = labels.loc[adata.obs_names]
    new = {}
    for c in cols:                                             # check every column before changing adata
        values = labels[c].str.strip().to_numpy(dtype=object)    # 'c1, 1' gives '1', not ' 1'
        empty = int((values == '').sum())
        if empty:
            raise ValueError(f'{path}: {empty:,} cells have an empty label in column {c!r}')
        # labels reach the CSV tables, where a spreadsheet would read text starting with these as a formula
        formula = sorted({v for v in values if v[0] in '=+-@'})
        if formula:
            raise ValueError(f'{path}: labels in column {c!r} must not start with =, +, - or @, e.g. {formula[:3]}')
        cats = sorted(set(values), key=lambda v: (0, int(v), '') if v.isascii() and v.isdigit() else (1, 0, v))
        new[c] = pd.Categorical(values, categories=pd.Index(cats, dtype=object))
    for c, values in new.items():
        adata.obs[c] = values
        adata.uns.pop(f'{c}_colors', None)                      # colours of an older column of that name
    print(f'cluster labels from {path}: {", ".join(cols)} '
          f'({", ".join(str(adata.obs[c].nunique()) for c in cols)} labels); {extra:,} barcodes not in the adata ignored')
    return cols


def top_genes(scores: pd.DataFrame, n: int = 100) -> pd.DataFrame:
    """Top `n` genes per GEP by score: an (n x GEPs) table, one column per GEP, best gene first."""
    return pd.DataFrame(
        {gep: scores[gep].sort_values(ascending=False).index[:n] for gep in scores.columns}
    )


def gep_number(gep: str) -> int:
    """'GEP_12' -> 12"""
    return int(str(gep).split('_')[-1])


def gep_columns(adata: ad.AnnData) -> list:
    """GEP usage columns in adata.obs, in numeric order."""
    return sorted([c for c in adata.obs.columns if c.startswith('GEP_')], key=gep_number)
