#!/usr/bin/env python3
"""Keep the cells of one cNMF subset and set aside the parent's own analysis results.

The subset is one of:
  --metadata COLUMN --subset VALUE   cells with obs[COLUMN] == VALUE
  --where FILE                       a JSON object {column: value or [values]}: cells matching every column
                                     (any of its values), e.g. {"timepoint": ["day7", "day14"], "tissue": "stroma"}
  neither                            all cells (the whole dataset)

The parent's results that the cNMF steps compute again for the subset are renamed with --parent-prefix (default
`parent_`), so they can't be mistaken for the subset's own: GEP usage columns (GEP_<n>) and TopOMetry and PCA
clusterings (topo_clusters_*, pca_leiden_*), with their colours (`<column>_colors`). obsp graphs, varm loadings and
the analysis results in uns (everything except colours) are dropped, because they describe the parent's cells.
If the input already holds results set aside earlier (a subset of a subset), they keep their names and this level
gets the next free prefix: parent2_, parent3_, ...
Embeddings in obsm are left as they are: topometry.py keeps the parent's `basis` and `projection` as
`X_basis_before_<label>` / `X_projection_before_<label>` and compares them with the subset's own.
Annotations (cell types, ages, replicate, batch, `clusters`) stay as they are. --keep-parent-results leaves
everything in place.
"""
import argparse
import json
import re
import sys
from pathlib import Path

import anndata as ad
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))   # bin/ modules, wherever this runs from
from plain_strings import plain_strings, report, write_plain

RECOMPUTED_OBS = re.compile(r'^(GEP_\d+|topo_clusters_.+|pca_leiden_.+)$')


def build_parser():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument('--counts', metavar='FILE', required=True, help='AnnData file (.h5ad)')
    p.add_argument('--metadata', help='obs column, e.g. celltype (with --subset)')
    p.add_argument('--subset', help='value of --metadata to keep, e.g. HC')
    p.add_argument('--where', metavar='FILE', help='JSON file {column: value or [values]}; cells must match every column')
    p.add_argument('--label', default=None, help='output file name adata_<label>.h5ad (default: <metadata>_<subset>, or all)')
    p.add_argument('--parent-prefix', default='parent_', help='prefix for the parent results that are set aside')
    p.add_argument('--keep-parent-results', action='store_true', help='keep the parent results under their own names')
    p.add_argument('--output-dir', default='.', help='folder for the output')
    return p


def as_column_type(column: pd.Series, values: list) -> list:
    """The values arrive as text (or JSON numbers): compare as numbers when the column is numeric."""
    dtype = column.cat.categories.dtype if isinstance(column.dtype, pd.CategoricalDtype) else column.dtype
    if pd.api.types.is_bool_dtype(dtype):
        truth = {'true': True, 'false': False}
        if not all(str(v).lower() in truth for v in values):
            sys.exit(f'column {column.name!r} holds true/false: got {values}')
        return [truth[str(v).lower()] for v in values]
    if pd.api.types.is_numeric_dtype(dtype):
        try:
            return [pd.to_numeric(v) for v in values]
        except (TypeError, ValueError):
            sys.exit(f'column {column.name!r} holds numbers: got {values}')
    return [str(v) for v in values]


def conditions(args) -> dict:
    """{column: [values]} from the arguments; empty for the whole dataset."""
    if args.where and (args.metadata or args.subset is not None):
        sys.exit('give either --where or --metadata/--subset, not both')
    if bool(args.metadata) != (args.subset is not None):
        sys.exit('--metadata and --subset go together')
    if args.where:
        where = json.loads(Path(args.where).read_text())
        if not isinstance(where, dict) or not where:
            sys.exit(f'{args.where}: expected a JSON object {{column: value or [values]}}')
        return {col: v if isinstance(v, list) else [v] for col, v in where.items()}
    if args.metadata:
        return {args.metadata: [args.subset]}
    return {}


def select(obs: pd.DataFrame, where: dict):
    """Boolean mask of the cells matching every column of `where` (any of its values)."""
    keep = pd.Series(True, index=obs.index)
    for col, values in where.items():
        if col not in obs:
            sys.exit(f'obs column {col!r} not found (columns: {", ".join(obs.columns)})')
        values = as_column_type(obs[col], values)
        hit = obs[col].isin(values)
        missing = [v for v in values if not (obs[col] == v).any()]
        if missing:
            print(f'warning: {col} has no cells with {missing}', file=sys.stderr)
        keep &= hit
        print(f'{col} in {values}: {int(hit.sum())} cells')
    return keep.to_numpy()


def set_aside_parent_results(adata, prefix: str) -> list:
    """Rename or drop the parent's analysis results (see the module docstring), in place; returns what was done."""
    done = []
    recomputed = [c for c in adata.obs.columns if RECOMPUTED_OBS.match(c)]
    # results set aside by an earlier subset step (e.g. a subset of a subset) keep their prefix: this level gets the
    # first free one of parent_, parent2_, parent3_, ...
    base, n = prefix.rstrip('_'), 1
    while any(f'{prefix}{c}' in adata.obs.columns or f'{prefix}{c}_colors' in adata.uns for c in recomputed):
        n += 1
        prefix = f'{base}{n}_'
    rename = {c: f'{prefix}{c}' for c in recomputed}
    if rename:
        adata.obs = adata.obs.rename(columns=rename)
        for old, new in rename.items():         # their colours go with them (a new clustering gets its own)
            if f'{old}_colors' in adata.uns:
                adata.uns[f'{new}_colors'] = adata.uns.pop(f'{old}_colors')
        done.append(f'obs renamed with prefix {prefix}: {", ".join(rename)}')
    if len(adata.obsp):
        done.append(f'obsp dropped: {", ".join(adata.obsp)}')
        adata.obsp = {}
    if len(adata.varm):
        done.append(f'varm dropped: {", ".join(adata.varm)}')
        adata.varm = {}
    dropped = [k for k in adata.uns if not k.endswith('_colors')]
    if dropped:
        done.append(f'uns dropped: {", ".join(dropped)}')
        adata.uns = {k: v for k, v in adata.uns.items() if k.endswith('_colors')}
    return done


def main():
    args = build_parser().parse_args()
    outpath = Path(args.output_dir)
    outpath.mkdir(parents=True, exist_ok=True)
    where = conditions(args)
    label = args.label or (f'{args.metadata}_{args.subset}' if args.metadata else 'all')

    adata = ad.read_h5ad(args.counts)
    report(args.counts, plain_strings(adata))

    # keep every category of the parent (e.g. all ages, not only those in this subset), so colours made later cover
    # the full list and a group has the same colour in every subset; stored colours (uns['<col>_colors']) stay aligned
    # plain text columns become categories too (e.g. an age column stored as strings), so they keep every value
    for col in adata.obs.columns:
        if pd.api.types.infer_dtype(adata.obs[col], skipna=True) == 'string':
            adata.obs[col] = adata.obs[col].astype('category')
    if where:
        keep = select(adata.obs, where)
        with ad.settings.override(remove_unused_categories=False):
            adata = adata[keep].copy()
    print(f'subset {label}: {adata.n_obs} cells')
    if adata.n_obs == 0:
        sys.exit(f'subset {label} has 0 cells in {args.counts} ({where})')

    if not args.keep_parent_results:
        for line in set_aside_parent_results(adata, args.parent_prefix):
            print(line)

    out = outpath / f'adata_{label}.h5ad'
    if out.exists() and out.resolve() == Path(args.counts).resolve():
        sys.exit(f'{out} is the input file ({args.counts}): refusing to overwrite it')
    write_plain(adata, out)


if __name__ == '__main__':
    main()
