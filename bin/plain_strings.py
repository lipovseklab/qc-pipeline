"""Store AnnData names and text columns as plain Python strings (anndata's default).

Some AnnData files keep cell/gene names or text columns in pandas' nullable ``string`` type. anndata only writes that
type with ``allow_write_nullable_strings``, and cNMF 1.7.1's ``consensus`` pairs genes wrongly when its gene names are
``string``: the final usage refit divides spectra labelled with those names by gene standard deviations labelled with
plain names, pandas aligns the two by sorting the genes alphabetically, and the usages come out as noise
(docs/cnmf.md). The scripts convert to plain strings when they read their input and again right before they write an
h5ad file (``write_plain``), so no pipeline output holds ``string`` arrays.
"""
from collections.abc import MutableMapping

import pandas as pd


def _is_nullable_string(dtype) -> bool:
    return isinstance(dtype, pd.StringDtype)


def _plain_index(index):
    return index.astype(object) if _is_nullable_string(index.dtype) else index


def _plain_frame(df, prefix: str, index_name: str, text: str = 'category') -> list:
    """Convert a DataFrame's ``string`` index, column labels and columns in place; return what was converted.

    ``string`` columns become categoricals with plain-string categories (``text='category'``; what anndata does with
    obs/var text columns anyway), or, with ``text='object'``, plain object columns when they have no missing values
    (categoricals otherwise: anndata cannot write a missing value in an object column). Categorical columns stay
    categorical; only ``string`` categories become plain strings.
    """
    changed = []
    if _is_nullable_string(df.index.dtype):
        df.index = _plain_index(df.index)
        changed.append(index_name)
    if _is_nullable_string(df.columns.dtype):
        df.columns = _plain_index(df.columns)
        changed.append(f'{prefix}.columns')
    for col in df.columns:
        dtype = df[col].dtype
        if _is_nullable_string(dtype):
            # missing values become None; a categorical with plain-string categories is written by anndata (also when
            # every value is missing, which a plain object column of None cannot be) and read back as missing
            values = df[col].astype(object).where(df[col].notna(), None)
            if text == 'object' and values.notna().all():
                df[col] = values
            else:
                df[col] = pd.Categorical(values, categories=pd.Index(sorted(values.dropna().unique()), dtype=object))
            changed.append(f'{prefix}.{col}')
        elif isinstance(dtype, pd.CategoricalDtype) and _is_nullable_string(dtype.categories.dtype):
            df[col] = df[col].cat.rename_categories(_plain_index(dtype.categories))
            changed.append(f'{prefix}.{col}')
    return changed


def _plain_mapping(mapping, prefix: str) -> list:
    """Convert the DataFrames in a (nested) mapping such as ``uns`` or ``obsm`` in place."""
    changed = []
    for key, value in mapping.items():
        name = f'{prefix}.{key}'
        if isinstance(value, pd.DataFrame):
            changed += _plain_frame(value, name, f'{name}.index', text='object')
        elif isinstance(value, MutableMapping):
            changed += _plain_mapping(value, name)
    return changed


def plain_strings(adata) -> list:
    """Convert ``string``-typed names, columns and categories of ``adata`` to plain strings, in place: obs, var, the
    var table of ``.raw``, and DataFrames in ``obsm``, ``varm`` and (at any depth) ``uns``. Values are unchanged.
    Returns the names of what was converted (empty if nothing was), e.g. ``['var_names', 'obs.sample']``.
    """
    changed = []
    if adata.raw is not None:           # edits .raw's own var table in place, without copying its matrix
        changed += [f'raw.{c}' for c in _plain_frame(adata.raw.var, 'var', 'var_names')]
    obs_changed = _plain_frame(adata.obs, 'obs', 'obs_names')
    var_changed = _plain_frame(adata.var, 'var', 'var_names')
    # obs_names/var_names setters keep AnnData's internal state consistent
    if 'obs_names' in obs_changed:
        adata.obs_names = adata.obs.index
    if 'var_names' in var_changed:
        adata.var_names = adata.var.index
    changed += obs_changed + var_changed
    for attr in ('obsm', 'varm'):
        for key in list(getattr(adata, attr).keys()):
            frame = getattr(adata, attr)[key]
            if isinstance(frame, pd.DataFrame):
                frame_changed = _plain_frame(frame, f'{attr}.{key}', f'{attr}.{key}.index', text='object')
                if frame_changed:
                    getattr(adata, attr)[key] = frame     # in case the mapping handed out a copy
                changed += frame_changed
    changed += _plain_mapping(adata.uns, 'uns')
    return changed


def report(path, changed) -> None:
    """Print one line saying what was converted, so the task log shows it."""
    if changed:
        shown = ', '.join(changed[:8]) + (f' and {len(changed) - 8} more' if len(changed) > 8 else '')
        print(f'{path}: stored as plain strings: {shown}')


def write_plain(adata, path, **kwargs) -> None:
    """Write ``adata`` to ``path`` (``write_h5ad``) after storing its strings as plain strings, so the file can be
    written and read with anndata's default settings. ``adata`` is converted in place (a view is copied first)."""
    if adata.is_view:
        adata = adata.copy()
    report(path, plain_strings(adata))
    adata.write_h5ad(path, **kwargs)
