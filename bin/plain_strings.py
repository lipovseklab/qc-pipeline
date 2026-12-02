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
    """pandas' nullable ``string`` type (missing value ``pd.NA``). pandas 3's default ``str`` type (missing value NaN)
    is written by anndata as plain strings and is left alone."""
    return isinstance(dtype, pd.StringDtype) and getattr(dtype, 'na_value', pd.NA) is pd.NA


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


def _plain_array(values):
    """A ``string`` array, Series or Index as a plain object array (a categorical if it has missing values)."""
    values = pd.Series(values).astype(object)
    values = values.where(values.notna(), None)
    if values.notna().all():
        return values.to_numpy(dtype=object)
    return pd.Categorical(values, categories=pd.Index(sorted(values.dropna().unique()), dtype=object))


def _plain_value(value, name: str, changed: list):
    """``value`` with its ``string`` parts as plain strings: DataFrames are converted in place, dicts and lists
    searched recursively (in place), and ``string`` arrays, Series and Index returned as new arrays."""
    if isinstance(value, pd.DataFrame):
        changed += _plain_frame(value, name, f'{name}.index', text='object')
    elif isinstance(value, (pd.Series, pd.Index, pd.api.extensions.ExtensionArray)):
        if _is_nullable_string(value.dtype):
            changed.append(name)
            return _plain_array(value)
    elif isinstance(value, MutableMapping):
        for key in list(value.keys()):
            value[key] = _plain_value(value[key], f'{name}.{key}', changed)
    elif isinstance(value, list):
        for i, item in enumerate(value):
            value[i] = _plain_value(item, f'{name}[{i}]', changed)
    return value


def plain_strings(adata) -> list:
    """Convert ``string``-typed names, columns and categories of ``adata`` to plain strings, in place: obs, var, the
    var table of ``.raw``, DataFrames and arrays in ``obsm`` and ``varm``, and DataFrames, arrays, Series and Index
    at any depth of ``uns`` (also inside lists). Values are unchanged.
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
        mapping = getattr(adata, attr)
        for key in list(mapping.keys()):
            value_changed = []
            value = _plain_value(mapping[key], f'{attr}.{key}', value_changed)
            if value_changed:
                mapping[key] = value        # also in case the mapping handed out a copy
            changed += value_changed
    _plain_value(adata.uns, 'uns', changed)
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
