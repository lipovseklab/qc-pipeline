"""Store AnnData names and text columns as plain Python strings (anndata's default).

Some AnnData files keep cell/gene names or text columns in pandas' nullable ``string`` type. anndata only writes that
type with ``allow_write_nullable_strings``, and cNMF 1.7.1's ``consensus`` pairs genes wrongly when its gene names are
``string``: the final usage refit divides spectra labelled with those names by gene standard deviations labelled with
plain names, pandas aligns the two by sorting the genes alphabetically, and the usages come out as noise
(docs/programmes.md, technical note). The scripts convert to plain strings when they read their input and again right
before they write an h5ad file (``write_plain``), so no pipeline output holds ``string`` arrays.
"""
import logging
from collections.abc import MutableMapping

import numpy as np
import pandas as pd

log = logging.getLogger(__name__)


# pandas 3 stores text in its own ``str`` type by default (a string type whose missing value is NaN); anndata writes
# that type as plain strings. Under pandas 2 it is never the default, and anndata refuses it like the nullable type.
_STR_IS_DEFAULT = isinstance(pd.Series(['a']).dtype, pd.StringDtype)


def _is_nullable_string(dtype) -> bool:
    """A string type anndata only writes with ``allow_write_nullable_strings``: pandas' nullable ``string`` type
    (missing value ``pd.NA``), and under pandas 2 any string type. pandas 3's default ``str`` type is left alone."""
    if not isinstance(dtype, pd.StringDtype):
        return False
    return getattr(dtype, 'na_value', pd.NA) is pd.NA or not _STR_IS_DEFAULT


def _is_text(values) -> bool:
    """Text of any kind: a pandas string type (nullable or pandas 3's default ``str``) or object values that are
    strings."""
    dtype = values.dtype
    return isinstance(dtype, pd.StringDtype) or (
        pd.api.types.is_object_dtype(dtype) and pd.api.types.infer_dtype(values, skipna=True) == 'string')


def _needs_plain(values) -> bool:
    """Nullable ``string`` values, or text of any kind with missing values: anndata (with its default settings)
    writes neither in an index, a ``uns`` frame or an array. pandas 3's default ``str`` type and object text without
    missing values are written as they are and left alone."""
    return _is_nullable_string(values.dtype) or (_is_text(values) and bool(pd.isna(values).any()))


def _plain_categorical(values):
    """Text values as a categorical with plain-string categories; missing values stay missing."""
    values = pd.Series(values).astype(object)
    values = values.where(values.notna(), None)
    return pd.Categorical(values, categories=pd.Index(sorted(values.dropna().unique()), dtype=object))


def _plain_array(values):
    """``string`` values (array, Series or Index) as a plain object array, or a categorical if any are missing."""
    if pd.isna(values).any():
        return _plain_categorical(values)
    return pd.Series(values).astype(object).to_numpy(dtype=object)


def _plain_index(index):
    """``index`` with plain strings: an object index, or a categorical index if it has missing values (which anndata
    writes and reads back as missing)."""
    if not index.hasnans:
        return index.astype(object)
    return pd.CategoricalIndex(_plain_categorical(index), name=index.name)


def _plain_frame(df, prefix: str, index_name: str, text: str = 'category', apply: bool = True,
                 names: bool = False) -> list:
    """Convert a DataFrame's ``string`` index, column labels and columns in place; return what was converted (with
    ``apply=False`` only what would be, without changing anything).

    Nullable ``string`` columns become categoricals with plain-string categories (``text='category'``; what anndata
    does with obs/var text columns anyway), or, with ``text='object'``, plain object columns when they have no missing
    values. Other text columns with missing values (pandas 3's ``str``, object) become categoricals too: anndata cannot
    write a missing value in a text column. Categorical columns stay categorical; only ``string`` categories become
    plain strings. ``names=True``: the index holds cell or gene names, which must not be missing.
    """
    changed = []
    if names and df.index.hasnans:      # whatever the index type (e.g. a categorical index)
        raise ValueError(f'{index_name} has missing values ({int(df.index.isna().sum())}); '
                         'cell and gene names cannot be missing')
    if _needs_plain(df.index):
        if apply:
            df.index = _plain_index(df.index)
        changed.append(index_name)
    if _is_nullable_string(df.columns.dtype):
        if apply:
            df.columns = df.columns.astype(object)
        changed.append(f'{prefix}.columns')
    for col in df.columns:
        values = df[col]
        dtype = values.dtype
        if isinstance(dtype, pd.CategoricalDtype):
            if _is_nullable_string(dtype.categories.dtype):
                if apply:
                    df[col] = values.cat.rename_categories(dtype.categories.astype(object))
                changed.append(f'{prefix}.{col}')
        elif _needs_plain(values):
            if apply:
                if text == 'object' and not values.isna().any():
                    df[col] = values.astype(object)
                else:
                    df[col] = _plain_categorical(values)
            changed.append(f'{prefix}.{col}')
    return changed


def _plain_value(value, name: str, changed: list, apply: bool = True):
    """``value`` with its ``string`` parts as plain strings: DataFrames are converted in place, dicts and lists
    searched recursively (in place), and ``string`` arrays, text Series and Index (which anndata has no writer for)
    and object text arrays with missing values returned as new arrays. With ``apply=False`` only records what would
    be converted."""
    if isinstance(value, pd.DataFrame):
        changed += _plain_frame(value, name, f'{name}.index', text='object', apply=apply)
    elif isinstance(value, (pd.Series, pd.Index, pd.api.extensions.ExtensionArray)):
        if _needs_plain(value) or (isinstance(value, (pd.Series, pd.Index)) and _is_text(value)):
            changed.append(name)
            return _plain_array(value) if apply else value
    elif isinstance(value, np.ndarray):
        if value.ndim == 1 and _needs_plain(value):
            changed.append(name)
            return _plain_categorical(value) if apply else value
    elif isinstance(value, MutableMapping):
        for key in list(value.keys()):
            new = _plain_value(value[key], f'{name}.{key}', changed, apply)
            if apply:
                value[key] = new
    elif isinstance(value, list):
        for i, item in enumerate(value):
            new = _plain_value(item, f'{name}[{i}]', changed, apply)
            if apply:
                value[i] = new
    return value


def _plain_axis_arrays(mapping, prefix: str, apply: bool) -> list:
    """Convert the DataFrames and arrays of an ``obsm``/``varm``-like mapping."""
    changed = []
    for key in list(mapping.keys()):
        value_changed = []
        value = _plain_value(mapping[key], f'{prefix}.{key}', value_changed, apply)
        if value_changed and apply:
            mapping[key] = value        # also in case the mapping handed out a copy
        changed += value_changed
    return changed


def plain_strings(adata, apply: bool = True) -> list:
    """Convert ``string``-typed names, columns and categories of ``adata`` to plain strings, in place: obs, var, the
    var table and ``varm`` of ``.raw`` (without copying its matrix), DataFrames and arrays in ``obsm`` and ``varm``,
    and DataFrames, arrays, Series and Index at any depth of ``uns`` (also inside lists). Text with missing values is
    converted whatever its string type. Values are unchanged.
    Returns the names of what was converted (empty if nothing was), e.g. ``['var_names', 'obs.sample']``; with
    ``apply=False`` only what would be converted, leaving ``adata`` unchanged.
    """
    changed = []
    if adata.raw is not None:
        changed += [f'raw.{c}' for c in _plain_frame(adata.raw.var, 'var', 'var_names', apply=apply, names=True)]
        changed += _plain_axis_arrays(adata.raw.varm, 'raw.varm', apply)
    obs_changed = _plain_frame(adata.obs, 'obs', 'obs_names', apply=apply, names=True)
    var_changed = _plain_frame(adata.var, 'var', 'var_names', apply=apply, names=True)
    # obs_names/var_names setters keep AnnData's internal state consistent
    if apply and 'obs_names' in obs_changed:
        adata.obs_names = adata.obs.index
    if apply and 'var_names' in var_changed:
        adata.var_names = adata.var.index
    changed += obs_changed + var_changed
    changed += _plain_axis_arrays(adata.obsm, 'obsm', apply)
    changed += _plain_axis_arrays(adata.varm, 'varm', apply)
    _plain_value(adata.uns, 'uns', changed, apply)
    return changed


def report(path, changed) -> None:
    """Print one line saying what was converted, so the task log shows it."""
    if changed:
        shown = ', '.join(changed[:8]) + (f' and {len(changed) - 8} more' if len(changed) > 8 else '')
        log.info(f'{path}: stored as plain strings: {shown}')


def write_plain(adata, path, **kwargs) -> None:
    """Write ``adata`` to ``path`` (``write_h5ad``) after storing its strings as plain strings, so the file can be
    written and read with anndata's default settings. ``adata`` is converted in place. A view is handed to anndata
    as it is when nothing needs converting, and copied first otherwise (anndata itself still turns a view into a copy
    when it stores text columns as categoricals)."""
    if adata.is_view:
        if not plain_strings(adata, apply=False):
            adata.write_h5ad(path, **kwargs)
            return
        adata = adata.copy()
    report(path, plain_strings(adata))
    adata.write_h5ad(path, **kwargs)
