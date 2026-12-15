"""The subset rule: which nuclei a subset's `where` selects (clusters and communication stages).

`where` is {column: value or [values]}: a nucleus is kept if it matches every column (any of its values). Numbers are
compared as numbers when the column is numeric, true/false when it is boolean.
"""
import logging
import sys

import pandas as pd

log = logging.getLogger(__name__)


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
            log.warning(f'{col} has no cells with {missing}')
        keep &= hit
        log.info(f'{col} in {values}: {int(hit.sum())} cells')
    return keep.to_numpy()
