"""The subset rule: which nuclei a subset's `where` selects (clusters and communication stages), and the QC filter
the later stages share (passed_qc).

`where` is {column: value or [values]}: a nucleus is kept if it matches every column (any of its values). Numbers are
compared as numbers when the column is numeric, true/false when it is boolean.
"""
import logging
import sys

import numpy as np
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


TRUE_TEXT, FALSE_TEXT = {'true'}, {'false'}


def qc_pass(obs: pd.DataFrame, warn: bool = True) -> np.ndarray:
    """obs qc_pass as a boolean array: a missing value counts as failed. The one rule of every stage that keeps the
    nuclei that pass QC; every nucleus passes without the column."""
    if 'qc_pass' not in obs:
        return np.ones(len(obs), bool)
    values = _as_boolean(obs['qc_pass'])
    missing = int(values.isna().sum())
    if missing and warn:
        log.warning(f'qc_pass is missing on {missing:,} nuclei: they count as failed QC')
    return values.fillna(False).to_numpy(bool)


def _as_boolean(col: pd.Series) -> pd.Series:
    """qc_pass as nullable boolean. Accepted: bool, nullable boolean, the numbers 0 and 1, and the text true/false
    (any case, trimmed). Missing or blank is NA. Anything else stops the stage."""
    if isinstance(col.dtype, pd.CategoricalDtype):
        col = col.astype(object)
    if pd.api.types.is_bool_dtype(col) or (pd.api.types.is_numeric_dtype(col) and col.dropna().isin([0, 1]).all()):
        return col.astype('boolean')
    if not pd.api.types.is_numeric_dtype(col):
        def one(v):
            if v is None or v is pd.NA or (isinstance(v, float) and np.isnan(v)):
                return pd.NA
            if isinstance(v, (bool, np.bool_)):
                return bool(v)
            if isinstance(v, (int, np.integer, float, np.floating)) and v in (0, 1):
                return bool(v)
            if isinstance(v, str):
                t = v.strip().lower()
                if t == '':
                    return pd.NA
                if t in TRUE_TEXT | FALSE_TEXT:
                    return t in TRUE_TEXT
            return v                                    # not bool-like: reported below
        out = col.map(one)
        bad = out[~out.isna() & ~out.map(lambda v: isinstance(v, bool))]
        if bad.empty:
            return out.astype('boolean')
    else:
        bad = col[~col.isna() & ~col.isin([0, 1])]
    others = list(dict.fromkeys(map(repr, bad)))[:3]
    raise SystemExit(f'obs column qc_pass must be true/false; found values like {", ".join(others)}')


def passed_qc(obs: pd.DataFrame, labelled: np.ndarray, what: str) -> tuple:
    """The nuclei that pass QC (obs qc_pass, by qc_pass()), as the clusters stage keeps them, for a later stage that
    selects nuclei by a label (`labelled`: a cluster or a cell-type label; `what` names it in the messages). An AnnData
    from outside the pipeline, or a barcode labels CSV, can label nuclei that failed QC: they are left out.

    Returns (passed per nucleus, record): without a qc_pass column every nucleus passes (with a warning), and the
    record says so."""
    if 'qc_pass' not in obs:
        log.warning('no qc_pass column: every nucleus is used')
        return np.ones(len(obs), bool), {'qc_pass column': False}
    ok = qc_pass(obs)
    failed = int((np.asarray(labelled, bool) & ~ok).sum())
    log.info(f'qc_pass: {int(ok.sum()):,} of {len(obs):,} nuclei')
    if failed:
        log.warning(f'{what} on {failed:,} nuclei that failed QC: left out')
    return ok, {'qc_pass column': True, 'nuclei': len(obs), 'qc_pass': int(ok.sum()), 'labelled, failed QC': failed}
