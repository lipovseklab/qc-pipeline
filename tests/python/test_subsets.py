"""Tests of bin/core/subsets.py: `pytest tests/python`. Data are made up here."""
import sys
from pathlib import Path

import pandas as pd
import pytest

BIN = Path(__file__).resolve().parents[2] / 'bin'
sys.path.insert(0, str(BIN))

from core.subsets import select   # noqa: E402


def annotations() -> pd.DataFrame:
    """obs of eight nuclei: categorical, text and numeric columns."""
    return pd.DataFrame({
        'age': pd.Categorical(['P1', 'P1', 'P2', 'P2', 'P3', 'P3', 'P4', 'P4']),
        'tissue': pd.Categorical(['a', 'b'] * 4),
        'batch': [1, 2] * 4,
    }, index=[f'c{i}' for i in range(8)])


def test_select_where_lists_and_columns():
    obs = annotations()
    keep = select(obs, {'age': ['P2', 'P3'], 'tissue': ['a']})
    assert list(obs.index[keep]) == ['c2', 'c4']


def test_select_numeric_column_from_text():
    obs = annotations()
    assert select(obs, {'batch': ['2']}).sum() == 4


def test_select_wrong_type_stops():
    obs = annotations()
    obs['doublet'] = [True, False] * 4
    assert select(obs, {'doublet': ['false']}).sum() == 4
    with pytest.raises(SystemExit):
        select(obs, {'batch': ['plate1']})
    with pytest.raises(SystemExit):
        select(obs, {'doublet': ['maybe']})


def test_select_unknown_column_stops():
    with pytest.raises(SystemExit):
        select(annotations(), {'stage': ['x']})
