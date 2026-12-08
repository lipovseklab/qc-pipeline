"""bin/obs_table.py: per-nucleus tables are read as text and matched to nuclei by barcode."""
import sys
from pathlib import Path

import pandas as pd
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / 'bin'))
from obs_table import ObsTableError, match_to_obs, read_obs_column, read_obs_table   # noqa: E402


def test_numeric_barcodes_and_values_stay_text(tmp_path):
    # pandas reads an all-numeric index as numbers even with dtype=str, when given index_col
    (tmp_path / 't.csv').write_text('barcode,cluster\n001,07\n002,NA\n')
    t = read_obs_table(tmp_path / 't.csv')
    assert list(t.index) == ['001', '002'] and list(t['cluster']) == ['07', 'NA']


def test_gzipped_and_byte_order_mark(tmp_path):
    pd.DataFrame({'c': ['1', '2']}, index=pd.Index(['a', 'b'], name='bc')).to_csv(tmp_path / 't.csv.gz')
    assert list(read_obs_table(tmp_path / 't.csv.gz').index) == ['a', 'b']
    (tmp_path / 'b.csv').write_bytes('﻿bc,c\na,1\n'.encode())
    assert list(read_obs_table(tmp_path / 'b.csv').index) == ['a']


def test_values_follow_barcodes_not_row_order():
    v = pd.Series(['x', 'y', 'z'], index=['c3', 'c1', 'c2'])
    assert list(match_to_obs(v, ['c1', 'c2', 'c3'], 't')) == ['y', 'z', 'x']


@pytest.mark.parametrize('index, obs, msg', [
    (['c1', 'c1'], ['c1'], 'more than once in the table'),
    (['c1'], ['c1', 'c1'], 'more than once in the AnnData'),
    (['c1'], ['c1', 'c2'], 'have no row'),
    (['c1', 'c9'], ['c1'], 'not in the AnnData'),
])
def test_mismatches_stop(index, obs, msg):
    with pytest.raises(ObsTableError, match=msg):
        match_to_obs(pd.Series('x', index=index), obs, 't')


def test_allow_extra_and_missing():
    v = pd.Series(['x', 'y'], index=['c1', 'c9'])
    out = match_to_obs(v, ['c1', 'c2'], 't', allow_extra=True, allow_missing=True)
    assert out['c1'] == 'x' and pd.isna(out['c2'])


def test_read_obs_column_names_a_missing_column(tmp_path):
    (tmp_path / 't.csv').write_text('bc,a\nc1,1\n')
    with pytest.raises(ObsTableError, match="no column 'b'"):
        read_obs_column(tmp_path / 't.csv', 'b', ['c1'])
