"""Tests of bin/core/subsets.py: `pytest tests/python`. Data are made up here."""
import pandas as pd
import pytest

from core.subsets import select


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


def test_passed_qc_counts_labels_on_failed_nuclei():
    """qc_pass (nullable: missing = failed) and the labelled nuclei; no column: every nucleus passes."""
    import numpy as np

    from core.subsets import passed_qc
    obs = pd.DataFrame({'qc_pass': pd.array([True, False, None, True], dtype='boolean')})
    ok, rec = passed_qc(obs, np.array([True, True, True, False]), 'labels')
    assert ok.tolist() == [True, False, False, True]
    assert rec == {'qc_pass column': True, 'nuclei': 4, 'qc_pass': 2, 'labelled, failed QC': 2}
    ok, rec = passed_qc(obs.drop(columns='qc_pass'), np.ones(4, bool), 'labels')
    assert ok.all() and rec == {'qc_pass column': False}


@pytest.mark.parametrize('values', [[True, False, None, True], [True, False, float('nan'), True],
                                    pd.array([True, False, None, True], dtype='boolean')])
def test_qc_pass_counts_a_missing_value_as_failed(values, caplog):
    """The one qc_pass rule of steps clusters, programmes and communication: missing (None, NaN, NA) = failed,
    with a warning that names the column and the count."""
    from core.subsets import qc_pass
    assert qc_pass(pd.DataFrame({'qc_pass': values})).tolist() == [True, False, False, True]
    assert 'qc_pass is missing on 1 nuclei: they count as failed QC' in caplog.text
    assert qc_pass(pd.DataFrame(index=range(3))).tolist() == [True] * 3          # no column: every nucleus passes


@pytest.mark.parametrize('values', [
    [True, False, True],                                           # bool
    pd.array([True, False, True], dtype='boolean'),                # nullable boolean
    [1, 0, 1],                                                     # 0/1 integers
    [1.0, 0.0, 1.0],                                               # 0/1 floats
    ['True', 'false', ' TRUE '],                                   # text from a CSV: any case, trimmed
    pd.Categorical(['True', 'False', 'True']),                     # categorical text
])
def test_qc_pass_accepts_bool_like_values(values):
    from core.subsets import qc_pass
    assert qc_pass(pd.DataFrame({'qc_pass': values})).tolist() == [True, False, True]


def test_qc_pass_counts_blank_text_as_missing_and_can_skip_the_warning(caplog):
    from core.subsets import qc_pass
    assert qc_pass(pd.DataFrame({'qc_pass': ['true', '', None]}), warn=False).tolist() == [True, False, False]
    assert 'qc_pass is missing' not in caplog.text


@pytest.mark.parametrize('values, shown', [(['yes', 'no', 'True'], "'yes', 'no'"), ([0, 1, 2], '2'),
                                           (pd.Categorical(['pass', 'fail']), "'pass', 'fail'")])
def test_qc_pass_refuses_other_values_and_names_them(values, shown):
    from core.subsets import qc_pass
    with pytest.raises(SystemExit, match=f'obs column qc_pass must be true/false; found values like {shown}'):
        qc_pass(pd.DataFrame({'qc_pass': values}))
