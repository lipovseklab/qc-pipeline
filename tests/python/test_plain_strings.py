"""Tests of bin/core/plain_strings.py: `pytest tests/python`. Data are made up here."""
import sys
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / 'bin'))

from core.plain_strings import _plain_frame, plain_strings, write_plain   # noqa: E402

S = 'string'    # pandas' nullable string type (missing value pd.NA)
PANDAS_STR_DEFAULT = isinstance(pd.Series(['a']).dtype, pd.StringDtype)     # pandas 3


def nullable(dtype):
    """pandas' nullable string type; not pandas 3's default `str` (missing value NaN), which anndata writes as is."""
    return isinstance(dtype, pd.StringDtype) and dtype.na_value is pd.NA


def nullable_adata():
    """Nullable `string` names and columns in obs, var, .raw, obsm and (nested) uns frames, next to a categorical and
    a numeric column that must come through unchanged."""
    obs = pd.DataFrame({
        'sample': pd.array(['s1', 's2', 's1', None], dtype=S),
        'empty': pd.array([None] * 4, dtype=S),
        'group': pd.Categorical(['b', 'a', 'b', 'a'], categories=['b', 'a'], ordered=True),
        'group_s': pd.Categorical(pd.array(['x', 'y', 'x', 'y'], dtype=S)),
        'n': [1, 2, 3, 4],
    }, index=pd.Index([f'cell{i}' for i in range(4)], dtype=S))
    var = pd.DataFrame({'gene_id': pd.array(['id0', 'id1', 'id2'], dtype=S)},
                       index=pd.Index(['g0', 'g1', 'g2'], dtype=S))
    adata = ad.AnnData(np.arange(12, dtype=np.float32).reshape(4, 3), obs=obs, var=var)
    adata.raw = adata.copy()
    adata.obsm['meta'] = pd.DataFrame({'label': pd.array(['p', 'q', 'p', 'q'], dtype=S)}, index=adata.obs_names)
    adata.uns['table'] = pd.DataFrame({'gene': pd.array(['g0', 'g1'], dtype=S),
                                       'note': pd.array(['ok', None], dtype=S),
                                       'score': [0.5, 1.5]},
                                      index=pd.Index(['r0', 'r1'], dtype=S))
    adata.uns['nested'] = {'deeper': {'frame': pd.DataFrame({'t': pd.array(['u', 'v'], dtype=S)})}}
    # bare arrays, e.g. .unique() of a string column, also inside lists
    adata.uns['labels'] = pd.array(['a', 'b', None], dtype=S)
    adata.uns['series'] = pd.Series(['c', 'd'], dtype=S)
    adata.uns['index'] = pd.Index(['e', 'f'], dtype=S)
    adata.uns['list'] = [pd.array(['g', 'h'], dtype=S), pd.array(['i', 'j'], dtype=S)]
    return adata


def nullable_left(adata):
    """Every place still holding a nullable string type."""
    def frame(df, name):
        found = [f'{name}.index'] if nullable(df.index.dtype) else []
        for col in df.columns:
            dtype = df[col].dtype
            if nullable(dtype) or (isinstance(dtype, pd.CategoricalDtype) and nullable(dtype.categories.dtype)):
                found.append(f'{name}.{col}')
        return found
    found = frame(adata.obs, 'obs') + frame(adata.var, 'var') + frame(adata.raw.var, 'raw.var')
    found += frame(adata.obsm['meta'], 'obsm.meta') + frame(adata.uns['table'], 'uns.table')
    found += frame(adata.uns['nested']['deeper']['frame'], 'uns.nested.deeper.frame')
    arrays = {'uns.labels': adata.uns['labels'], 'uns.series': adata.uns['series'], 'uns.index': adata.uns['index'],
              'uns.list[0]': adata.uns['list'][0], 'uns.list[1]': adata.uns['list'][1]}
    found += [name for name, a in arrays.items() if nullable(a.dtype)]
    return found


def test_converts_everything_to_plain_strings():
    adata = nullable_adata()
    changed = plain_strings(adata)
    assert nullable_left(adata) == []
    assert {'obs_names', 'var_names', 'obs.sample', 'obs.empty', 'obs.group_s', 'var.gene_id', 'raw.var_names',
            'raw.var.gene_id', 'obsm.meta.label', 'uns.table.index', 'uns.table.gene', 'uns.table.note',
            'uns.nested.deeper.frame.t', 'uns.labels', 'uns.series', 'uns.index', 'uns.list[0]',
            'uns.list[1]'} <= set(changed)
    assert adata.obs_names.dtype == object and adata.var_names.dtype == object
    assert adata.raw.var_names.dtype == object
    assert plain_strings(adata) == []           # nothing left to do


def test_values_unchanged():
    adata = nullable_adata()
    plain_strings(adata)
    assert list(adata.obs_names) == ['cell0', 'cell1', 'cell2', 'cell3']
    assert list(adata.var_names) == ['g0', 'g1', 'g2']
    # obs/var text columns: categoricals with plain categories, missing values kept missing
    assert adata.obs['sample'].dtype == 'category'
    assert adata.obs['sample'].cat.categories.dtype == object
    assert adata.obs['sample'].tolist()[:3] == ['s1', 's2', 's1'] and pd.isna(adata.obs['sample'].iloc[3])
    assert adata.obs['empty'].isna().all()
    # categoricals stay categoricals, with their order
    assert adata.obs['group'].cat.categories.tolist() == ['b', 'a'] and adata.obs['group'].cat.ordered
    assert adata.obs['group_s'].dtype == 'category' and adata.obs['group_s'].tolist() == ['x', 'y', 'x', 'y']
    assert adata.obs['n'].tolist() == [1, 2, 3, 4]
    # uns frames: complete text columns become object columns, ones with missing values categoricals
    table = adata.uns['table']
    assert table['gene'].dtype == object and table['gene'].tolist() == ['g0', 'g1']
    assert table['note'].dtype == 'category' and table['note'].iloc[0] == 'ok' and pd.isna(table['note'].iloc[1])
    assert list(table.index) == ['r0', 'r1'] and table['score'].tolist() == [0.5, 1.5]
    assert adata.obsm['meta']['label'].tolist() == ['p', 'q', 'p', 'q']
    np.testing.assert_array_equal(adata.X, np.arange(12).reshape(4, 3))
    # bare arrays: object arrays, or categoricals when they have missing values
    labels = adata.uns['labels']
    assert isinstance(labels, pd.Categorical) and list(labels[:2]) == ['a', 'b'] and pd.isna(labels[2])
    for key, expected in [('series', ['c', 'd']), ('index', ['e', 'f'])]:
        assert isinstance(adata.uns[key], np.ndarray) and adata.uns[key].dtype == object
        assert adata.uns[key].tolist() == expected
    assert adata.uns['list'][0].tolist() == ['g', 'h'] and adata.uns['list'][1].tolist() == ['i', 'j']


def test_nested_lists_and_dicts():
    nested = {'a': [{'b': pd.array(['x', None], dtype=S)}, 'plain', 3], 'c': pd.Series(['y'], dtype=S)}
    adata = ad.AnnData(np.ones((1, 1), dtype=np.float32))
    adata.uns['nested'] = nested
    changed = plain_strings(adata)
    assert set(changed) == {'uns.nested.a[0].b', 'uns.nested.c'}
    inner = adata.uns['nested']['a'][0]['b']
    assert isinstance(inner, pd.Categorical) and inner[0] == 'x' and pd.isna(inner[1])
    assert adata.uns['nested']['a'][1:] == ['plain', 3] and adata.uns['nested']['c'].tolist() == ['y']


def test_default_str_left_alone():
    """pandas 3's default `str` type (missing value NaN) is written by anndata as is, so it is not reported."""
    if not PANDAS_STR_DEFAULT:
        pytest.skip('pandas 2: str is not the default type, and anndata refuses it')
    obs = pd.DataFrame({'s': pd.array(['a', 'b'], dtype=pd.StringDtype(na_value=np.nan))}, index=['c0', 'c1'])
    adata = ad.AnnData(np.ones((2, 1), dtype=np.float32), obs=obs)
    assert plain_strings(adata) == []


def test_default_settings_refuse_nullable_strings(tmp_path):
    """The reason for plain_strings: with the option off, anndata will not write the unconverted object."""
    with ad.settings.override(allow_write_nullable_strings=False), pytest.raises(Exception):
        nullable_adata().write_h5ad(tmp_path / 'nullable.h5ad')


def test_write_plain_round_trip(tmp_path):
    path = tmp_path / 'plain.h5ad'
    adata = nullable_adata()
    with ad.settings.override(allow_write_nullable_strings=False):
        write_plain(adata, path)
        back = ad.read_h5ad(path)
        back.write_h5ad(tmp_path / 'again.h5ad')    # what downstream code does with the file
    assert list(back.obs_names) == list(adata.obs_names)
    assert back.obs['sample'].tolist()[:3] == ['s1', 's2', 's1'] and pd.isna(back.obs['sample'].iloc[3])
    assert back.obs['group'].cat.categories.tolist() == ['b', 'a']
    assert back.raw.var['gene_id'].tolist() == ['id0', 'id1', 'id2']
    assert back.uns['table']['gene'].tolist() == ['g0', 'g1']
    assert back.uns['nested']['deeper']['frame']['t'].tolist() == ['u', 'v']
    assert back.obsm['meta']['label'].tolist() == ['p', 'q', 'p', 'q']
    assert list(back.uns['labels'][:2]) == ['a', 'b'] and pd.isna(back.uns['labels'][2])
    assert list(back.uns['index']) == ['e', 'f'] and np.asarray(back.uns['list']).tolist() == [['g', 'h'], ['i', 'j']]


def test_write_plain_view(tmp_path):
    """A view (e.g. a gene subset, as doublets_inputs.py writes) is copied and written."""
    adata = nullable_adata()
    with ad.settings.override(allow_write_nullable_strings=False):
        write_plain(adata[:, ['g0', 'g2']], tmp_path / 'view.h5ad')
    back = ad.read_h5ad(tmp_path / 'view.h5ad')
    assert list(back.var_names) == ['g0', 'g2']


def test_text_with_missing_values_any_string_type(tmp_path):
    """pandas 3's default `str` (missing value NaN) and object text are left alone, unless they have missing values,
    which anndata will not write in a uns frame or an array."""
    strnan = pd.StringDtype(na_value=np.nan)
    adata = ad.AnnData(np.ones((2, 1), dtype=np.float32), obs=pd.DataFrame(index=['c0', 'c1']))
    adata.uns['table'] = pd.DataFrame({
        'str_missing': pd.array(['a', None], dtype=strnan),
        'str_full': pd.array(['a', 'b'], dtype=strnan),
        'object_missing': pd.Series(['a', None], dtype=object),
        'object_full': pd.Series(['a', 'b'], dtype=object),
    })
    adata.uns['array'] = pd.array(['x', None], dtype=strnan)
    expected = {'uns.table.str_missing', 'uns.table.object_missing', 'uns.array'}
    assert set(plain_strings(adata)) == expected | (set() if PANDAS_STR_DEFAULT else {'uns.table.str_full'})
    table = adata.uns['table']
    for col in ['str_missing', 'object_missing']:
        assert table[col].dtype == 'category' and table[col].iloc[0] == 'a' and pd.isna(table[col].iloc[1])
    assert table['object_full'].dtype == object
    if PANDAS_STR_DEFAULT:
        assert table['str_full'].dtype == strnan
    else:   # under pandas 2 anndata refuses any string type, so it is converted too
        assert table['str_full'].dtype == object
    with ad.settings.override(allow_write_nullable_strings=False):
        write_plain(adata, tmp_path / 'missing.h5ad')
    back = ad.read_h5ad(tmp_path / 'missing.h5ad')
    assert back.uns['table']['str_missing'].iloc[0] == 'a' and pd.isna(back.uns['table']['str_missing'].iloc[1])


def test_index_with_missing_values(tmp_path):
    """A missing index value of a uns frame stays missing (categorical index); missing cell names are an error."""
    adata = ad.AnnData(np.ones((2, 1), dtype=np.float32), obs=pd.DataFrame(index=['c0', 'c1']))
    adata.uns['table'] = pd.DataFrame({'v': [1, 2, 3]}, index=pd.Index(['r0', None, 'r2'], dtype=S))
    assert plain_strings(adata) == ['uns.table.index']
    index = adata.uns['table'].index
    assert isinstance(index, pd.CategoricalIndex) and index.categories.dtype == object
    assert index[0] == 'r0' and pd.isna(index[1])
    with ad.settings.override(allow_write_nullable_strings=False):
        write_plain(adata, tmp_path / 'index.h5ad')
    back = ad.read_h5ad(tmp_path / 'index.h5ad').uns['table']
    assert back.index[2] == 'r2' and pd.isna(back.index[1]) and back['v'].tolist() == [1, 2, 3]

    obs = pd.DataFrame({'n': [1, 2]})
    obs.index = pd.Index(['c0', None], dtype=S)
    with pytest.raises(ValueError, match='obs_names has missing values'):
        _plain_frame(obs, 'obs', 'obs_names', names=True)


def test_raw_varm(tmp_path):
    """A nullable column only in .raw.varm is converted, without copying .raw's matrix."""
    full = ad.AnnData(np.ones((2, 3), dtype=np.float32), obs=pd.DataFrame(index=['c0', 'c1']),
                      var=pd.DataFrame(index=['g0', 'g1', 'g2']))
    full.varm['info'] = pd.DataFrame({'t': pd.array(['a', 'b', None], dtype=S)}, index=full.var_names)
    adata = full[:, ['g0', 'g1']].copy()
    del adata.varm['info']
    adata.raw = full
    raw_x = adata.raw.X
    assert plain_strings(adata) == ['raw.varm.info.t']
    assert adata.raw.X is raw_x
    t = adata.raw.varm['info']['t']
    assert t.dtype == 'category' and t.tolist()[:2] == ['a', 'b'] and pd.isna(t.iloc[2])
    with ad.settings.override(allow_write_nullable_strings=False):
        write_plain(adata, tmp_path / 'raw.h5ad')
    assert ad.read_h5ad(tmp_path / 'raw.h5ad').raw.varm['info']['t'].tolist()[:2] == ['a', 'b']


def test_write_plain_view_without_conversion_is_not_copied(tmp_path, monkeypatch):
    adata = ad.AnnData(np.ones((3, 2), dtype=np.float32), obs=pd.DataFrame(index=['c0', 'c1', 'c2']),
                       var=pd.DataFrame(index=['g0', 'g1']))
    view = adata[:2]
    snapshot = view.obs.copy()

    def no_copy(self, *args, **kwargs):
        raise AssertionError('copied')
    monkeypatch.setattr(ad.AnnData, 'copy', no_copy)
    write_plain(view, tmp_path / 'view.h5ad')
    pd.testing.assert_frame_equal(view.obs, snapshot)
    assert ad.read_h5ad(tmp_path / 'view.h5ad').n_obs == 2


def test_dry_run_changes_nothing():
    adata = nullable_adata()
    # the dry run also lists obsm.meta.index, which the real run converts through obs_names
    assert set(plain_strings(nullable_adata())) <= set(plain_strings(adata, apply=False))
    assert 'obs.sample' in nullable_left(adata) and 'uns.labels' in nullable_left(adata)


def test_missing_names_in_categorical_index():
    """Missing cell names are an error whatever the index type."""
    obs = pd.DataFrame({'n': [1, 2]}, index=pd.CategoricalIndex(['c0', None]))
    with pytest.raises(ValueError, match='obs_names has missing values'):
        _plain_frame(obs, 'obs', 'obs_names', names=True)


def test_uns_text_series_index_and_object_arrays(tmp_path):
    """anndata has no writer for Series or Index in uns, and none for missing values in an object text array."""
    adata = ad.AnnData(np.ones((2, 1), dtype=np.float32), obs=pd.DataFrame(index=['c0', 'c1']))
    adata.uns['series'] = pd.Series(['a', 'b'], dtype=object)
    adata.uns['index'] = pd.Index(['c', 'd'])
    adata.uns['object_missing'] = np.array(['e', None], dtype=object)
    adata.uns['object_full'] = np.array(['f', 'g'], dtype=object)
    adata.uns['numbers'] = np.array([1, 2])
    assert set(plain_strings(adata)) == {'uns.series', 'uns.index', 'uns.object_missing'}
    assert isinstance(adata.uns['series'], np.ndarray) and adata.uns['series'].tolist() == ['a', 'b']
    assert isinstance(adata.uns['index'], np.ndarray) and adata.uns['index'].tolist() == ['c', 'd']
    missing = adata.uns['object_missing']
    assert isinstance(missing, pd.Categorical) and missing[0] == 'e' and pd.isna(missing[1])
    with ad.settings.override(allow_write_nullable_strings=False):
        write_plain(adata, tmp_path / 'uns.h5ad')
    back = ad.read_h5ad(tmp_path / 'uns.h5ad').uns
    assert list(back['series']) == ['a', 'b'] and back['object_missing'][0] == 'e' and pd.isna(back['object_missing'][1])
    assert list(back['object_full']) == ['f', 'g'] and list(back['numbers']) == [1, 2]
