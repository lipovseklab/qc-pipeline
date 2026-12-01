"""Tests of bin/plain_strings.py: `pytest tests/python`. Data are made up here."""
import sys
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / 'bin'))

from plain_strings import plain_strings, write_plain   # noqa: E402

S = 'string'    # pandas' nullable string type (missing value pd.NA)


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
    return adata


def nullable_left(adata):
    """Every place still holding a nullable string type."""
    def frame(df, name):
        found = [f'{name}.index'] if isinstance(df.index.dtype, pd.StringDtype) else []
        for col in df.columns:
            dtype = df[col].dtype
            if isinstance(dtype, pd.StringDtype) or (
                    isinstance(dtype, pd.CategoricalDtype) and isinstance(dtype.categories.dtype, pd.StringDtype)):
                found.append(f'{name}.{col}')
        return found
    found = frame(adata.obs, 'obs') + frame(adata.var, 'var') + frame(adata.raw.var, 'raw.var')
    found += frame(adata.obsm['meta'], 'obsm.meta') + frame(adata.uns['table'], 'uns.table')
    found += frame(adata.uns['nested']['deeper']['frame'], 'uns.nested.deeper.frame')
    return found


def test_converts_everything_to_plain_strings():
    adata = nullable_adata()
    changed = plain_strings(adata)
    assert nullable_left(adata) == []
    assert {'obs_names', 'var_names', 'obs.sample', 'obs.empty', 'obs.group_s', 'var.gene_id', 'raw.var_names',
            'raw.var.gene_id', 'obsm.meta.label', 'uns.table.index', 'uns.table.gene', 'uns.table.note',
            'uns.nested.deeper.frame.t'} <= set(changed)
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


def test_write_plain_view(tmp_path):
    """A view (e.g. a gene subset, as prep_doublets.py writes) is copied and written."""
    adata = nullable_adata()
    with ad.settings.override(allow_write_nullable_strings=False):
        write_plain(adata[:, ['g0', 'g2']], tmp_path / 'view.h5ad')
    back = ad.read_h5ad(tmp_path / 'view.h5ad')
    assert list(back.var_names) == ['g0', 'g2']
