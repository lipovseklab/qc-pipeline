"""Tests of bin/subset.py: `pytest tests/python`. Data are made up here."""
import json
import subprocess
import sys
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
import pytest

BIN = Path(__file__).resolve().parents[2] / 'bin'
sys.path.insert(0, str(BIN))

from subset import select, set_aside_parent_results   # noqa: E402


def parent_adata():
    """Eight cells with annotations, plus results of an earlier analysis of the whole dataset."""
    obs = pd.DataFrame({
        'age': pd.Categorical(['P1', 'P1', 'P2', 'P2', 'P3', 'P3', 'P4', 'P4']),
        'tissue': pd.Categorical(['a', 'b'] * 4),
        'batch': [1, 2] * 4,
        'clusters': pd.Categorical(['0', '1'] * 4),
        'GEP_1': np.linspace(0, 1, 8),
        'GEP_12': np.linspace(1, 0, 8),
        'GEPx': 1.0,                                        # not a usage column: kept
        'topo_clusters_ms_res0.4': pd.Categorical(['0'] * 8),
    }, index=[f'c{i}' for i in range(8)])
    adata = ad.AnnData(np.ones((8, 3), dtype=np.float32), obs=obs)
    adata.obsm['projection'] = np.zeros((8, 2))
    adata.obsp['connectivities'] = np.eye(8)
    adata.varm['PCs'] = np.zeros((3, 2))
    adata.uns['age_colors'] = ['#000000', '#111111', '#222222', '#333333']
    adata.uns['topo_clusters_ms_res0.4_colors'] = ['#444444']
    adata.uns['basis'] = 'msDM'
    return adata


def test_select_where_lists_and_columns():
    obs = parent_adata().obs
    keep = select(obs, {'age': ['P2', 'P3'], 'tissue': ['a']})
    assert list(obs.index[keep]) == ['c2', 'c4']


def test_select_numeric_column_from_text():
    obs = parent_adata().obs
    assert select(obs, {'batch': ['2']}).sum() == 4


def test_select_wrong_type_stops():
    obs = parent_adata().obs
    obs['doublet'] = [True, False] * 4
    assert select(obs, {'doublet': ['false']}).sum() == 4
    with pytest.raises(SystemExit):
        select(obs, {'batch': ['plate1']})
    with pytest.raises(SystemExit):
        select(obs, {'doublet': ['maybe']})


def test_select_unknown_column_stops():
    with pytest.raises(SystemExit):
        select(parent_adata().obs, {'stage': ['x']})


def test_parent_results_set_aside():
    adata = parent_adata()
    done = set_aside_parent_results(adata, 'parent_')
    assert {'parent_GEP_1', 'parent_GEP_12', 'parent_topo_clusters_ms_res0.4'} <= set(adata.obs.columns)
    assert not {'GEP_1', 'GEP_12', 'topo_clusters_ms_res0.4'} & set(adata.obs.columns)
    assert {'GEPx', 'clusters', 'age'} <= set(adata.obs.columns)          # annotations stay
    assert list(adata.obsm) == ['projection']                             # topometry.py handles embeddings
    assert len(adata.obsp) == 0 and len(adata.varm) == 0
    assert sorted(adata.uns) == ['age_colors', 'parent_topo_clusters_ms_res0.4_colors']
    assert len(done) == 4


def test_parent_prefix_taken_uses_next():
    adata = parent_adata()                                # a subset of a subset: parent_ results already there
    adata.obs['parent_GEP_1'] = 0.5
    adata.obs['parent2_GEP_12'] = 0.5
    set_aside_parent_results(adata, 'parent_')
    assert (adata.obs['parent_GEP_1'] == 0.5).all() and (adata.obs['parent2_GEP_12'] == 0.5).all()   # kept
    assert {'parent3_GEP_1', 'parent3_GEP_12', 'parent3_topo_clusters_ms_res0.4'} <= set(adata.obs.columns)
    assert 'parent3_topo_clusters_ms_res0.4_colors' in adata.uns


def run(tmp_path, *args):
    src = tmp_path / 'parent.h5ad'
    parent_adata().write_h5ad(src)
    subprocess.run([sys.executable, str(BIN / 'subset.py'), '--counts', str(src), '--output-dir', str(tmp_path), *args],
                   check=True, capture_output=True, text=True)


def test_cli_where_keeps_categories(tmp_path):
    (tmp_path / 'where.json').write_text(json.dumps({'age': ['P3', 'P4']}))
    run(tmp_path, '--where', str(tmp_path / 'where.json'), '--label', 'late')
    out = ad.read_h5ad(tmp_path / 'adata_late.h5ad')
    assert out.n_obs == 4
    assert list(out.obs['age'].cat.categories) == ['P1', 'P2', 'P3', 'P4']   # colours stay aligned
    assert 'parent_GEP_1' in out.obs and 'projection' in out.obsm


def test_cli_column_value_and_whole_dataset(tmp_path):
    run(tmp_path, '--metadata', 'tissue', '--subset', 'b', '--label', 'tissue_b')
    assert ad.read_h5ad(tmp_path / 'adata_tissue_b.h5ad').n_obs == 4
    run(tmp_path, '--label', 'all', '--keep-parent-results')
    whole = ad.read_h5ad(tmp_path / 'adata_all.h5ad')
    assert whole.n_obs == 8 and 'GEP_1' in whole.obs and 'projection' in whole.obsm


def test_cli_empty_subset_fails(tmp_path):
    (tmp_path / 'where.json').write_text(json.dumps({'age': 'P1', 'tissue': 'b', 'batch': 1}))
    with pytest.raises(subprocess.CalledProcessError):
        run(tmp_path, '--where', str(tmp_path / 'where.json'), '--label', 'none')


def test_cli_never_overwrites_its_input(tmp_path):
    src = tmp_path / 'adata_all.h5ad'                   # the input already has the output's name
    parent_adata().write_h5ad(src)
    before = src.read_bytes()
    result = subprocess.run([sys.executable, str(BIN / 'subset.py'), '--counts', str(src), '--label', 'all',
                             '--output-dir', str(tmp_path)], capture_output=True, text=True)
    assert result.returncode != 0 and 'refusing to overwrite' in result.stderr
    assert src.read_bytes() == before
