"""bin/doublets_combine.py: doublet calls are matched to nuclei by barcode, not by row order."""
import sys
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / 'bin'))
from doublets_combine import add_calls   # noqa: E402
from core.obs_table import ObsTableError      # noqa: E402


def calls_csv(path, index, calls, column='doublet_vaeda'):
    pd.DataFrame({column: calls, f'{column}_score': np.linspace(0, 1, len(calls))}, index=index).to_csv(path)
    return path


def test_calls_follow_the_barcodes_not_the_row_order(tmp_path):
    a = ad.AnnData(X=np.zeros((4, 1)), obs=pd.DataFrame(index=['c1', 'c2', 'c3', 'c4']))
    # vaeda writes nuclei unit by unit, so its rows can come in another order
    csv = calls_csv(tmp_path / 'v.csv', ['c3', 'c1', 'c2', 'c4'], ['doublet', 'singlet', 'singlet', 'doublet'])
    assert add_calls(a, csv) == 'doublet_vaeda'
    assert list(a.obs['doublet_vaeda']) == ['singlet', 'singlet', 'doublet', 'doublet']
    assert a.obs.loc['c3', 'doublet_vaeda_score'] == 0.0


def test_other_barcodes_stop_the_step(tmp_path):
    a = ad.AnnData(X=np.zeros((2, 1)), obs=pd.DataFrame(index=['c1', 'c2']))
    csv = calls_csv(tmp_path / 's.csv', ['c1', 'c9'], ['singlet', 'doublet'], 'doublet_scdblfinder')
    with pytest.raises(ObsTableError):
        add_calls(a, csv)


def test_numeric_barcodes_stay_strings(tmp_path):
    a = ad.AnnData(X=np.zeros((3, 1)), obs=pd.DataFrame(index=['001', '002', '10']))
    (tmp_path / 's.csv').write_text('barcode,doublet_scdblfinder,doublet_scdblfinder_score\n'
                                    '002,doublet,0.9\n10,singlet,0.1\n001,singlet,0.2\n')
    add_calls(a, tmp_path / 's.csv')
    assert list(a.obs['doublet_scdblfinder']) == ['singlet', 'doublet', 'singlet']


def test_unexpected_calls_stop_the_step(tmp_path):
    a = ad.AnnData(X=np.zeros((2, 1)), obs=pd.DataFrame(index=['c1', 'c2']))
    (tmp_path / 's.csv').write_text('barcode,doublet_scdblfinder,doublet_scdblfinder_score\n'
                                    'c1,singlet,0.1\nc2,NA,0.5\n')
    with pytest.raises(ObsTableError, match='singlet or doublet'):
        add_calls(a, tmp_path / 's.csv')


def test_a_rerun_leaves_no_calls_from_the_earlier_run(tmp_path):
    """start: doublets on an AnnData that already has vaeda calls, now with scDblFinder only."""
    import subprocess
    bin_dir = Path(__file__).resolve().parents[2] / 'bin'
    obs = pd.DataFrame({'plate': ['B1'] * 3, 'doublet_vaeda': ['doublet'] * 3, 'doublet': ['doublet'] * 3},
                       index=['c1', 'c2', 'c3'])
    ad.AnnData(X=np.zeros((3, 1)), obs=obs).write_h5ad(tmp_path / 'in.h5ad')
    csv = calls_csv(tmp_path / 's.csv', ['c1', 'c2', 'c3'], ['singlet', 'doublet', 'singlet'], 'doublet_scdblfinder')
    r = subprocess.run([sys.executable, str(bin_dir / 'doublets_combine.py'), '--adata', str(tmp_path / 'in.h5ad'),
                        '--scdblfinder-csv', str(csv), '--unit', 'plate'], capture_output=True, text=True, cwd=tmp_path)
    assert r.returncode == 0, r.stderr
    out = ad.read_h5ad(tmp_path / 'adata_doublets.h5ad')
    assert 'doublet_vaeda' not in out.obs
    assert list(out.obs['doublet']) == ['singlet', 'doublet', 'singlet']
    assert out.uns['doublets']['methods'] == ['scdblfinder']
