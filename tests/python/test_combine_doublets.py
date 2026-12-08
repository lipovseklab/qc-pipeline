"""bin/combine_doublets.py: doublet calls are matched to nuclei by barcode, not by row order."""
import sys
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / 'bin'))
from combine_doublets import add_doublet_results   # noqa: E402


def test_calls_follow_the_barcodes_not_the_row_order(tmp_path):
    a = ad.AnnData(X=np.zeros((4, 1)), obs=pd.DataFrame(index=['c1', 'c2', 'c3', 'c4']))
    # vaeda writes cells batch by batch, so its rows can come in another order
    pd.DataFrame({'vaeda_calls': ['doublet', 'singlet', 'singlet', 'doublet']},
                 index=['c3', 'c1', 'c2', 'c4']).to_csv(tmp_path / 'v.csv')
    assert add_doublet_results(a, tmp_path / 'v.csv') == 'vaeda_calls'
    assert list(a.obs['vaeda_calls']) == ['singlet', 'singlet', 'doublet', 'doublet']


def test_other_barcodes_stop_the_step(tmp_path):
    a = ad.AnnData(X=np.zeros((2, 1)), obs=pd.DataFrame(index=['c1', 'c2']))
    pd.DataFrame({'scDblFinder_calls': ['singlet', 'doublet']}, index=['c1', 'c9']).to_csv(tmp_path / 's.csv')
    with pytest.raises(SystemExit, match='have no row'):
        add_doublet_results(a, tmp_path / 's.csv')


def test_numeric_barcodes_stay_strings(tmp_path):
    a = ad.AnnData(X=np.zeros((3, 1)), obs=pd.DataFrame(index=['001', '002', '10']))
    (tmp_path / 's.csv').write_text('barcode,scDblFinder_calls\n002,doublet\n10,singlet\n001,singlet\n')
    add_doublet_results(a, tmp_path / 's.csv')
    assert list(a.obs['scDblFinder_calls']) == ['singlet', 'doublet', 'singlet']


def test_unexpected_calls_stop_the_step(tmp_path):
    a = ad.AnnData(X=np.zeros((2, 1)), obs=pd.DataFrame(index=['c1', 'c2']))
    (tmp_path / 's.csv').write_text('barcode,scDblFinder_calls\nc1,singlet\nc2,NA\n')
    with pytest.raises(SystemExit, match='singlet or doublet'):
        add_doublet_results(a, tmp_path / 's.csv')
