"""bin/doublets_inputs.py and bin/doublets_scdblfinder.R: one scDblFinder task per unit gives the same calls as one
run over all units (samples = unit, seeded BiocParallel), as before. The R part needs $RSCRIPT_DOUBLETS (e.g.
'apptainer exec doublets.sif Rscript'), else Rscript on PATH with scDblFinder."""
import os
import shlex
import subprocess
import sys
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
import pytest
import scipy.sparse as sp

BIN = Path(__file__).resolve().parents[2] / 'bin'
# the v2.0.0 call: every unit in one run, on 2 cores
ONE_RUN = """
suppressPackageStartupMessages({library(scDblFinder); library(anndataR); library(BiocParallel)})
seed <- 444
set.seed(seed)
sce <- read_h5ad("full.h5ad")$as_SingleCellExperiment()
counts(sce) <- assay(sce, "counts")
sce <- scDblFinder(sce, samples = "plate", nfeatures = sum(rowData(sce)$highly_variable),
                   BPPARAM = MulticoreParam(2, RNGseed = seed))
write.csv(data.frame(doublet_scdblfinder = sce$scDblFinder.class, doublet_scdblfinder_score = sce$scDblFinder.score,
                     row.names = colnames(sce)), "one_run.csv")
"""


def _rscript():
    cmd = shlex.split(os.environ.get('RSCRIPT_DOUBLETS', 'Rscript'))
    try:
        r = subprocess.run(cmd + ['-e', 'library(scDblFinder); library(anndataR)'], capture_output=True)
        ok = r.returncode == 0
    except OSError:
        ok = False
    return cmd if ok else None


def _adata():
    """3 plates, not in sorted order in obs, nuclei of the plates interleaved."""
    rng = np.random.default_rng(0)
    n, genes = 1500, 400
    rate = rng.gamma(0.5, 4, genes)
    x = rng.poisson(np.tile(rate, (n, 1)) * rng.uniform(0.5, 2, (n, 1)))
    plate = np.array(['p_c', 'p_a', 'p_b'])[rng.integers(0, 3, n)]
    adata = ad.AnnData(X=sp.csr_matrix(x.astype(np.float32)),
                       obs=pd.DataFrame({'plate': plate}, index=[f'n{i}' for i in range(n)]),
                       var=pd.DataFrame({'highly_variable_qc': np.arange(genes) < 150},
                                        index=[f'g{i}' for i in range(genes)]))
    return adata


def _inputs(tmp_path):
    _adata().write_h5ad(tmp_path / 'qc.h5ad')
    r = subprocess.run([sys.executable, str(BIN / 'doublets_inputs.py'), '--adata=qc.h5ad', '--unit=plate'],
                       cwd=tmp_path, capture_output=True, text=True, env={**os.environ, 'PYTHONPATH': str(BIN)})
    assert r.returncode == 0, r.stderr


def test_inputs_write_one_file_per_unit_in_category_order(tmp_path):
    _inputs(tmp_path)
    files = sorted(tmp_path.glob('scDblFinder_in_*.h5ad'))
    assert [f.name for f in files] == [f'scDblFinder_in_{k:04d}.h5ad' for k in (1, 2, 3)]
    # k is the unit's place among the sorted categories, as R reads the factor levels
    assert [set(ad.read_h5ad(f).obs['plate']) for f in files] == [{'p_a'}, {'p_b'}, {'p_c'}]
    assert (tmp_path / 'barcodes.txt').read_text().split() == list(_adata().obs_names)


@pytest.mark.skipif(_rscript() is None, reason='no Rscript with scDblFinder (set RSCRIPT_DOUBLETS)')
def test_one_task_per_unit_gives_the_calls_of_one_run_over_all_units(tmp_path):
    _inputs(tmp_path)
    # the one-run reference reads every unit in one file, as doublets_inputs.py wrote before
    full = ad.read_h5ad(tmp_path / 'qc.h5ad')
    slim = ad.AnnData(X=full.X, obs=full.obs[['plate']].astype('category'),
                      var=pd.DataFrame({'highly_variable': full.var['highly_variable_qc'].to_numpy()},
                                       index=full.var_names))
    slim.layers['counts'] = slim.X
    slim.write_h5ad(tmp_path / 'full.h5ad')
    (tmp_path / 'one_run.R').write_text(ONE_RUN)
    run = lambda *a: subprocess.run(_rscript() + list(a), cwd=tmp_path, capture_output=True, text=True)  # noqa: E731
    r = run('one_run.R')
    assert r.returncode == 0, r.stderr
    script = str(BIN / 'doublets_scdblfinder.R')
    for f in sorted(tmp_path.glob('scDblFinder_in_*.h5ad')):
        r = run(script, 'unit', f.name, '444', str(int(f.stem.split('_')[-1])), 'NA')
        assert r.returncode == 0, r.stderr
    r = run(script, 'join', 'barcodes.txt', *sorted(p.name for p in tmp_path.glob('doublets_scdblfinder_*.rds')))
    assert r.returncode == 0, r.stderr
    assert (tmp_path / 'doublets_scdblfinder.csv').read_bytes() == (tmp_path / 'one_run.csv').read_bytes()
    assert (pd.read_csv(tmp_path / 'one_run.csv', index_col=0)['doublet_scdblfinder'] == 'doublet').any()
