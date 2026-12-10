"""Reading an h5ad file in pieces with h5py: tables, names and the count matrix in blocks, so a large file is never
loaded whole. Shared by bin/check_input.py and the stage contract check (bin/core/contracts.py)."""
import anndata as ad
import h5py
import numpy as np
import pandas as pd

CHUNK = 20_000   # rows read at a time, so a large file is not loaded whole


def value_blocks(node, n_obs):
    """The stored values of an h5ad matrix in blocks, read straight from the file (anndata's backed mode would load
    layers whole): a sparse matrix's data array (any layout), a dense one by rows."""
    if isinstance(node, h5py.Group):                     # sparse: data / indices / indptr
        data = node['data']
        for start in range(0, data.shape[0], CHUNK * 100):
            yield data[start:start + CHUNK * 100]
    else:
        for start in range(0, n_obs, CHUNK):
            yield np.asarray(node[start:start + CHUNK]).ravel()


def counts_problems(X, n_obs, where):
    """What is wrong with the stored values of X (each kind once); empty if all are finite, non-negative whole
    numbers."""
    found = set()
    for values in value_blocks(X, n_obs):
        values = np.asarray(values)
        finite = np.isfinite(values)
        if not finite.all():
            found.add('finite')
        v = values[finite]
        if (v < 0).any():
            found.add('negative')
        if (v != np.round(v)).any():
            found.add('whole')
        if len(found) == 3:
            break
    text = {'finite': f'{where} has values that are not finite (NaN or infinite)',
            'negative': f'{where} has negative values',
            'whole': (f'{where} has values that are not whole numbers: it looks normalised or log-transformed. '
                      f'The pipeline needs raw counts')}
    return [text[k] for k in ('finite', 'negative', 'whole') if k in found]


def read_table(f, group):
    """obs / var / raw/var as a DataFrame. Files written before anndata 0.7 store these as structured arrays, which
    read_elem returns as plain arrays: those go through anndata's own reader (backed, so X stays on disk)."""
    if isinstance(f[group], h5py.Group):
        return ad.io.read_elem(f[group])
    legacy = ad.read_h5ad(f.filename, backed='r')
    table = {'obs': legacy.obs, 'var': legacy.var, 'raw/var': legacy.raw.var if legacy.raw is not None else None}[group]
    return table.copy()


def names(f, group):
    """obs_names or var_names of an h5ad group ('obs', 'var' or 'raw/var'), as text."""
    return pd.Index(read_table(f, group).index.astype(str))


def counts_matrix(f, source):
    """The matrix the step reads, its gene names and its name: X (qc without CellBender); .raw, else X (qc with
    CellBender, outliers); .raw, layers['counts'], else X (cnmf); layers['counts'], .raw, else X (v2 clusters and
    programmes). The matrix is None when the file has none."""
    if source == 'layer_or_raw':
        if 'layers' in f and 'counts' in f['layers']:
            return f['layers/counts'], names(f, 'var'), "layers['counts']"
        source = 'raw'
    if source != 'x' and 'raw' in f and 'X' in f['raw']:
        return f['raw/X'], names(f, 'raw/var'), '.raw.X'
    if source == 'raw_or_layer' and 'layers' in f and 'counts' in f['layers']:
        return f['layers/counts'], names(f, 'var'), "layers['counts']"
    return f.get('X'), names(f, 'var'), 'X'
