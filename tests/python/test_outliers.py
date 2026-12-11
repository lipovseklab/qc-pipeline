"""The outlier rule (bin/core/outliers.py): results per rule, reads first, rules that are off, the ambient label."""
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / 'bin'))
from core import outliers  # noqa: E402


def make(n=200, seed=0):
    """Two clusters of singlets with log-normal reads and genes (within 2 SD), low mito and rRNA."""
    rng = np.random.default_rng(seed)
    z = lambda: np.clip(rng.normal(0, 1, n), -2, 2)        # noqa: E731 - within 2 SD: no chance outliers
    obs = pd.DataFrame({
        'cluster': np.repeat(['0', '1'], n // 2),
        'doublet': 'singlet',
        'reads': np.round(np.exp(np.repeat([8.0, 9.0], n // 2) + 0.2 * z())),
        'genes': np.round(np.exp(np.repeat([6.0, 6.5], n // 2) + 0.1 * z())),
        'pct_mito': rng.uniform(0, 0.5, n),
        'pct_rrna': rng.uniform(0, 1, n),
    }, index=[f'bc{i}' for i in range(n)])
    return obs


def rule(**kw):
    return outliers.Rule(clusters='cluster', doublet='doublet', reads='reads', genes='genes', **kw)


def test_clean_data_all_pass():
    flags, limits = outliers.flag(make(), rule())
    assert flags['qc_pass'].all()
    assert flags['qc_first_fail'].isna().all()
    assert list(limits.index) == ['0', '1'] and (limits['singlets'] == 100).all()
    for r in outliers.RULES:
        assert set(flags[f'qc_{r}']) == {'pass'}


def test_each_rule_fails_its_nucleus_and_first_fail_follows_rule_order():
    obs = make()
    obs.loc['bc0', 'doublet'] = 'doublet'
    obs.loc['bc1', 'reads'] = 1e6            # reads rule and reads cap: reads comes first
    obs.loc['bc2', 'genes'] = 5
    obs.loc['bc3', 'pct_mito'] = 2.0
    obs.loc['bc4', 'pct_rrna'] = 10.0
    flags, _ = outliers.flag(obs, rule())
    assert flags.loc['bc0', 'qc_first_fail'] == 'doublet'
    assert flags.loc['bc1', 'qc_first_fail'] == 'reads' and flags.loc['bc1', 'qc_reads_max'] == 'fail'
    assert flags.loc['bc2', 'qc_first_fail'] == 'genes'
    assert flags.loc['bc3', 'qc_first_fail'] == 'mito'
    assert flags.loc['bc4', 'qc_first_fail'] == 'rrna'
    assert int((~flags['qc_pass']).sum()) == 5


def test_a_doublet_gets_the_other_rules_too():
    obs = make()
    obs.loc['bc0', ['doublet', 'pct_mito']] = ['doublet', 5.0]
    flags, _ = outliers.flag(obs, rule())
    assert flags.loc['bc0', 'qc_doublet'] == 'fail' and flags.loc['bc0', 'qc_mito'] == 'fail'


def test_reads_first_genes_limits_from_nuclei_passing_reads():
    # deep nuclei that fail the reads rule also have many genes: with them in, the genes limit would be wider
    obs = make()
    deep = obs.index[:8]
    obs.loc[deep, 'reads'] = 1e5
    obs.loc[deep, 'genes'] = 3000
    _, limits = outliers.flag(obs, rule(reads_max=0))
    ref = obs.loc[obs.index[8:100], 'genes']
    expected = outliers._limits(np.log1p(ref.to_numpy(float)), 4)
    assert limits.loc['0', 'genes_high'] == pytest.approx(np.expm1(expected[1]))


@pytest.mark.parametrize('transform', ['log1p', 'none'])
def test_mad_zero_values_on_the_limit_pass(transform):
    # MAD 0: both limits sit on the value; a round trip through expm1 used to move them off it
    obs = make()
    obs.loc[obs['cluster'] == '0', ['reads', 'genes']] = [1000.0, 500.0]
    flags, _ = outliers.flag(obs, rule(transform=transform))
    assert set(flags.loc[obs['cluster'] == '0', 'qc_reads']) == {'pass'}
    assert set(flags.loc[obs['cluster'] == '0', 'qc_genes']) == {'pass'}


def test_limits_on_the_raw_scale_with_transform_none():
    obs = make()
    _, limits = outliers.flag(obs, rule(transform='none'))
    g = obs.loc[obs['cluster'] == '0', 'genes'].to_numpy(float)
    med = np.median(g)
    assert limits.loc['0', 'genes_low'] < med < limits.loc['0', 'genes_high']
    with pytest.raises(ValueError):
        outliers.flag(obs, rule(transform='sqrt'))


def test_rules_that_are_off_are_not_tested():
    obs = make()
    flags, limits = outliers.flag(obs, rule(reads_max=0, rrna_max=0))
    assert set(flags['qc_reads_max']) == {'not tested'} and set(flags['qc_rrna']) == {'not tested'}
    no_reads = outliers.Rule(clusters='cluster', doublet='doublet', reads=None, genes='genes')
    flags, limits = outliers.flag(obs.drop(columns='reads'), no_reads)
    assert set(flags['qc_reads']) == {'not tested'} and set(flags['qc_reads_max']) == {'not tested'}
    assert set(flags['qc_genes']) == {'pass'} and limits['reads_low'].isna().all()


def test_small_cluster_mad_rules_not_tested():
    obs = make()
    obs.loc[obs.index[:5], 'cluster'] = 'tiny'
    flags, limits = outliers.flag(obs, rule())
    assert set(flags.loc[obs.index[:5], 'qc_genes']) == {'not tested'}
    assert np.isnan(limits.loc['tiny', 'genes_low'])
    assert flags.loc[obs.index[:5], 'qc_pass'].all()


def test_ambient_label_by_cluster_median_of_passing_nuclei():
    obs = make()
    obs['bg'] = np.where(obs['cluster'] == '0', 0.7, 0.1)
    obs.loc['bc150', 'bg'] = np.nan
    passed = pd.Series(True, index=obs.index)
    label, med = outliers.ambient(obs, 'cluster', 'bg', passed, 0.5)
    assert label[obs['cluster'] == '0'].all() and not label[obs['cluster'] == '1'].dropna().any()
    assert pd.isna(label['bc150'])
    assert med['0'] == pytest.approx(0.7)


def test_script_writes_labels_uns_and_limits(tmp_path):
    import json
    import subprocess

    import anndata as ad
    import scipy.sparse as sp
    obs = make()
    obs.loc['bc3', 'pct_mito'] = 2.0
    obs['bg'] = np.where(obs['cluster'] == '0', 0.7, 0.1)
    a = ad.AnnData(X=sp.csr_matrix((len(obs), 3), dtype=np.float32), obs=obs)
    a.write_h5ad(tmp_path / 'in.h5ad')
    script = Path(__file__).resolve().parents[2] / 'bin' / 'outliers_flag.py'
    r = subprocess.run([sys.executable, str(script), '--adata', str(tmp_path / 'in.h5ad'), '--clusters', 'cluster',
                        '--doublet-column', 'doublet', '--metrics', json.dumps({'reads': 'reads', 'genes': 'genes'}),
                        '--ambient-column', 'bg', '--out', str(tmp_path / 'out.h5ad'),
                        '--limits', str(tmp_path / 'limits.csv')], capture_output=True, text=True)
    assert r.returncode == 0, r.stderr
    out = ad.read_h5ad(tmp_path / 'out.h5ad')
    assert int((~out.obs['qc_pass']).sum()) == 1 and out.obs.loc['bc3', 'qc_first_fail'] == 'mito'
    assert out.obs['qc_ambient'][out.obs['cluster'] == '0'].all()
    assert out.uns['outliers']['passed'] == len(obs) - 1 and out.uns['outliers']['ambient']['clusters'] == ['0']
    limits = pd.read_csv(tmp_path / 'limits.csv', index_col=0)
    assert limits.loc[0, 'fail_mito'] == 1 and limits['pass'].sum() == len(obs) - 1
    # a re-run without an ambient column drops the old label
    r = subprocess.run([sys.executable, str(script), '--adata', str(tmp_path / 'out.h5ad'), '--clusters', 'cluster',
                        '--doublet-column', 'doublet', '--metrics', json.dumps({'reads': 'reads', 'genes': 'genes'}),
                        '--ambient-column', '', '--out', str(tmp_path / 'rerun.h5ad'),
                        '--limits', str(tmp_path / 'limits.csv')], capture_output=True, text=True)
    assert r.returncode == 0, r.stderr
    rerun = ad.read_h5ad(tmp_path / 'rerun.h5ad')
    assert 'qc_ambient' not in rerun.obs and 'ambient' not in rerun.uns['outliers']
