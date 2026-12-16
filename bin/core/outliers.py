"""The outlier rule of the outliers stage: labels, not filters.

Every nucleus gets one result per rule, in this order:
  doublet    the doublet call is 'doublet'
  reads      reads outside the cluster's median ± nmads MADs (on log1p reads, or raw with transform 'none')
  genes      genes outside the cluster's median ± nmads MADs; the limits come from the singlets that pass the reads
             rule and the reads cap ("reads first": deep clusters would otherwise get wide gene limits)
  reads_max  more than reads_max reads (0 = rule off)
  mito       mitochondrial share above mito_max (%)
  rrna       nuclear rRNA share above rrna_max (%; 0 = rule off)
A result is 'pass', 'fail' or 'not tested'. 'not tested' means one of:
- the rule is off;
- the run has no reads column (reads and reads_max only; the genes rule then uses all singlets);
- the cluster has fewer than min_nuclei singlets for a median and MAD (for genes: singlets that pass the reads rule
  and the reads cap).
The limits of each cluster come from its singlets. They apply to every nucleus of the cluster, so a doublet also gets
the results of the other rules. qc_pass is True when no rule failed. qc_first_fail names the first rule that failed.

The ambient RNA flag is separate and removes no nucleus. It flags a whole QC cluster when the median ambient estimate
(CellBender's background fraction) of its passing nuclei is above ambient_max.
"""
from __future__ import annotations

from dataclasses import dataclass
from typing import Optional

import numpy as np
import pandas as pd
from scipy.stats import median_abs_deviation

RULES = ('doublet', 'reads', 'genes', 'reads_max', 'mito', 'rrna')
RESULTS = ('pass', 'fail', 'not tested')


@dataclass
class Rule:
    """The settings of the rule (outliers_* in the settings table)."""
    clusters: str                   # obs column with the QC clusters
    doublet: str                    # obs column with the doublet calls ('singlet' / 'doublet')
    reads: Optional[str]            # obs column with reads per nucleus; None = no reads rules
    genes: str                      # obs column with genes per nucleus
    nmads: float = 4
    transform: str = 'log1p'        # 'log1p' or 'none'
    reads_max: float = 75000        # 0 = no cap
    mito_max: float = 1.0
    rrna_max: float = 3.0           # 0 = no rRNA rule
    mito: str = 'pct_mito'
    rrna: str = 'pct_rrna'
    min_nuclei: int = 10            # fewer singlets than this in a cluster: its MAD rules are not tested


def _scale(values: np.ndarray, transform: str) -> np.ndarray:
    """`values` on the scale of the rule: log1p, or raw with transform 'none'."""
    return np.log1p(values) if transform == 'log1p' else values


def _raw(x: float, transform: str) -> float:
    """A limit on the scale of the rule, back on the raw scale (for the limits table only)."""
    return float(np.expm1(x)) if transform == 'log1p' else float(x)


def _limits(v: np.ndarray, nmads: float) -> tuple[float, float]:
    """Median ± nmads MADs of `v`, on the scale of `v`.
    The test compares values and limits on this scale: a round trip to raw can move a limit off a value that sits
    on it (MAD 0)."""
    med, mad = float(np.median(v)), float(median_abs_deviation(v))
    return med - nmads * mad, med + nmads * mad


def flag(obs: pd.DataFrame, rule: Rule) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Results of every rule for every nucleus, and the limits per cluster.

    Returns (flags, limits).
    - flags: one categorical column per rule (qc_<rule>: pass / fail / not tested), then qc_pass (bool) and
      qc_first_fail (the first failing rule; NA if none).
    - limits: one row per cluster. It holds the number of singlets and the low and high limits of the reads and
      genes rules (raw scale; NaN = not tested)."""
    if rule.transform not in ('log1p', 'none'):
        raise ValueError(f"transform must be 'log1p' or 'none', not {rule.transform!r}")
    res = pd.DataFrame('not tested', index=obs.index, columns=list(RULES), dtype=object)
    single = (obs[rule.doublet].astype(str) != 'doublet').to_numpy()
    res['doublet'] = np.where(single, 'pass', 'fail')

    # per-cluster MAD rules: limits from the singlets, applied to every nucleus of the cluster
    lab = obs[rule.clusters].astype(str).to_numpy()
    rows = {}
    for c in pd.unique(lab):
        in_c = lab == c
        ref = in_c & single
        row = {'singlets': int(ref.sum()), 'reads_low': np.nan, 'reads_high': np.nan,
               'genes_low': np.nan, 'genes_high': np.nan}
        if rule.reads is not None and ref.sum() >= rule.min_nuclei:
            reads = obs[rule.reads].to_numpy(float)
            t = _scale(reads, rule.transform)
            lo, hi = _limits(t[ref], rule.nmads)
            row.update(reads_low=_raw(lo, rule.transform), reads_high=_raw(hi, rule.transform))
            res.loc[in_c, 'reads'] = np.where((t[in_c] < lo) | (t[in_c] > hi), 'fail', 'pass')
            # reads first: the genes limits come from the singlets that pass the reads rule, cap included
            ref = ref & (res['reads'].to_numpy() == 'pass')
            if rule.reads_max > 0:
                ref = ref & (reads <= rule.reads_max)
        if ref.sum() >= rule.min_nuclei:
            t = _scale(obs[rule.genes].to_numpy(float), rule.transform)
            lo, hi = _limits(t[ref], rule.nmads)
            row.update(genes_low=_raw(lo, rule.transform), genes_high=_raw(hi, rule.transform))
            res.loc[in_c, 'genes'] = np.where((t[in_c] < lo) | (t[in_c] > hi), 'fail', 'pass')
        rows[c] = row

    # hard caps, for every nucleus
    if rule.reads is not None and rule.reads_max > 0:
        res['reads_max'] = np.where(obs[rule.reads].to_numpy(float) > rule.reads_max, 'fail', 'pass')
    res['mito'] = np.where(obs[rule.mito].to_numpy(float) > rule.mito_max, 'fail', 'pass')
    if rule.rrna_max > 0:
        res['rrna'] = np.where(obs[rule.rrna].to_numpy(float) > rule.rrna_max, 'fail', 'pass')

    failed = res.to_numpy() == 'fail'
    first = np.where(failed.any(1), failed.argmax(1), -1)
    flags = pd.DataFrame({f'qc_{r}': pd.Categorical(res[r], categories=list(RESULTS)) for r in RULES},
                         index=obs.index)
    flags['qc_pass'] = ~failed.any(1)
    flags['qc_first_fail'] = pd.Categorical([RULES[i] if i >= 0 else None for i in first], categories=list(RULES))
    limits = pd.DataFrame.from_dict(rows, orient='index').rename_axis('cluster')
    return flags, limits


def ambient(obs: pd.DataFrame, clusters: str, column: str, passed: pd.Series, ambient_max: float) -> tuple:
    """The ambient RNA flag: every nucleus of a cluster whose passing nuclei have a median `column` above ambient_max.

    Returns (label per nucleus: True / False, NA where `column` is missing; median per cluster)."""
    lab = obs[clusters].astype(str)
    passed = passed.reindex(obs.index).fillna(False).astype(bool)
    med = obs.loc[passed, column].groupby(lab[passed]).median()
    label = pd.array(lab.map(med > ambient_max).fillna(False).to_numpy(bool), dtype='boolean')
    label[obs[column].isna().to_numpy()] = pd.NA
    return pd.Series(label, index=obs.index), med
