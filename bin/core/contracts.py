"""Stage contracts: what each v2 stage needs in the AnnData it starts from, and one check that lists everything missing.

Any stage can start from an AnnData written elsewhere (`start: clusters`), so each stage checks its input against
its contract before anything runs. Column meanings are in assets/columns.yaml (the column glossary); the names here
must match it (tests/python/test_contracts.py checks this).

| stage starts from | must have | optional (a warning if missing) |
|---|---|---|
| cellbender, qc | raw counts in X; obs: batch, sample, metrics; mito genes (rRNA genes if rrna_max > 0) | replicate |
| doublets | + obs: pct_mito, pct_rrna, QC clusters, unit (if set); obsm: QC map; var: highly_variable_qc | ambient |
| outliers | + obs: doublet calls | ambient |
| clusters | raw counts (layers['counts'], .raw or X); obs: columns the settings name | qc_pass, replicate |
| programmes | + raw counts (layer or .raw); log-normalised X; per scope: clusters, maps, HVGs | qc_pass, replicate |
| communication | log-normalised (natural log) X; obs: each column-labelled scope's labels | qc_pass, replicate |
"""
from __future__ import annotations

from dataclasses import dataclass, field
from typing import Dict, List, Optional

import anndata as ad
import h5py
import numpy as np
import pandas as pd

from core import species as species_mod
from core.h5 import counts_matrix, counts_problems, names, read_table

STAGES = ('cellbender', 'qc', 'doublets', 'outliers', 'clusters', 'programmes', 'communication')
BLANK = ['', 'nan', 'NaN', 'None', '<NA>']   # empty text as plain-string writes store it
# what the programmes and communication stages read in X
LOG_NORM = 'log-normalised counts in X (normalise_total, then natural log1p)'
N_ROWS = 500                                  # nuclei read for the log-normalisation check (dense: keep it small)
SPECIES_STAGES = ('cellbender', 'qc')         # the gene sets are used where the QC metrics are computed
METRICS = ('reads', 'transcripts', 'genes')  # the QC metrics the outlier rules read, by their role


def key(thing: str, scope: Optional[str]) -> str:
    """`<thing>_<scope>`, or `<thing>` for the whole data (no scope)."""
    return f'{thing}_{scope}' if scope else thing


def counts_of(adata) -> tuple:
    """Raw counts and their genes, in the order the `layer_or_raw` contract accepts them: layers['counts'], else
    .raw, else X. Used by bin/clusters.py and bin/topometry.py, so both read the matrix the contract checked."""
    if 'counts' in adata.layers:
        return adata.layers['counts'], adata.var_names
    if adata.raw is not None:
        return adata.raw.X, adata.raw.var_names
    return adata.X, adata.var_names


@dataclass
class Inputs:
    """The names a contract needs, resolved from the settings and the samplesheet."""
    batch: Optional[str] = None
    sample: Optional[str] = None
    replicate: Optional[str] = None
    metrics: Dict[str, str] = field(default_factory=lambda: {'reads': 'mread_count', 'transcripts': 'tscp_count',
                                                             'genes': 'gene_count'})
    doublet_column: str = 'doublet'
    doublet_unit: Optional[str] = None  # obs column the doublets are called within; None = the batch
    qc_clusters: str = 'cluster_qc'
    ambient_column: Optional[str] = 'background_fraction'
    # communication: {scope: [obs columns]}, the columns each scope may take its labels from (the first one present
    # is used). Scopes labelled by a CSV are left out: the stage joins the CSV into obs after this check.
    label_options: Dict[str, List[str]] = field(default_factory=dict)
    # communication: the scopes of label_options that take the whole data's labels: no labels there is a warning (the
    # stage skips such a subset), not a problem
    labels_inherited: List[str] = field(default_factory=list)
    scope: Optional[str] = None        # subset name; None = the whole data
    subsets: List[str] = field(default_factory=list)   # programmes: the subsets that also run (their own columns)
    hvgs_given: bool = False           # programmes: a gene list is set, so no HVG column is needed
    # clusters, programmes: {role: obs column} of the columns the settings name
    settings_obs: Dict[str, str] = field(default_factory=dict)
    species: Optional[dict] = None     # a loaded species file (core.species.load)
    gene_symbols: Optional[str] = None  # var column with gene names, if var_names are IDs
    genes_gtf: Optional[str] = None     # GTF adding chromosome and biotype to the genes
    rrna_max: float = 3.0
    log_max: float = 20.0              # communication: a log-normalised value above this is not on a log scale
    total_spread: float = 0.01         # communication: largest spread (sd / mean) of per-nucleus totals called 'same'


@dataclass
class Result:
    found: List[str] = field(default_factory=list)
    problems: List[str] = field(default_factory=list)
    warnings: List[str] = field(default_factory=list)

    @property
    def ok(self) -> bool:
        return not self.problems

    def lines(self) -> List[str]:
        return (self.found + [f'check: {"passed" if self.ok else "FAILED"}']
                + [f'problem: {x}' for x in self.problems] + [f'warning: {x}' for x in self.warnings])


def needs(stage: str, inp: Inputs) -> dict:
    """What `stage` needs: obs columns (required, optional), obsm keys, where the counts are, and checks to run."""
    if stage not in STAGES:
        raise ValueError(f'unknown stage {stage!r}; stages: {", ".join(STAGES)}')
    # required columns by their role, so a name that was not given is reported as such (not silently dropped).
    # Batch and sample are read by the QC and outlier stages only.
    obs = {'batch': inp.batch, 'sample': inp.sample} if stage in ('cellbender', 'qc', 'doublets', 'outliers') else {}
    optional, obsm, var = [inp.replicate], [], []
    if stage == 'programmes':
        optional.append(inp.batch)    # the cNMF report colours replicates by batch when it has one
    counts, log_norm = 'layer_or_raw', False
    if stage in ('cellbender', 'qc'):
        counts = 'x'
        # the QC report plots all three metrics. The reads metric must come from the input: the counts can't give it.
        obs.update({f'{m} metric': inp.metrics.get(m) for m in METRICS})
    if stage in ('doublets', 'outliers'):
        # the outliers stage always follows the doublets stage, so the doublets check includes the outlier needs.
        # It leaves out the doublet calls: the doublets stage writes them.
        # X, as in the qc stage: the qc stage drops an input .raw, so a saved qc AnnData has its counts in X only
        counts = 'x'
        obs.update({f'{m} metric': inp.metrics.get(m) for m in METRICS})
        obs.update({'mito share': 'pct_mito', 'QC clusters': inp.qc_clusters})
        if stage == 'outliers':
            obs['doublet calls'] = inp.doublet_column
        else:
            var.append('highly_variable_qc')               # the doublet callers use TopOMetry's HVGs
            if inp.doublet_unit:
                obs['doublet unit'] = inp.doublet_unit
        if inp.rrna_max > 0:
            obs['rRNA share'] = 'pct_rrna'
        optional.append(inp.ambient_column)
        obsm.append('X_projection_qc')
    presence_only = []
    if stage in ('clusters', 'programmes', 'communication'):
        optional.append('qc_pass')      # each keeps only the nuclei that pass QC; without the column, every nucleus
    if stage == 'clusters':
        obs.update(inp.settings_obs)
        # the dispersion groups: blanks outside a scope are allowed. clusters.py prepare refuses blanks within each
        # scope (refuse_missing); the launch check needs the column only
        others = {c for role, c in obs.items() if role != 'dispersion groups'}
        presence_only = [c for role, c in obs.items() if role == 'dispersion groups' and c and c not in others]
    if stage == 'programmes':
        # cNMF reads the raw counts; the marker and programme genes and the scores read X (log-normalised)
        log_norm = True
        obs.update(inp.settings_obs)                  # the order and group columns, when set
        # every scope that runs: its clusters, maps and (without a gene list) its HVGs
        for s in [inp.scope, *inp.subsets]:
            obs[f'clusters ({s or "whole data"})'] = key('cluster', s)
            obsm += [key('X_basis', s), key('X_projection', s)]
            if not inp.hvgs_given:
                var.append(key('highly_variable', s))
    if stage == 'communication':
        counts, log_norm = None, True       # the labels: _label_problems, per scope
    sets = ['mito'] + (['rrna'] if inp.rrna_max > 0 else []) if stage in SPECIES_STAGES else []
    return {'obs': [c for c in obs.values() if c], 'unnamed': [role for role, c in obs.items() if not c],
            'presence_only': presence_only, 'optional': [c for c in optional if c], 'obsm': obsm, 'var': var,
            'counts': counts, 'log_normalised': log_norm, 'species_sets': sets}


def blank(col: pd.Series) -> pd.Series:
    """True where a value is missing: NA, or text that plain-string writes store for it (BLANK)."""
    return col.isna() | col.astype(str).str.strip().isin(BLANK)


def refuse_missing(obs: pd.DataFrame, column: str, what: str, scope: str = '') -> None:
    """Stop unless obs has `column` with a value for every nucleus of this scope. Used for the replicate (and the
    clusters_dispersion_groups column): a missing replicate would otherwise become a replicate of its own ('nan' or '')
    or be dropped from the tests, with no message."""
    if column not in obs:
        raise SystemExit(f'no obs column {column!r} ({what})')
    n = int(blank(obs[column]).sum())
    if n:
        raise SystemExit(f'obs column {column!r} ({what}) has {n:,} missing values in scope {scope or "whole data"}: '
                         'give every nucleus a value, or leave those nuclei out of the scope')


def _head_rows(node, n: int) -> np.ndarray:
    """The first n rows of an h5ad matrix as a dense array (sparse read through anndata, so CSR and CSC both work)."""
    if isinstance(node, h5py.Group):
        m = ad.io.sparse_dataset(node)[:n]
        return np.asarray(m.toarray())
    return np.asarray(node[:n])


def log_normalised_problems(values: np.ndarray, where: str = 'X', log_max: float = 20.0,
                            total_spread: float = 0.01) -> tuple[list, list, str]:
    """Is `values` (nuclei by genes) normalise_total + natural log1p? Returns problems, warnings and what was found.

    After normalise_total every nucleus has the same total, so undoing the log (expm1 for the natural log, 2^x - 1 for
    log2, 10^x - 1 for log10) gives the same row sum for every nucleus with the right base only. Only the first N_ROWS
    nuclei of the file are read, so a file joined from differently normalised parts may pass."""
    v = np.asarray(values, dtype=float)
    if v.size == 0:
        return ['X is empty'], [], ''
    if not np.isfinite(v).all():
        return [f'{where} has values that are not finite (NaN or infinite)'], [], ''
    if (v < 0).any():
        return [f'{where} has negative values: it looks scaled or centred. This stage needs {LOG_NORM}'], [], ''
    if not v.any():           # zeros are whole numbers too: without this, an empty X would read as raw counts
        return [f'{where} holds no values in the first {len(v)} nuclei: it looks empty. This stage needs {LOG_NORM}'], \
            [], ''
    if (v == np.round(v)).all():
        return [f'{where} holds whole numbers only: it looks like raw counts. This stage needs {LOG_NORM}'], [], ''
    if v.max() > log_max:
        return [f'{where} has values up to {v.max():.0f}: too large for log-normalised counts. This stage needs '
                f'{LOG_NORM}'], [], ''
    rows = v[v.sum(axis=1) > 0]

    def spread(totals):
        return float(np.std(totals) / np.mean(totals)) if len(totals) and np.mean(totals) > 0 else np.inf
    # which log bases give the same total for every nucleus
    totals = {name: np.power(base, rows).sum(axis=1) - rows.shape[1]
              for name, base in (('natural log', np.e), ('log2', 2), ('log10', 10))}
    fits = [name for name, t in totals.items() if spread(t) < total_spread]
    if fits == ['natural log']:
        total = float(np.median(totals['natural log']))
        return [], [], f'{where}: natural log1p of counts normalised to {total:,.0f} per nucleus'
    if len(fits) > 1 and 'natural log' in fits:   # e.g. the same value in every gene: the base can't be told
        return [], [f'{where}: the totals per nucleus are the same with {", ".join(fits)}, so the log base cannot be '
                    f'confirmed. The pipeline assumes the natural log'], f'{where}: base not confirmed'
    if fits:
        return [f'{where} looks like {fits[0]}(x + 1) counts. The pipeline assumes the natural log: use np.log1p, or '
                f'sc.pp.log1p without base'], [], ''
    # no base gives equal totals: raw counts under log1p undo to whole numbers; anything else may be a gene subset
    stored = np.expm1(rows[rows > 0])                 # non-zero values only: small, and enough to tell
    if np.allclose(stored, np.round(stored), rtol=1e-4, atol=1e-3):
        return [f'{where} looks like log1p of raw counts, not normalised. This stage needs {LOG_NORM}'], [], ''
    note = (f'{where}: cannot confirm natural-log normalisation (the totals per nucleus vary). Fine if X holds a gene '
            f'subset; otherwise check that X is normalise_total, then natural log1p')
    return [], [note], f'{where}: not confirmed'


def check(f: h5py.File, stage: str, inp: Inputs) -> Result:
    """Check an open h5ad file against the contract of `stage`; every problem is listed, none stops the check."""
    r = Result()
    need = needs(stage, inp)
    obs = read_table(f, 'obs')
    obs.index = obs.index.astype(str)
    var_names = names(f, 'var')
    r.found += [f'stage: {stage}', f'scope: {inp.scope or "whole data"}',
                f'nuclei: {len(obs):,}, genes: {len(var_names):,}']
    if len(obs) == 0:
        r.problems.append('the AnnData has no nuclei')
    dup = obs.index[obs.index.duplicated()]
    if len(dup):
        r.problems.append(f'{len(dup):,} barcodes (obs_names) occur more than once, e.g. {list(dup.unique()[:3])}. '
                          f'Make them unique, e.g. obs_names = barcode + "_" + batch')

    # obs columns
    missing = [c for c in need['obs'] if c not in obs.columns]
    if missing:
        have = list(obs.columns)
        r.problems.append(f'obs has no column {", ".join(repr(c) for c in missing)}. '
                          f'Columns present: {have[:30]}{" ..." if len(have) > 30 else ""}')
    for c in need['obs']:
        if c not in obs.columns or c in need['presence_only']:
            continue
        empty = blank(obs[c])
        # clusters may be empty for nuclei outside the run (not qc_pass, or outside the subset)
        partial_ok = c in {key('cluster', s) for s in [inp.scope, *inp.subsets]}
        if empty.all():
            r.problems.append(f"obs['{c}'] is empty for every nucleus")
        elif empty.any() and partial_ok:
            r.warnings.append(f"obs['{c}'] is empty for {int(empty.sum()):,} nuclei; they are left out of this stage")
        elif empty.any():
            r.problems.append(f"obs['{c}'] has {int(empty.sum()):,} empty values")
    r.found.append(f'obs columns needed: {need["obs"] or "none"}')
    if stage == 'communication':
        r.problems += _label_problems(r, obs, inp.label_options, inp.labels_inherited)
    for role in need['unnamed']:
        r.problems.append(f'no column name given for the {role}')
    for c in need['optional']:
        if c not in obs.columns:
            r.warnings.append(_optional_note(c, stage, inp))

    # obsm keys
    obsm = set(f['obsm'].keys()) if 'obsm' in f else set()
    gone = [k for k in need['obsm'] if k not in obsm]
    if gone:
        r.problems.append(f'obsm has no {", ".join(repr(k) for k in gone)}. Keys present: {sorted(obsm)[:20]}')

    # var columns
    var_cols = set(read_table(f, 'var').columns) if need['var'] else set()
    absent = [c for c in need['var'] if c not in var_cols]
    if absent:
        r.problems.append(f'var has no column {", ".join(repr(c) for c in absent)} (written by an earlier stage)')

    # counts
    if need['counts']:
        X, genes, where = counts_matrix(f, need['counts'])
        r.found.append(f'counts read from: {where}')
        if X is None:
            r.problems.append('the AnnData has no count matrix (X is empty, and there is no .raw or layer to read)')
        elif len(obs):
            if where == 'X' and need['log_normalised']:      # X holds the log-normalised values, not the counts
                r.problems.append(f"the {stage} stage reads raw counts from layers['counts'] or .raw, and "
                                  f"{LOG_NORM}: put the raw counts in layers['counts']")
            else:
                r.problems += counts_problems(X, len(obs), where)
            if where == 'X' and not need['log_normalised'] and stage not in ('cellbender', 'qc', 'doublets'):
                r.warnings.append("raw counts read from X; later stages write them to layers['counts']")
    else:
        genes, where = var_names, 'var_names'
    dup = genes[genes.duplicated()]
    if len(dup):
        r.problems.append(f'{len(dup):,} gene names in {where} occur more than once, '
                          f'e.g. {list(dup.unique()[:3])}. Make them unique (adata.var_names_make_unique())')
    if need['log_normalised']:
        if f.get('X') is None:
            r.problems.append(f'X is empty: the {stage} stage needs {LOG_NORM}')
        elif len(obs):
            problems, warnings, what = log_normalised_problems(_head_rows(f['X'], N_ROWS), log_max=inp.log_max,
                                                               total_spread=inp.total_spread)
            r.problems += problems
            r.warnings += warnings
            if what:
                r.found.append(what)

    # species gene sets
    if need['species_sets'] and inp.species is None:
        r.problems.append(f'no species given: the {stage} stage needs its gene sets (mitochondrial, rRNA)')
    elif need['species_sets']:
        var = read_table(f, 'var')
        var.index = var.index.astype(str)
        r.problems += _species_problems(r, var, need['species_sets'], inp)
    return r


def _species_problems(r: Result, var: pd.DataFrame, required: List[str], inp: Inputs) -> List[str]:
    """Count the species gene sets in the data; a required set with no gene is a problem, another one a warning."""
    problems = []
    symbols = None                    # gene names, when var_names are IDs
    if inp.gene_symbols and inp.gene_symbols not in var.columns:
        problems.append(f'var has no column {inp.gene_symbols!r} (gene_symbols). '
                        f'Columns present: {list(var.columns)[:20]}')
    elif inp.gene_symbols:
        symbols = var[inp.gene_symbols].astype(str)
    if inp.genes_gtf:
        try:
            var = species_mod.annotate(var, species_mod.read_gtf_genes(inp.genes_gtf), names=symbols)
            r.found.append(f'genes placed by the GTF: {int(var["chromosome"].notna().sum()):,}')
        except (OSError, ValueError, EOFError) as e:
            problems.append(f'genes_gtf {inp.genes_gtf}: cannot read its gene records ({e})')
    if problems:          # the gene sets would be counted on the wrong names: report only what to fix
        return problems
    rep = species_mod.report(var, inp.species, names=symbols)
    for name, info in rep.items():
        r.found.append(f'{name} genes ({inp.species["name"]}): {info["n"]}'
                       + (f', e.g. {", ".join(info["examples"])}' if info['n'] else ''))
    problems = [_empty_set_note(name, inp) for name in required if name in rep and rep[name]['n'] == 0]
    problems += [f'the {inp.species["name"]} species file has no {name} gene set: add one, or set '
                 f'outliers_rrna_max to 0 to skip the rRNA rule' for name in required if name not in rep]
    for name in sorted(set(rep) - set(required)):
        if rep[name]['n'] == 0:
            r.warnings.append(f'no {name} genes found: pct_{name} will be 0 for every nucleus')
    return problems


def _label_problems(r: Result, obs: pd.DataFrame, options: Dict[str, List[str]], inherited: List[str]) -> List[str]:
    """Each scope's labels: the first of its columns that is present, and not empty for every nucleus. For a subset
    that takes the whole data's labels, none is a warning: the stage skips that subset."""
    problems = []
    for scope, columns in options.items():
        col = next((c for c in columns if c in obs.columns), None)
        out = problems if scope not in inherited else r.warnings
        if col is None:
            out.append(f'{scope}: obs has no labels column {" or ".join(repr(c) for c in columns)}'
                         + (' (this subset is skipped)' if scope in inherited else ''))
        elif blank(obs[col]).all():
            out.append(f"{scope}: obs['{col}'] (labels) is empty for every nucleus"
                         + (' (this subset is skipped)' if scope in inherited else ''))
        else:
            r.found.append(f'{scope}: labels from obs[{col!r}], {int((~blank(obs[col])).sum()):,} nuclei labelled')
    return problems


def _optional_note(column: str, stage: str, inp: Inputs) -> str:
    if column == 'qc_pass':
        return 'obs has no qc_pass column: every nucleus is used'
    if column == inp.ambient_column:
        return f'obs has no {column!r} column: no ambient RNA flag (run CellBender, or set outliers_ambient_column)'
    if column == inp.replicate:
        return f'obs has no replicate column {column!r}: no per-replicate tests'
    if column == inp.batch:
        return f'obs has no batch column {column!r}: the report does not colour replicates by batch'
    return f'obs has no {column!r} column'


def _empty_set_note(name: str, inp: Inputs) -> str:
    what = {'mito': 'mitochondrial', 'rrna': 'nuclear rRNA'}[name]
    msg = (f'no {what} genes found with the {inp.species["name"]} species file, so pct_{name} would be 0 for every '
           f'nucleus. Are the gene names symbols, not IDs (give the var column with the symbols in the samplesheet\'s '
           f'gene_symbols column)? '
           f'Is the species right? A GTF (genes_gtf) finds them by chromosome and biotype')
    if name == 'rrna':
        msg += '. If the reference has no rRNA genes, set outliers_rrna_max to 0 to skip the rRNA rule'
    return msg
