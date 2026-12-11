"""Species files (assets/species/<name>.yaml): gene sets for the QC metrics, the damage panel and the resources.

Gene names are matched case-insensitively, so one rule works for mouse (Title case), human and chicken (upper case).
"""
from __future__ import annotations

import gzip
import re
from pathlib import Path
from typing import Dict, Optional, Union

import numpy as np
import pandas as pd
import yaml

ROOT = Path(__file__).resolve().parents[2]
SPECIES_DIR = ROOT / 'assets' / 'species'
RULES = {'prefix', 'names', 'chromosome', 'biotype'}
SETS = ('mito', 'rrna', 'ribo', 'hemo')
REQUIRED = ('mito',)          # every run needs it; rrna only with an rRNA cap (bin/core/contracts.py)


def load(species: Union[str, Path]) -> dict:
    """A species by name (assets/species/<name>.yaml) or a path to a species file. Stops with what is wrong."""
    path = Path(species)
    if not path.suffix:
        path = SPECIES_DIR / f'{species}.yaml'
    if not path.exists():
        known = sorted(p.stem for p in SPECIES_DIR.glob('*.yaml'))
        raise ValueError(f'species {species!r}: no file {path}. Known species: {", ".join(known)}')
    with open(path) as f:
        try:
            spec = yaml.safe_load(f)
        except yaml.YAMLError as e:
            raise ValueError(f'{path}: not valid YAML ({e})') from e
    if not isinstance(spec, dict):
        raise ValueError(f'{path}: expected a mapping with name and gene_sets')
    problems = [f'no {k}' for k in ('name', 'gene_sets') if k not in spec]
    sets = spec.get('gene_sets') or {}
    if not isinstance(sets, dict):
        raise ValueError(f'{path}: gene_sets must be a mapping of set name to rules')
    problems += [f'no gene set {k} (the QC metrics need it)' for k in REQUIRED if 'gene_sets' in spec and k not in sets]
    for name, rules in sets.items():
        if not isinstance(rules, dict) or not rules:
            problems.append(f'gene set {name}: no rules (use {sorted(RULES)})')
            continue
        bad = set(rules) - RULES
        if bad:
            problems.append(f'gene set {name}: unknown rules {sorted(bad)} (use {sorted(RULES)})')
        if 'names' in rules and not isinstance(rules['names'], str):
            problems.append(f'gene set {name}: names must be one regular expression, e.g. \'^(A|B)$\'')
        elif 'names' in rules:
            try:
                re.compile(rules['names'])
            except re.error as e:
                problems.append(f'gene set {name}: names is not a valid regular expression ({e})')
    if problems:
        raise ValueError(f'{path}: ' + '; '.join(problems))
    return spec


def _as_list(v) -> list:
    return list(v) if isinstance(v, (list, tuple)) else [v]


def gene_set(var: pd.DataFrame, rules: dict, names: Optional[pd.Index] = None) -> np.ndarray:
    """Boolean mask over var: genes matching any rule. Names come from `names` (default var.index)."""
    names = pd.Index(var.index if names is None else names).astype(str)
    lower = names.str.lower()
    hit = np.zeros(len(names), dtype=bool)
    if 'prefix' in rules:
        for p in _as_list(rules['prefix']):
            hit |= np.asarray(lower.str.startswith(str(p).lower()))
    if 'names' in rules:
        hit |= np.asarray(names.str.fullmatch(rules['names'], case=False))
    for rule, column in (('chromosome', 'chromosome'), ('biotype', 'biotype')):
        if rule in rules and column in var.columns:
            wanted = {str(v).lower() for v in _as_list(rules[rule])}
            hit |= np.asarray(var[column].astype(str).str.lower().isin(wanted))
    return hit


def gene_sets(var: pd.DataFrame, spec: dict, names: Optional[pd.Index] = None) -> Dict[str, np.ndarray]:
    """Every gene set of a species as boolean masks over var."""
    return {name: gene_set(var, rules, names) for name, rules in spec['gene_sets'].items()}


def damage_panel(var_names: pd.Index, spec: dict) -> Dict[str, str]:
    """The damage-panel genes present in the data, under the data's own spelling, with their reason."""
    by_lower = {str(g).lower(): str(g) for g in var_names}
    return {by_lower[g.lower()]: why for g, why in (spec.get('damage_panel') or {}).items() if g.lower() in by_lower}


def read_gtf_genes(path: Union[str, Path]) -> pd.DataFrame:
    """Gene records of a GTF (plain or .gz): index gene_name (gene_id where there is no name), columns gene_id,
    chromosome, biotype. Every record is kept: several gene IDs can share a name (e.g. repeated rRNA genes)."""
    opener = gzip.open if str(path).endswith('.gz') else open
    rows = []
    attr = re.compile(r'(\w+) "([^"]*)"')
    with opener(path, 'rt') as f:
        for line in f:
            if line.startswith('#'):
                continue
            parts = line.rstrip('\n').split('\t')
            if len(parts) < 9 or parts[2] != 'gene':
                continue
            a = dict(attr.findall(parts[8]))
            gid = a.get('gene_id')
            rows.append({'gene_name': a.get('gene_name') or gid, 'gene_id': gid, 'chromosome': parts[0],
                         'biotype': a.get('gene_biotype') or a.get('gene_type')})
    if not rows:
        raise ValueError(f'{path}: no gene records (column 3 = "gene")')
    return pd.DataFrame(rows).set_index('gene_name')


def annotate(var: pd.DataFrame, gtf: pd.DataFrame, names: Optional[pd.Series] = None) -> pd.DataFrame:
    """var with chromosome and biotype from the GTF. Matched by gene ID first (var.index, then a gene_ids column),
    because IDs are unique and names are not; then by gene name (`names`, e.g. a symbols column, then var.index).
    Existing columns are kept where the GTF has no value."""
    out = var.copy()
    by_name = gtf[~gtf.index.duplicated()]          # a shared name takes its first record
    by_id = gtf.reset_index().drop_duplicates('gene_id').set_index('gene_id')
    # one GTF record per gene, chosen before any field is read: by ID, else by name, so a gene whose ID is in the GTF
    # never takes a field from another gene that shares its name
    index = pd.Series(out.index, index=out.index)
    by_symbol = pd.Series(np.asarray(names), index=out.index) if names is not None else index
    record = index.where(index.isin(by_id.index))
    if 'gene_ids' in out.columns:
        record = record.fillna(out['gene_ids'].where(out['gene_ids'].isin(by_id.index)))
    record = record.fillna(by_symbol.map(by_name['gene_id'])).fillna(index.map(by_name['gene_id']))
    for col in ('chromosome', 'biotype'):
        val = record.map(by_id[col])
        if col in out.columns:
            val = val.fillna(out[col])
        out[col] = val.astype(object)
    return out


def report(var: pd.DataFrame, spec: dict, names: Optional[pd.Index] = None, n_show: int = 5) -> Dict[str, dict]:
    """Per gene set: how many genes matched and a few of them, for the contract message and the logs."""
    out = {}
    names = pd.Index(var.index if names is None else names).astype(str)
    for name, mask in gene_sets(var, spec, names).items():
        hits = list(names[mask])
        out[name] = {'n': len(hits), 'examples': hits[:n_show]}
    return out
