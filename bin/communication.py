#!/usr/bin/env python3
"""Communication stage: LIANA+ ligand-receptor analysis between labelled groups of one scope (the whole data, or a
subset), one run per replicate.

  prepare  the scope's nuclei and their labels (an obs column, or a CSV joined in by barcode or by cluster); the
           replicates and the groups each one tests (groups with at least --min-nuclei nuclei in that replicate).
           Writes scope.h5ad (the scope's AnnData with the label column) and replicates.txt (one replicate a
           line: a unique file-safe name, a tab, the replicate).
  run      LIANA+ rank_aggregate on one replicate's tested groups: liana_<replicate>.csv.gz.
  finish   every replicate's results together: the resource's labels, the edge rule, caveats, ranks within each
           sender-receiver pairing, and agreement between replicates ("edge in n of N", N = the replicates that
           tested both groups, within the same --compare-within value). Writes the AnnData (uns record), long tables
           (CSV.gz, a subset column in each) and an Excel workbook with one tab per sender group.

Why one run per replicate: specificity ranks compare each group with the other groups of the same run, and a run on
pooled replicates mixes conditions whenever the replicate is also the condition (e.g. one pool per age). Each
replicate's results stand on their own; agreement is a label, never a filter.

LIANA+: Dimitrov D et al. (2024). LIANA+ provides an all-in-one framework for cell-cell communication inference. Nat
Cell Biol 26, 1613-1622. doi:10.1038/s41556-024-01469-w
"""
import argparse
import json
import logging
import re
import sys
from importlib.metadata import PackageNotFoundError, version
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd

from core.contracts import blank, key, refuse_missing
from core.log import setup_logging
from core.plain_strings import plain_strings, write_plain
from core.subsets import passed_qc, qc_pass

log = logging.getLogger('communication')

ALL = 'all'                 # the replicate name when there is no replicate column (one run)
RANK_CUTOFF = 0.01          # edges: 'rank' rule
CONTACT = 'Cell-Cell Contact'   # the resource's contact type (CellChatDB's name)
KEY = ['source', 'target', 'ligand_complex', 'receptor_complex']
# how the stage's CSVs are read back: names as text (labels such as cluster numbers would otherwise come back as
# numbers) and only empty cells as missing (a replicate or group called 'NA' or 'null' keeps its name)
NAMES = {'replicate': str, 'source': str, 'target': str, 'group': str, 'type': str}
READ = {'dtype': NAMES, 'keep_default_na': False, 'na_values': ['']}
# where compare_within is set, for the messages
WHERE_SET = "the subset's compare_within, else communication_compare_within"
# the first columns of interactions.csv.gz (after subset, replicate and compare_within), and the columns of
# replicates.csv.gz after replicate (and compare_within): finish writes them in this order
INTERACTION_FIRST = ('source', 'target', 'ligand', 'receptor', 'edge', 'rank_in_pairing', 'global_rank',
                     'specificity_rank', 'magnitude_rank', 'edge_in', 'top_n_in', 'tested_in', 'replication', 'caveat',
                     'caveat_detail', 'relation', 'uptake')
REPLICATE_COLUMNS = ('edge_rule', 'edge_cutoff', 'tied_at_cutoff', 'interactions', 'edges', 'groups_tested')
# columns of the stage's tables, which compare_within may not name (finish adds it as a column of its own)
RESERVED = ('subset', 'replicate', 'group', 'ligand_subunit', 'receptor_subunit') + INTERACTION_FIRST + \
    REPLICATE_COLUMNS
RELATIONS = ('contact', 'near', 'distant', 'unsure')


def complex_key(ligand, receptor) -> str:
    """One name per pair whatever the subunit order: 'Itga1_Itgb1' and 'Itgb1_Itga1' are the same complex."""
    sort = lambda x: '_'.join(sorted(str(x).split('_')))   # noqa: E731
    return f'{sort(ligand)}|{sort(receptor)}'


def installed(package: str) -> str:
    """The version of an installed package, for the record ('not installed' outside the stage's image)."""
    try:
        return version(package)
    except PackageNotFoundError:
        return 'not installed'


# ---- prepare ---------------------------------------------------------------------------------------------------
def scope_mask(obs: pd.DataFrame, scope: str, where: dict) -> np.ndarray:
    """The scope's nuclei: those with a cluster label of the scope when the column is there (an AnnData written by
    the clusters or programmes stage), else, for a subset, those its rule selects (the clusters stage's rule,
    core.subsets.select: numbers compared as numbers); else every nucleus."""
    from core.subsets import select
    clusters = key('cluster', scope)
    if clusters in obs.columns:
        return (~blank(obs[clusters])).to_numpy()
    if scope and where:
        missing = [col for col in where if col not in obs.columns]
        if missing:
            raise SystemExit(f'subset {scope}: obs has no column {missing[0]!r} (its rule) and no {clusters!r}')
        return select(obs, {c: v if isinstance(v, list) else [v] for c, v in where.items()})
    return np.ones(len(obs), dtype=bool)


def read_labels_csv(path: Path, obs: pd.DataFrame, clusters: str, inherited: bool = False) -> pd.Series:
    """Labels from a CSV: columns barcode,label (matched to obs_names) or cluster,label (matched to `clusters`).
    inherited: a subset that takes the whole data's CSV. It holds only some of the whole data's nuclei and clusters,
    so clusters it does not have are fine, and no match at all gives no labels (the subset is then skipped).
    Otherwise every cluster of the CSV must be in obs, and at least one barcode or cluster must match."""
    table = pd.read_csv(path, sep=None, engine='python', dtype=str, keep_default_na=False)
    table.columns = [c.strip().lower() for c in table.columns]
    if 'label' not in table.columns or not {'barcode', 'cluster'} & set(table.columns):
        raise SystemExit(f'{path.name}: needs a label column and a barcode or cluster column; '
                         f'found {list(table.columns)}')
    by = 'barcode' if 'barcode' in table.columns else 'cluster'
    table = table[~blank(table['label'])]
    dup = table[by][table[by].duplicated()]
    if len(dup):
        raise SystemExit(f'{path.name}: {len(dup)} {by} values have more than one row, e.g. {list(dup.unique()[:3])}')
    mapping = table.set_index(by)['label']
    if by == 'barcode':
        labels = mapping.reindex(obs.index.astype(str))
        matched = int(labels.notna().sum())
        if not matched and not inherited:
            raise SystemExit(f'{path.name}: no barcode matches the AnnData (e.g. {list(mapping.index[:3])} vs '
                             f'{list(obs.index[:3])})')
    else:
        if clusters not in obs.columns:
            raise SystemExit(f'{path.name} labels clusters, but obs has no {clusters!r} column')
        found = set(obs[clusters].astype(str))
        unknown = sorted(set(mapping.index) - found)
        if unknown and not inherited:
            raise SystemExit(f'{path.name}: clusters not in {clusters!r}: {unknown[:10]}')
        if not set(mapping.index) & found and not inherited:
            raise SystemExit(f'{path.name}: no cluster matches {clusters!r} (e.g. {list(mapping.index[:3])})')
        labels = obs[clusters].astype(str).map(mapping)
    return pd.Series(labels.to_numpy(), index=obs.index, dtype=object)


def whole_data_clusters(obs: pd.DataFrame, path) -> pd.DataFrame:
    """obs with the whole data's clusters ('cluster', from the whole data's AnnData at `path`, by barcode), for a
    subset that takes the whole data's cluster,label CSV: a subset's own AnnData has only cluster_<subset>."""
    whole = ad.read_h5ad(path, backed='r')
    try:
        if 'cluster' not in whole.obs.columns:
            raise SystemExit(f'{Path(path).name}: the whole data\'s AnnData has no cluster column')
        clusters = whole.obs['cluster'].astype(object)
    finally:
        whole.file.close()
    joined = clusters.reindex(obs.index)
    log.info(f'whole-data clusters joined by barcode: {int(joined.notna().sum()):,} of {len(obs):,} nuclei')
    return obs.assign(cluster=joined.where(~blank(joined)).astype(object))


def find_labels(obs: pd.DataFrame, args) -> tuple:
    """(labels per nucleus, where they came from). A column, or `<column>_<scope>` first for a subset that takes the
    whole data's labels. A cluster,label CSV of the whole data matches its clusters (joined from --whole-data when the
    subset's AnnData does not have them)."""
    if args.labels_csv:
        inherited = bool(args.scope) and not args.own_labels
        if inherited and 'cluster' not in obs.columns and getattr(args, 'whole_data', ''):
            obs = whole_data_clusters(obs, args.whole_data)
        clusters = key('cluster', '' if inherited else args.scope)
        labels = read_labels_csv(Path(args.labels_csv), obs, clusters, inherited=inherited)
        return labels, f'CSV {Path(args.labels_csv).name}'
    tried = ([key(args.labels_column, args.scope)] if args.scope and not args.own_labels else []) + [args.labels_column]
    for col in tried:
        if col in obs.columns:
            return obs[col].astype(object), f'obs column {col}'
    raise SystemExit(f'obs has no labels column {" or ".join(repr(c) for c in tried)}')


def nothing_to_run(args, why: str):
    """Stop the scope. A subset that takes the whole data's labels may have too few labelled nuclei: it is skipped
    with a warning (no replicate to run); for labels given for this scope, it is an error."""
    if args.scope and not args.own_labels:
        log.warning(f'subset {args.scope}: {why}. No communication results for this subset')
        Path('scope.h5ad').touch()
        Path('group_sizes.csv').write_text('group,replicate,n_nuclei,tested\n')
        Path('replicates.txt').write_text('')
        return
    raise SystemExit(why)


def file_names(replicates) -> dict:
    """{replicate: a unique name for its run file}: letters, digits, _ . - kept, anything else becomes _ ('P0 a' and
    'P0/a' would both be 'P0_a': the second one is 'P0_a_2')."""
    names, used = {}, set()
    for r in replicates:
        base = re.sub(r'[^A-Za-z0-9_.-]', '_', str(r)) or 'replicate'
        name, i = base, 2
        while name in used:
            name, i = f'{base}_{i}', i + 1
        used.add(name)
        names[r] = name
    return names


def cmd_prepare(args):
    adata = ad.read_h5ad(args.adata)
    plain_strings(adata)
    where = json.loads(args.where) if args.where else {}
    adata = adata[scope_mask(adata.obs, args.scope, where)].copy()
    labels, source = find_labels(adata.obs, args)
    labels = labels.where(~blank(labels))
    # labels on nuclei that failed QC (an AnnData from outside the pipeline, or a barcode CSV): left out
    ok, qc = passed_qc(adata.obs, labels.notna().to_numpy(), 'labels')
    labels = labels.where(ok)
    column = key('label', args.scope) if args.labels_csv else None
    if column:
        if column in adata.obs.columns:
            log.warning(f'obs[{column!r}] is replaced by the labels from {source}')
        adata.obs[column] = pd.Categorical(labels)
    column = column or source.removeprefix('obs column ')
    n_labelled = int(labels.notna().sum())
    if not n_labelled:
        return nothing_to_run(args, f'no nucleus of the scope has a label ({source})')
    replicate = args.replicate if args.replicate and args.replicate in adata.obs.columns else ''
    if args.replicate and not replicate:
        log.warning(f'obs has no replicate column {args.replicate!r}: one LIANA run on every labelled nucleus')
    labelled = labels.notna().to_numpy()
    if replicate:                 # a labelled nucleus without a replicate would make a replicate 'nan' of its own
        refuse_missing(adata.obs[labelled], replicate, 'the replicate', args.scope)
    reps = adata.obs[replicate].astype(str) if replicate else pd.Series(ALL, index=adata.obs_names)
    sizes = pd.crosstab(labels[labelled].astype(str), reps[labelled])
    tested = sizes >= args.min_nuclei
    runs = [r for r in sizes.columns if tested[r].sum() >= 2]
    for r in sizes.columns:
        if r not in runs:
            log.warning(f'replicate {r}: fewer than 2 groups with {args.min_nuclei} nuclei: no LIANA run')
    if not runs:
        return nothing_to_run(args, f'no replicate has 2 groups with at least {args.min_nuclei} nuclei '
                                    '(communication_min_nuclei)')
    if args.compare_within:
        if args.compare_within in RESERVED or args.compare_within == replicate:
            raise SystemExit(f'compare_within {args.compare_within!r} ({WHERE_SET}): not the replicate column or one '
                             f'of the tables\' own columns ({", ".join(RESERVED)})')
        if args.compare_within not in adata.obs.columns:
            raise SystemExit(f'compare_within ({WHERE_SET}): obs has no column {args.compare_within!r}')
        # only labelled nuclei go into the runs (as in run and finish): each needs a value, one per replicate
        refuse_missing(adata.obs[labelled], args.compare_within, f'compare_within: {WHERE_SET}', args.scope)
        per_rep = adata.obs[args.compare_within][labelled].astype(str).groupby(reps.to_numpy()[labelled]).nunique()
        mixed = list(per_rep.index[per_rep > 1])
        if mixed:
            raise SystemExit(f'compare_within {args.compare_within!r} ({WHERE_SET}) has more than one value within '
                             f'replicate(s) {mixed[:5]}: replicates can only be compared within one value')
    adata.uns['communication_prepare'] = {'labels_column': column, 'labels_source': source, 'replicate': replicate,
                                          'n_labelled': n_labelled, 'qc': qc}
    write_plain(adata, 'scope.h5ad')
    long = sizes.stack().rename('n_nuclei').reset_index()
    long.columns = ['group', 'replicate', 'n_nuclei']
    long['tested'] = long['n_nuclei'] >= args.min_nuclei
    long.to_csv('group_sizes.csv', index=False)
    Path('replicates.txt').write_text(''.join(f'{name}\t{r}\n' for r, name in file_names(runs).items()))
    log.info(f'{n_labelled:,} labelled nuclei ({source}); {len(sizes.index)} groups; runs: {", ".join(runs)}')


# ---- run -------------------------------------------------------------------------------------------------------
def databases(res: pd.DataFrame) -> list:
    """The databases a resource names, for the report's References: the values of its 'in' column ('; ' between
    names), 'OmniPath' when a 'location source' column is filled, and 'HCOP' when an 'orthologs' column is.
    A resource without these columns names none."""
    names = set()
    if 'in' in res.columns:
        names |= {n.strip() for v in res['in'][~blank(res['in'])] for n in str(v).split(';') if n.strip()}
    for column, name in (('location source', 'OmniPath'), ('orthologs', 'HCOP')):
        if column in res.columns and (~blank(res[column])).any():
            names.add(name)
    return sorted(names)


def read_resource(path) -> pd.DataFrame:
    res = pd.read_csv(path, low_memory=False, dtype=str, keep_default_na=False)
    res.columns = [c.strip() for c in res.columns]
    missing = {'ligand', 'receptor'} - set(res.columns)
    if missing:
        raise SystemExit(f'{Path(path).name}: the resource needs columns ligand and receptor '
                         f'(missing: {sorted(missing)})')
    res = res[~blank(res['ligand']) & ~blank(res['receptor'])].replace('', np.nan)
    if res.empty:
        raise SystemExit(f'{Path(path).name}: no ligand-receptor pairs')
    return res


def cmd_run(args):
    import liana as li
    adata = ad.read_h5ad(args.adata)
    prep = adata.uns['communication_prepare']
    labels = adata.obs[prep['labels_column']].astype(object).where(~blank(adata.obs[prep['labels_column']]))
    keep = labels.notna().to_numpy()
    keep &= qc_pass(adata.obs, warn=False)      # labels on nuclei that failed QC are left out (prepare warned)
    if prep['replicate']:
        keep &= (adata.obs[prep['replicate']].astype(str) == args.replicate).to_numpy()
    sizes = labels[keep].astype(str).value_counts()
    groups = sorted(sizes.index[sizes >= args.min_nuclei])
    keep &= labels.astype(str).isin(groups).to_numpy()
    sub = adata[keep].copy()
    sub.obs['_group'] = pd.Categorical(labels[keep].astype(str), categories=groups)
    if args.gene_symbols:
        if args.gene_symbols not in sub.var.columns:
            raise SystemExit(f'var has no column {args.gene_symbols!r} (gene_symbols)')
        sub.var_names = sub.var[args.gene_symbols].astype(str).to_numpy()
        sub.var_names_make_unique()
    res = read_resource(args.resource)
    found = set(sub.var_names)
    genes = {g for pair in res[['ligand', 'receptor']].itertuples(index=False) for x in pair for g in x.split('_')}
    if not genes & found:
        raise SystemExit(f'none of the resource\'s {len(genes):,} genes is in the data '
                         f'(e.g. data {list(sub.var_names[:3])}, resource {sorted(genes)[:3]}): '
                         f'is the species right, and are '
                         f'var_names gene symbols?')
    log.info(f'replicate {args.replicate}: {sub.n_obs:,} nuclei in {len(groups)} groups; '
             f'{len(genes & found):,} of {len(genes):,} resource genes in the data')
    li.mt.rank_aggregate(sub, groupby='_group', resource=res[['ligand', 'receptor']], expr_prop=args.expr_prop,
                         min_cells=args.min_nuclei, n_perms=args.n_perms, seed=args.seed, use_raw=False,
                         n_jobs=args.n_jobs, key_added='liana', verbose=False)
    out = sub.uns['liana'].copy()
    out.insert(0, 'replicate', args.replicate)
    out.to_csv(args.out, index=False)
    log.info(f'replicate {args.replicate}: {len(out):,} interactions')


# ---- finish ----------------------------------------------------------------------------------------------------
def tie_value(spec: pd.Series, pvals: pd.Series):
    """The specificity_rank shared by the interactions whose only specificity support is a permutation p-value of 0
    (the commonest value among p = 0); None when no two interactions share it (no tied block)."""
    counts = spec[pvals == 0].value_counts()
    return float(counts.index[0]) if len(counts) and counts.iloc[0] > 1 else None


def edges(runs: pd.DataFrame, rule: str) -> tuple:
    """(edge per interaction, {replicate: cut-off}). below_tie: specificity_rank below the tie value of its own run
    (falls back to the rank rule in a run with no p = 0); rank: below RANK_CUTOFF."""
    spec = runs['specificity_rank'].round(12)
    cut = {}
    for rep, idx in runs.groupby('replicate').groups.items():
        tie = tie_value(spec[idx], runs.loc[idx, 'cellphone_pvals']) if rule == 'below_tie' else None
        cut[rep] = {'value': tie if tie is not None else RANK_CUTOFF,
                    'rule': 'below_tie' if tie is not None else 'rank',
                    'tied': int((spec[idx] == tie).sum()) if tie is not None else 0}
        if rule == 'below_tie' and tie is None:
            log.warning(f'replicate {rep}: no tied block of permutation p-values of 0: edges use specificity_rank '
                        f'< {RANK_CUTOFF}')
    edge = spec < runs['replicate'].map(lambda r: cut[r]['value'])
    return edge.to_numpy(), cut


def join_resource(runs: pd.DataFrame, res: pd.DataFrame) -> pd.DataFrame:
    """The resource's label columns on every interaction, matched by ligand and receptor whatever the subunit order."""
    labels = res.assign(_key=[complex_key(a, b) for a, b in zip(res['ligand'], res['receptor'], strict=True)])
    labels = labels.drop(columns=['ligand', 'receptor']).drop_duplicates('_key')
    pairs = zip(runs['ligand_complex'], runs['receptor_complex'], strict=True)
    out = runs.assign(_key=[complex_key(a, b) for a, b in pairs])
    taken = set(out.columns) - {'_key'}
    labels = labels.rename(columns={c: f'resource {c}' for c in labels.columns if c in taken})
    return out.merge(labels, on='_key', how='left').drop(columns='_key')


def read_adjacency(path) -> dict:
    """{(group, group): relation} in both directions, from a CSV with group_a, group_b, relation."""
    adj = pd.read_csv(path, dtype=str, keep_default_na=False)
    missing = {'group_a', 'group_b', 'relation'} - set(adj.columns)
    if missing:
        raise SystemExit(f'{Path(path).name}: the adjacency table needs group_a, group_b, relation '
                         f'(missing {sorted(missing)})')
    bad = sorted(set(adj['relation']) - set(RELATIONS) - {''})
    if bad:
        raise SystemExit(f'{Path(path).name}: relation must be one of {", ".join(RELATIONS)}; found {bad}')
    rel = {}
    for a, b, r in adj[['group_a', 'group_b', 'relation']].itertuples(index=False):
        rel[(a, b)] = rel[(b, a)] = r or None
    return rel


def caveats(table: pd.DataFrame, relation: dict) -> tuple:
    """(caveat, caveat detail) per interaction. Labels only (nothing is removed): a contact-type interaction between
    groups that do not touch (adjacency 'distant'); a type the databases dispute; a pair connectomeDB2020 excluded."""
    def col(c):     # object dtype, so a missing value can be filled from another column
        return table[c].astype(object) if c in table.columns else pd.Series(np.nan, index=table.index, dtype=object)
    far = (table['relation'] == 'distant') & (col('type') == CONTACT)
    disputed = col('type check') == 'disputed'
    rejected = col('connectomedb rejected').fillna(col('connectomedb rejected subunit pair'))
    conds = [far.to_numpy(), disputed.to_numpy(), rejected.notna().to_numpy()]
    caveat = np.select(conds, ['contact, not adjacent', 'type disputed', 'connectomeDB rejected'], default='')
    detail = np.select(conds, ['contact-type interaction between groups that do not touch (adjacency table)',
                               'the databases disagree on whether this is a contact or a secreted interaction',
                               'connectomeDB2020 excluded it after reading the paper: '
                               + rejected.astype(object).fillna('').astype(str).to_numpy()], default='')
    return caveat, detail


def agreement(table: pd.DataFrame, tested: pd.DataFrame, compare: dict, top_n: int) -> pd.DataFrame:
    """Per interaction and replicate: in how many replicates (of the same compare value) it is an edge and in its
    pairing's top N, out of the replicates that tested both its groups. 1 of 1 = 'not replicated'."""
    ran = set(table['replicate'])
    tested = tested[tested['tested'] & tested['replicate'].isin(ran)]
    tested_groups = tested.groupby('replicate')['group'].agg(set).to_dict()
    value = lambda r: compare.get(r, ALL)   # noqa: E731
    out = []
    for _value, reps in pd.Series({r: value(r) for r in tested_groups}).groupby(lambda r: value(r)):
        reps = list(reps.index)
        part = table[table['replicate'].isin(reps)]
        by = part.groupby(KEY)
        n_edge = by['edge'].sum().rename('edge_in')
        n_top = by['rank_in_pairing'].apply(lambda s: int((s <= top_n).sum())).rename('top_n_in')
        pairs = part[['source', 'target']].drop_duplicates()
        n_tested = pd.Series([sum(s in tested_groups[r] and t in tested_groups[r] for r in reps)
                              for s, t in pairs.itertuples(index=False)],
                             index=pd.MultiIndex.from_frame(pairs), name='tested_in')
        merged = part[KEY + ['replicate']].join(n_edge, on=KEY).join(n_top, on=KEY)
        merged = merged.join(n_tested, on=['source', 'target'])
        out.append(merged)
    res = pd.concat(out).set_index(KEY + ['replicate'])
    return res


def pairing_weights(table: pd.DataFrame) -> pd.DataFrame:
    """Per replicate and sender-receiver pairing: edges (uptake receptors apart) and the double-normalised weight,
    count x overall mean / (sender mean x receiver mean) over that replicate's tested groups."""
    from reports.communication_page import observed_expected
    rows = []
    for rep, part in table.groupby('replicate'):
        groups = sorted(set(part['source']) | set(part['target']))
        sig = part[part['edge'] & ~part['uptake']]
        counts = sig.groupby(['source', 'target']).size().unstack(fill_value=0).reindex(
            index=groups, columns=groups, fill_value=0)
        up = part[part['edge'] & part['uptake']].groupby(['source', 'target']).size()
        weight = pd.DataFrame(observed_expected(counts.to_numpy()), index=counts.index, columns=counts.columns)
        long = counts.stack().rename('edges').to_frame().join(weight.stack().rename('weight'))
        long['uptake_edges'] = up.reindex(long.index).fillna(0).astype(int)
        long = long.reset_index()
        long.columns = ['source', 'target', 'edges', 'weight', 'uptake_edges']
        long.insert(0, 'replicate', rep)
        rows.append(long)
    return pd.concat(rows, ignore_index=True)


def sheet_names(groups) -> dict:
    """{group: a unique Excel sheet name}: at most 31 characters, none of []:*?/\\."""
    names, used = {}, {'info'}
    for g in groups:
        base = re.sub(r'[\[\]:*?/\\]', '_', str(g))[:31] or 'group'
        name, i = base, 2
        while name.lower() in used:
            name = f'{base[:31 - len(str(i)) - 1]}~{i}'
            i += 1
        used.add(name.lower())
        names[g] = name
    return names


def cmd_finish(args):
    from core.excel import write_sheets
    adata = ad.read_h5ad(args.adata)
    prep = dict(adata.uns.pop('communication_prepare'))
    files = sorted(Path(args.runs).glob('liana_*.csv.gz'))
    runs = pd.concat([pd.read_csv(f, low_memory=False, **READ) for f in files], ignore_index=True)
    res = read_resource(args.resource)
    table = join_resource(runs, res)
    table['edge'], cut = edges(table, args.edges)
    rc = table['receptor class'] if 'receptor class' in table.columns else pd.Series('', index=table.index)
    table['uptake'] = rc.fillna('').eq('uptake')
    relation = read_adjacency(args.adjacency) if args.adjacency else {}
    table['relation'] = [relation.get(p) for p in zip(table['source'], table['target'], strict=True)]
    table['caveat'], table['caveat_detail'] = caveats(table, relation)
    table = table.sort_values(['replicate', 'specificity_rank', 'magnitude_rank'], kind='stable')
    table['global_rank'] = table.groupby('replicate').cumcount() + 1
    table['rank_in_pairing'] = table.groupby(['replicate', 'source', 'target'])['specificity_rank'].rank(
        method='min').astype(int)
    sizes = pd.read_csv(args.group_sizes, **READ)
    compare = {}
    if args.compare_within:
        rep_col = prep['replicate']
        # the labelled nuclei that pass QC, as in run: prepare has checked one value per replicate among them
        obs = adata.obs[~blank(adata.obs[prep['labels_column']]).to_numpy() & qc_pass(adata.obs, warn=False)]
        if rep_col:
            compare = dict(obs[[rep_col, args.compare_within]].astype(str).drop_duplicates().itertuples(index=False))
        else:       # one run, so one value
            compare = {ALL: str(obs[args.compare_within].iloc[0])}
    agree = agreement(table, sizes, compare, args.top_n)
    table = table.join(agree, on=KEY + ['replicate'])
    table['replication'] = np.where(table['tested_in'] <= 1, 'not replicated', '')
    if args.compare_within:
        table.insert(1, args.compare_within, table['replicate'].map(compare))
    pairings = pairing_weights(table)
    # LIANA's ligand / receptor columns name the subunit its means and shares are from; the complexes become the names
    table = table.rename(columns={'ligand': 'ligand_subunit', 'receptor': 'receptor_subunit'})
    table = table.rename(columns={'ligand_complex': 'ligand', 'receptor_complex': 'receptor'})
    table.insert(0, 'subset', args.subset_name)
    first = ['subset', 'replicate'] + ([args.compare_within] if args.compare_within else []) + list(INTERACTION_FIRST)
    table = table[first + [c for c in table.columns if c not in first]]
    table.to_csv('interactions.csv.gz', index=False)
    pairings.insert(0, 'subset', args.subset_name)
    pairings.to_csv('pairings.csv.gz', index=False)
    reps = pd.DataFrame([{'replicate': r, 'edge_rule': c['rule'], 'edge_cutoff': c['value'],
                          'tied_at_cutoff': c['tied'],
                          'interactions': int((table['replicate'] == r).sum()),
                          'edges': int(table.loc[table['replicate'] == r, 'edge'].sum()),
                          'groups_tested': int(sizes[(sizes['replicate'] == r) & sizes['tested']].shape[0])}
                         for r, c in cut.items()], columns=['replicate', *REPLICATE_COLUMNS])
    if args.compare_within:
        reps.insert(1, args.compare_within, reps['replicate'].map(compare))
    reps.insert(0, 'subset', args.subset_name)
    reps.to_csv('replicates.csv.gz', index=False)
    sizes.insert(0, 'subset', args.subset_name)
    sizes.to_csv('groups.csv.gz', index=False)

    settings = json.loads(args.settings)
    # the run's settings first: this scope's own values (its labels may be a subset's own) replace them
    info = {**settings, 'subset': args.subset_name, 'labels': prep['labels_source'],
            'replicate column': prep['replicate'] or 'none',
            # a subset's own compare_within replaces communication_compare_within (in the settings above)
            'compare within': args.compare_within or 'none',
            'resource': f'{Path(args.resource).name} ({len(res):,} pairs)', 'edge rule': args.edges}
    sheets = {}
    names = sheet_names(sorted(table['source'].unique()))
    keep = [c for c in table.columns if c not in ('subset', 'edge')]
    for sender, name in names.items():
        part = table[(table['source'] == sender) & table['edge']]
        part = part.sort_values(['replicate', 'target', 'rank_in_pairing'])
        sheets[name] = [part[keep]]
    write_sheets(f'{args.record}.xlsx', sheets, info)

    adata.uns[args.record] = {
        'labels_column': prep['labels_column'], 'labels_source': prep['labels_source'],
        'replicate': prep['replicate'], 'compare_within': args.compare_within or '',
        'n_labelled': int(prep['n_labelled']), 'qc': dict(prep.get('qc', {})),
        'resource': Path(args.resource).name, 'resource_pairs': len(res),
        'resource_columns': [c for c in res.columns if c not in ('ligand', 'receptor')],
        'databases': databases(res),
        'replicates': reps.drop(columns='subset').to_dict(orient='list'),
        'edges': int(table['edge'].sum()), 'interactions': len(table), 'settings': settings, 'seed': args.seed,
        'rank_cutoff': RANK_CUTOFF, 'adjacency_used': bool(args.adjacency),
        'tables': ['interactions.csv.gz', 'pairings.csv.gz', 'replicates.csv.gz', 'groups.csv.gz',
                   f'{args.record}.xlsx'],
        'versions': {**{p: installed(p) for p in ('liana', 'scanpy', 'anndata', 'pandas')},
                     'python': sys.version.split()[0]}}
    write_plain(adata, args.out)
    log.info(f'{len(table):,} interactions in {len(cut)} replicate(s); {int(table["edge"].sum()):,} edges')


# ---- command line ----------------------------------------------------------------------------------------------
def build_parser():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = p.add_subparsers(dest='command', required=True)
    pre = sub.add_parser('prepare', help='the scope\'s labelled nuclei and its replicates')
    pre.add_argument('--adata', required=True)
    pre.add_argument('--scope', default='', help='subset name; empty for the whole data')
    pre.add_argument('--where', default='',
                     help='the subset\'s rule as JSON {column: [values]} (used without clusters)')
    pre.add_argument('--labels-column', default='', help='obs column with the labels')
    pre.add_argument('--labels-csv', default='', help='CSV: barcode,label or cluster,label')
    pre.add_argument('--own-labels', action='store_true',
                     help='the labels are the subset\'s own: a CSV\'s clusters are the subset\'s; no <column>_<scope>')
    pre.add_argument('--whole-data', default='',
                     help='the whole data\'s AnnData: its clusters, for a subset that takes the whole data\'s '
                          'cluster,label CSV')
    pre.add_argument('--replicate', default='', help='obs column of the replicate; empty = one run')
    pre.add_argument('--compare-within', default='')
    pre.add_argument('--min-nuclei', type=int, default=60)
    run = sub.add_parser('run', help='LIANA+ on one replicate')
    run.add_argument('--adata', required=True, help='scope.h5ad from prepare')
    run.add_argument('--replicate', required=True)
    run.add_argument('--resource', required=True)
    run.add_argument('--gene-symbols', default='', help='var column with gene names, if var_names are IDs')
    run.add_argument('--expr-prop', type=float, default=0.05)
    run.add_argument('--min-nuclei', type=int, default=60)
    run.add_argument('--n-perms', type=int, default=1000)
    run.add_argument('--seed', type=int, default=444)
    run.add_argument('--n-jobs', type=int, default=1)
    run.add_argument('--out', required=True)
    fin = sub.add_parser('finish', help='edges, labels, agreement, tables, Excel and the AnnData')
    fin.add_argument('--adata', required=True, help='scope.h5ad from prepare')
    fin.add_argument('--runs', required=True, help='folder of liana_<replicate>.csv.gz')
    fin.add_argument('--group-sizes', required=True)
    fin.add_argument('--resource', required=True)
    fin.add_argument('--adjacency', default='')
    fin.add_argument('--edges', choices=('below_tie', 'rank'), default='below_tie')
    fin.add_argument('--top-n', type=int, default=10)
    fin.add_argument('--compare-within', default='')
    fin.add_argument('--subset-name', default=ALL)
    fin.add_argument('--record', default='communication')
    fin.add_argument('--seed', type=int, default=444)
    fin.add_argument('--settings', default='{}')
    fin.add_argument('--out', required=True)
    return p


def main(argv=None):
    args = build_parser().parse_args(argv)
    {'prepare': cmd_prepare, 'run': cmd_run, 'finish': cmd_finish}[args.command](args)


if __name__ == '__main__':
    setup_logging()
    main()
