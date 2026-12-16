"""The communication report's payload: per replicate, the sender x receiver matrices (edges, observed / expected,
pathways, uptake), and the table rows (top N per pairing). Built from the communication stage's tables
(bin/communication.py finish); the page is communication_report.html.j2 + communication_report.js.

Group names, order and colours come from the data: the order of the label column's categories (alphabetical for
text), and its stored colours (`uns['<labels>_colors']`) when there are any.
"""
from __future__ import annotations

import re
from typing import Dict, List, Optional

import numpy as np
import pandas as pd
import seaborn as sb

from .clusters_page import plain
from .report import _hex, _numbers
from .style import categorical_palette
from .summaries import _sorted_categories, stored_palette

# display rules of the report (not analysis thresholds); communication_report.py --top-share, --min-pathway, --top-pairs
# change them when a report is made again from the stage's outputs
TOP_SHARE = 0.10       # the network: each sender's (or receiver's) strongest 10%
MIN_PATHWAY = 10       # pathways listed: at least this many edges in at least one replicate
TOP_PAIRS = 8          # ligand-receptor pairs listed under a pathway
RESEARCH = 'research'  # the evidence label of a pair with a research article behind it
TABLE_COLUMNS = ['replicate', 'source', 'target', 'ligand', 'receptor', 'pathway', 'type', 'receptor class',
                 'evidence', 'caveat', 'caveat_detail', 'relation', 'rank_in_pairing', 'rank_in_type',
                 'specificity_rank', 'magnitude_rank', 'edge', 'edge_in', 'top_n_in', 'tested_in', 'replication']
SHORT_TYPE = {'Cell-Cell Contact': 'contact', 'Secreted Signaling': 'secreted', 'ECM-Receptor': 'ECM'}
NO_TYPE = 'no type'    # the Type list's name for interactions without a type in the resource


def type_labels(types: pd.Series) -> pd.Series:
    """The interaction types as the report shows them, as text: short names (SHORT_TYPE), other types as they are
    (a number such as 1 becomes '1'), 'no type' for an empty one."""
    text = types.astype(object).where(types.isna(), types.astype(str))
    return text.replace(SHORT_TYPE).where(types.notna() & (text != ''), NO_TYPE)


def type_order(labels: pd.Series) -> List[str]:
    """The Type list: contact, secreted, ECM, other types in name order, then 'no type'; only those present."""
    present = set(labels)
    known = [t for t in SHORT_TYPE.values() if t in present]
    return known + sorted(present - set(known) - {NO_TYPE}) + ([NO_TYPE] if NO_TYPE in present else [])


def file_names(names) -> Dict[str, str]:
    """A file-name part for each name: runs of other characters than letters, digits and _ become '-'. Names that
    would share a part get '-2', '-3', ... in list order, so no two downloads get the same name."""
    out, used = {}, set()
    for name in names:
        base = re.sub(r'\W+', '-', str(name)).strip('-') or 'type'
        part, n = base, 1
        while part in used:
            n += 1
            part = f'{base}-{n}'
        out[name] = part
        used.add(part)
    return out


def group_order(labels: pd.Series, present) -> List[str]:
    """Groups in the label column's own order (categories as stored), else sorted; only those in `present`."""
    order = [str(g) for g in _sorted_categories(labels if hasattr(labels, 'cat') else labels.dropna().astype(str))]
    present = {str(g) for g in present}
    return [g for g in order if g in present] + sorted(present - set(order))


def group_colours(adata, column: str, groups: List[str]) -> List[str]:
    palette = stored_palette(adata, column) if column in adata.obs and hasattr(adata.obs[column], 'cat') else None
    if palette is None or not set(groups) <= set(palette):
        try:
            palette = categorical_palette(groups)
        except ValueError:      # more groups than distinct UCL colours
            palette = dict(zip(groups, sb.color_palette('husl', len(groups)).as_hex(), strict=True))
    return [_hex(palette[g]) for g in groups]


def observed_expected(counts: np.ndarray) -> np.ndarray:
    """Sender x receiver edge counts over what the row and column means predict: count x overall mean / (sender mean x
    receiver mean); NaN where the expected value is 0. The stage's pairings table and the report both use it."""
    counts = np.asarray(counts, dtype=float)
    expected = np.outer(counts.mean(axis=1), counts.mean(axis=0)) / max(counts.mean(), 1e-12)
    return np.where(expected > 0, counts / np.where(expected > 0, expected, 1), np.nan)


def _matrix(d: pd.DataFrame, groups: List[str]) -> list:
    m = d.groupby(['source', 'target']).size().unstack(fill_value=0).reindex(index=groups, columns=groups, fill_value=0)
    return m.to_numpy().astype(int).tolist()


def listed_pathways(inter: pd.DataFrame, min_pathway: int = MIN_PATHWAY) -> List[str]:
    """The pathways the Pathways tab lists, the same for every replicate and view: those with at least `min_pathway`
    signalling edges in at least one replicate. So a pathway does not leave the list when another replicate, evidence
    or type is picked: it shows its edges there, or 0."""
    sig = inter[inter['edge'] & ~inter['uptake']]
    if 'pathway' not in sig or not len(sig):
        return []
    n = sig.groupby([sig['replicate'].astype(str), 'pathway']).size()
    return sorted(set(n[n >= min_pathway].index.get_level_values('pathway')))


def view(rows: pd.DataFrame, groups: List[str], has: Dict[str, bool], min_pathway: int = MIN_PATHWAY,
         top_pairs: int = TOP_PAIRS, listed: Optional[List[str]] = None) -> dict:
    """Everything the network, heatmap, pathway and uptake tabs need, for one set of interactions of one replicate.
    `listed`: the pathways of the Pathways tab (listed_pathways); default: those with `min_pathway` edges here."""
    sig = rows[rows['edge'] & ~rows['uptake']]
    counts = np.asarray(_matrix(sig, groups), dtype=float).reshape(len(groups), len(groups))
    both = observed_expected(counts)
    out = {'counts': counts.astype(int).tolist(), 'both': [_numbers(r) for r in both], 'n_edges': int(len(sig)),
           'caveat': _matrix(sig[sig['caveat'].fillna('') != ''], groups)}
    if has['evidence']:
        out['research'] = _matrix(sig[sig['evidence'] == RESEARCH], groups)
    if has['uptake']:
        out['uptake'] = _matrix(rows[rows['edge'] & rows['uptake']], groups)
    if has['pathway']:
        by_count = sig['pathway'].value_counts()
        keep = list(by_count[by_count >= min_pathway].index) if listed is None else list(listed)
        by_count = by_count.reindex(keep, fill_value=0).sort_values(ascending=False, kind='stable')
        by_spec = sig[sig['pathway'].isin(keep)].groupby('pathway')['specificity_rank'].median().sort_values()
        pairs = sig.drop_duplicates(['pathway', 'ligand', 'receptor'])['pathway'].value_counts()
        breadth = (by_count[by_count > 0] / pairs.reindex(by_count[by_count > 0].index)).sort_values(ascending=False)
        # pathways with no edge here go last in every order
        none = [p for p in by_count.index if by_count[p] == 0]
        pw = {}
        for p in keep:
            sub = sig[sig['pathway'] == p]
            lr = (sub.assign(research=sub['evidence'] == RESEARCH if has['evidence'] else True,
                             cav=sub['caveat'].fillna('') != '')
                  .groupby(['ligand', 'receptor']).agg(n=('source', 'size'), research=('research', 'first'),
                                                         caveat=('cav', 'sum'))
                  .sort_values('n', ascending=False).head(top_pairs))
            pw[p] = {'m': _matrix(sub, groups) if len(sub) else None, 'n': int(len(sub)),   # None: all zeros (page)
                     'median': float(by_spec[p]) if p in by_spec else None,
                     'breadth': round(float(breadth[p]), 1) if p in breadth else None,
                     'lr': [[f'{a} → {b} ({x.n})', bool(x.research), int(x.caveat)] for (a, b), x in lr.iterrows()]}
        out['pw'] = pw
        out['orders'] = {'specificity': list(by_spec.index) + none, 'size': list(by_count.index),
                         'breadth': list(breadth.index) + none}
    return out


def build_payload(adata, tables: Dict[str, pd.DataFrame], record: dict, top_n: int, top_share: float = TOP_SHARE,
                  min_pathway: int = MIN_PATHWAY, top_pairs: int = TOP_PAIRS) -> dict:
    """The report's data. `tables`: the stage's interactions, replicates and groups tables. top_n: rows per pairing in
    the table; top_share, min_pathway, top_pairs: the display rules (module constants as defaults)."""
    inter, reps, sizes = tables['interactions'], tables['replicates'], tables['groups']
    inter = inter.assign(edge=inter['edge'].astype(bool), uptake=inter['uptake'].astype(bool))
    has = {c: bool(c in inter.columns and inter[c].notna().any()) for c in ('evidence', 'pathway', 'receptor class')}
    has['uptake'] = bool(inter['uptake'].any())
    has['adjacency'] = bool(inter['relation'].notna().any())
    types = []
    if 'type' in inter.columns:
        inter = inter.assign(type=type_labels(inter['type']))
        types = type_order(inter['type'])
    if len(types) < 2:          # no type, or one type only: the list would add nothing
        types = []
    has['type'] = bool(types)
    label_col = record['labels_column']
    labels = adata.obs[label_col] if label_col in adata.obs else pd.Series(dtype=str)
    groups = group_order(labels, set(sizes['group']))
    colours = group_colours(adata, label_col, groups)
    replicates = [str(r) for r in reps['replicate']]
    listed = listed_pathways(inter, min_pathway) if has['pathway'] else None
    per = {}
    for rep in replicates:
        rows = inter[inter['replicate'].astype(str) == rep]
        s = sizes[sizes['replicate'].astype(str) == rep].set_index('group')
        tested = [g for g in groups if g in s.index and bool(s.loc[g, 'tested'])]
        # one view per evidence choice ('all', 'research') and type ('<evidence>|<type>'); the page picks one
        shown = {'all': rows}
        if has['evidence']:
            shown['research'] = rows[rows['evidence'] == RESEARCH]
        for ev, r in list(shown.items()):
            shown.update({f'{ev}|{t}': r[r['type'] == t] for t in types})
        views = {key: view(r, tested, has, min_pathway, top_pairs, listed) for key, r in shown.items()}
        per[rep] = {'groups': tested, 'colour': [colours[groups.index(g)] for g in tested],
                    'size': [int(s.loc[g, 'n_nuclei']) for g in tested], 'views': views}
    keep = inter['rank_in_pairing'] <= top_n
    if has['type']:             # the top N of each pairing inside each type too, for the Type list (stage's rank rule)
        inter = inter.assign(rank_in_type=inter.groupby(['replicate', 'source', 'target', 'type'])['specificity_rank']
                             .rank(method='min').astype(int))
        keep |= inter['rank_in_type'] <= top_n
    cols = [c for c in TABLE_COLUMNS if c in inter.columns]
    tab = inter[keep][cols].copy()
    for c in cols:
        if c in ('rank_in_pairing', 'rank_in_type', 'edge_in', 'top_n_in', 'tested_in'):
            tab[c] = tab[c].astype(int)
        elif c in ('specificity_rank', 'magnitude_rank'):
            tab[c] = [float(f'{v:.3g}') for v in tab[c]]
        elif c == 'edge':
            tab[c] = tab[c].map({True: 'yes', False: ''})
        else:
            tab[c] = tab[c].astype(object).fillna('').astype(str)
    weak = sorted({str(v) for v in inter.get('evidence', pd.Series(dtype=str)).dropna() if v != RESEARCH})
    rep_rows = reps.drop(columns=[c for c in ('subset',) if c in reps.columns])
    group_rows = (sizes.pivot_table(index='group', columns='replicate', values='n_nuclei', fill_value=0)
                  .reindex(groups).astype(int))
    return plain({'groups': groups, 'colours': colours, 'replicates': replicates, 'per': per, 'has': has,
            'cols': cols, 'table': tab.to_numpy().tolist(), 'top_n': top_n, 'top_share': top_share, 'types': types,
            'type_files': file_names(types),
            'top_n_run': record.get('settings', {}).get('communication_top_n', ''),
            'min_pathway': min_pathway, 'top_pairs': top_pairs, 'weak': weak,
            'edge_rule': record['settings'].get('communication_edges', ''),
            'rep_table': {'header': list(rep_rows.columns), 'rows': rep_rows.astype(object).where(
                rep_rows.notna(), '').to_numpy().tolist()},
            'group_table': {'header': ['group', *map(str, group_rows.columns)],
                            'rows': [[g, *map(int, r)] for g, r in
                                     zip(group_rows.index, group_rows.to_numpy(), strict=True)]}})


def facts(payload: dict, record: dict) -> list:
    reps = payload['replicates']
    edges = sum(payload['per'][r]['views']['all']['n_edges'] for r in reps)
    return [[f'{record["n_labelled"]:,}', 'labelled nuclei'], [str(len(payload['groups'])), 'groups'],
            [str(len(reps)), 'replicates' if len(reps) != 1 else 'replicate'],
            [f'{record["interactions"]:,}', 'interactions scored'], [f'{edges:,}', 'edges (signalling)']]


def qc_text(qc: dict) -> str:
    """The Methods line on qc_pass (communication.py prepare's record; empty in a record made before it)."""
    if not qc:
        return ''
    if not qc.get('qc_pass column'):
        return 'obs has no qc_pass column: every labelled nucleus is used.'
    failed = int(qc.get('labelled, failed QC', 0))
    return (f'Only nuclei that pass QC (qc_pass): {int(qc["qc_pass"]):,} of {int(qc["nuclei"]):,} in the scope.'
            + (f' Labels on {failed:,} nuclei that failed QC are left out.' if failed else ''))


def caveat_text(record: dict) -> str:
    """The caveats this run could give: contact, not adjacent needs the adjacency table and the resource's type;
    the other two need their resource columns (bin/communication.py caveats)."""
    cols = set(record.get('resource_columns', []))
    # older records have no adjacency_used: fall back to the setting
    adjacency = record.get('adjacency_used', bool(record['settings'].get('communication_adjacency')))
    checked = [name for name, ok in [
        ('"contact, not adjacent" (a contact-type interaction between groups that the adjacency table calls distant)',
         adjacency and 'type' in cols),
        ('"type disputed" (the databases disagree on contact or secreted)', 'type check' in cols),
        ('"connectomeDB rejected" (connectomeDB2020 excluded the pair)',
         bool(cols & {'connectomedb rejected', 'connectomedb rejected subunit pair'}))] if ok]
    if not checked:
        missing = [why for why, gone in [
            ('the run has no adjacency table (communication_adjacency)',
             not adjacency),
            ('the resource has no type column', 'type' not in cols),
            ('the resource has no type check column', 'type check' not in cols),
            ('the resource has no connectomeDB2020 columns',
             not cols & {'connectomedb rejected', 'connectomedb rejected subunit pair'})] if gone]
        return 'Caveats: none checked: ' + '; '.join(missing) + '.'
    return 'Caveats (labels only, nothing is removed): ' + ', '.join(checked) + '.'


def methods(record: dict, payload: dict) -> list:
    """The Methods tab: one block per step, one fact per bullet. Sections and terms as in
    docs/stages/communication.md."""
    s = record['settings']
    rep = record['replicate']
    comp = record.get('compare_within')
    rule = s.get('communication_edges')
    cutoff = record.get('rank_cutoff', 0.01)          # a record made before rank_cutoff: v2.0.0 used 0.01
    share = f'{payload["top_share"] * 100:g}%'
    out = [['Groups and replicates', [
        f'Labels: {record["labels_source"]}. Nuclei without a label are left out.',
        qc_text(record.get('qc') or {}),
        (f'A group is tested in a replicate ({rep}) when it has at least {s.get("communication_min_nuclei")} nuclei '
         'there. Each replicate with at least 2 tested groups gets its own LIANA+ run. Replicates are never pooled.'
         if rep else
         f'No replicate column: one LIANA+ run. Groups with fewer than {s.get("communication_min_nuclei")} nuclei '
         'are left out.'),
        'A run ranks each group against the other groups of that run. Runs on different groups can differ for that '
        'reason alone.']],
        ['Scores and ranks', [
            f'Resource: {record["resource"]} ({record["resource_pairs"]:,} ligand-receptor pairs). LIANA+ scores only '
            'these pairs.',
            'LIANA+ rank_aggregate: five methods (CellPhoneDB, Connectome, log2FC, NATMI, SingleCellSignalR), '
            'combined by robust rank aggregation into two ranks. A lower rank is stronger evidence.',
            'specificity_rank: how specific the interaction is to this pair of groups. magnitude_rank: how strongly '
            'the two groups express it.',
            f'A gene counts only when at least {s.get("communication_expr_prop")} of the group\'s nuclei express it. '
            f'{s.get("communication_n_perms")} permutations, seed {record.get("seed")}.',
            'Input: log-normalised counts (normalise_total, natural log1p).']],
        ['The edge rule', [
            'An edge is an interaction that is specific to its pair of groups in one replicate.',
            ('below_tie: an edge ranks better than the tie value of its run. The tie value is the specificity_rank '
             'shared by the interactions whose only strong specificity score is a CellPhoneDB p-value of 0. Each run '
             'has its own tie value; the Overview table gives it. A run with no tie uses specificity_rank '
             f'< {cutoff:g}.'
             if rule == 'below_tie' else f'rank: an edge has a specificity_rank below {cutoff:g}.')]],
        ['Replicate agreement (n of N)', [
            'tested_in (N): the replicates that tested both groups' + (f', with the same {comp}' if comp else '')
            + '. edge_in (n): the replicates where the interaction is an edge.',
            f'top_n_in: the replicates where it is in its pairing\'s top {payload["top_n_run"]} '
            '(communication_top_n of the run).',
            'N = 1: labelled "not replicated". Agreement is a label. Nothing is removed for it.']],
        ['Views in this report', [
            'Network and heatmap counts leave out uptake receptors (receptor class "uptake"). The Heatmaps tab shows '
            'them apart.' if payload['has']['uptake'] else 'Every edge counts in the network and heatmaps.',
            'Observed / expected: the edges of a pairing × the overall mean / (the sender\'s mean × the receiver\'s '
            'mean).',
            'Pathways and uptake receptors: their edges of a pairing / (their total × the sender\'s share × the '
            'receiver\'s share of the signalling edges). So a pathway is compared with the senders and receivers of '
            'the whole network.',
            f'Network, default view: each sender\'s strongest {share} of the pairings it sends. Receiver view: each '
            f'receiver\'s strongest {share} of the pairings it receives.',
            f'Pathways listed: at least {payload["min_pathway"]} edges in at least one replicate. The list is the '
            'same for every replicate, evidence and type: a pathway with no edge in the view shows 0. '
            f'{payload["top_pairs"]} ligand-receptor pairs each.']]]
    labels = [f'evidence: the strongest kind of paper behind the pair ({RESEARCH} = a research article; '
              'weaker: ' + (', '.join(payload['weak']) or 'none') + ').' if payload['has']['evidence'] else None,
              caveat_text(record),
              ('type: the interaction type from the resource (' + ', '.join(payload['types']) + '). The Type list '
               'redraws every tab from the interactions of one type. Table and Dot plot then show the top '
               f'{payload["top_n"]} of that type in each pairing (rank_in_type: the rank by specificity_rank inside '
               'the type, ties share a rank).' if payload['has']['type'] else
               'type: no Type list. The interactions have no type in the resource, or only one.')]
    out[0][1] = [x for x in out[0][1] if x]          # no qc line in a record made before it
    out.append(['Labels', [x for x in labels if x]])
    return out
