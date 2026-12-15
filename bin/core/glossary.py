"""The column glossary (assets/columns.yaml) as the Columns page, docs/reference/columns.md.

Each group of the glossary is one section: `input` (what the user provides), then one per stage (what it writes).
`cellbender_h5` is a sub-table of the input: the keys read from CellBender h5 files made elsewhere. An entry may
have `shown_as` (the name on the page, when the key is a role such as `reads`) and `footnote` (text under its table).
"""
import re
from pathlib import Path
from typing import Any, Dict, List

import yaml

from core.settings import ROOT

TABLE = ROOT / 'assets' / 'columns.yaml'
# section title and lead line of each group; a group missing here gets its name and "The <group> stage writes these."
SECTIONS = {'input': ('Your input', 'You provide these in the input AnnData.'),
            'cellbender': ('CellBender', 'The CellBender stage writes these.'),
            'qc': ('QC', 'The qc stage writes these.'),
            'communication': ('Communication',
                              'The clusters stage writes `log_normalised`. The communication stage writes the rest.')}
SUBSECTIONS = {'cellbender_h5': ('input', 'CellBender files made elsewhere',
                                 'With `cellbender_h5`, the stage reads these from each `cellbender_<batch>.h5`. '
                                 'CellBender writes all of them.')}
INTRO = ['Every column, embedding, and graph that the stages read or write.', '',
         '- **Your input** lists what you provide. Every later section lists what that stage writes (its outputs).',
         '- A later stage reads the outputs of the stages before it.', '',
         '- Names follow one rule: `<thing>_<scope>[_<detail>]`.',
         "- `{scope}` stands for `_<subset>` for a subset, and nothing for the whole data. The QC stage's scope is "
         '`qc`.',
         '- **If empty** says what a missing value means. A dash: values are never missing.', '']
SUPERSCRIPT = '¹²³⁴⁵⁶⁷⁸⁹'


def load(path: Path = TABLE) -> Dict[str, Any]:
    with open(path) as f:
        return yaml.safe_load(f)


def escape(text: str) -> str:
    """`<name>` placeholders outside code spans become &lt;name&gt;: markdown would take them for HTML tags and
    drop them from the page."""
    parts = re.split(r'(`[^`]*`)', str(text))
    return ''.join(p if p.startswith('`') else p.replace('<', '&lt;').replace('>', '&gt;') for p in parts)


def _written_by(entry: Dict[str, Any], group: str) -> str:
    """'Written by: QC, Clusters.' when more than one stage writes the entry."""
    stages = [s.strip() for s in str(entry.get('written_by', group)).split(',')]
    if len(stages) < 2:
        return ''
    return ' Written by: ' + ', '.join(s.upper() if s == 'qc' else s.capitalize() for s in stages) + '.'


def _table(group: str, entries: Dict[str, Any]) -> List[str]:
    out = ['| Name | Where | Type | Meaning | If empty |', '|---|---|---|---|---|']
    notes: List[str] = []
    for key, e in entries.items():
        name = f'`{e.get("shown_as", key)}`'
        if e.get('footnote'):
            if e['footnote'] not in notes:
                notes.append(e['footnote'])
            name += ' ' + SUPERSCRIPT[notes.index(e['footnote'])]
        meaning = escape(e['meaning']) + _written_by(e, group)
        out.append(f'| {name} | {e["where"]} | {e["type"]} | {meaning} | {escape(e["na"]) if e.get("na") else "–"} |')
    if notes:
        out += [''] + [f'{i}. {escape(n)}' for i, n in enumerate(notes, 1)]
    return out


def _code(names: str) -> str:
    """Each name of a comma-separated list in its own code span."""
    return ', '.join(f'`{n}`' for n in names.split(', '))


def _subtable(entries: Dict[str, Any]) -> List[str]:
    out = ['| Name | Where in the h5 | Type | Meaning |', '|---|---|---|---|']
    for key, e in entries.items():
        out.append(f'| {_code(e.get("shown_as", key))} | `{e["where"]}` | {e["type"]} | {escape(e["meaning"])} |')
    return out


def docs(glossary: Dict[str, Any]) -> str:
    """docs/reference/columns.md: one section per group, the input's sub-tables under it."""
    out = ['# Columns', '',
           '<!-- Built from assets/columns.yaml by bin/helpers/build_schema.py. Edit that file, not this one. -->', '',
           '<div class="cols-columns" markdown>', '', *INTRO]
    for group, entries in glossary.items():
        if group in SUBSECTIONS:
            continue
        title, lead = SECTIONS.get(group, (group.capitalize(), f'The {group} stage writes these.'))
        out += [f'## {title}', '', lead, '', *_table(group, entries), '']
        for sub, (parent, sub_title, sub_lead) in SUBSECTIONS.items():
            if parent == group and sub in glossary:
                out += [f'### {sub_title}', '', sub_lead, '', *_subtable(glossary[sub]), '']
    return '\n'.join(out + ['</div>', ''])
