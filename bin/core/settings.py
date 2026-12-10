"""The v2 settings table (assets/settings.yaml): load it, and build nextflow_schema.json and docs/parameters.md from it.

Parameter names are flat, as nf-core pipelines use them: `<group>_<name>` (e.g. `qc_min_genes`), except the `run`
group, whose names stay as they are (`input`, `seed`). A setting whose name already starts with its group keeps that
name (`cellbender` in the cellbender group).
"""
from __future__ import annotations

import json
import re
from pathlib import Path
from typing import Any, Dict, Iterator, Tuple

import yaml

ROOT = Path(__file__).resolve().parents[2]
TABLE = ROOT / 'assets' / 'settings.yaml'
TYPES = {'string', 'integer', 'number', 'boolean', 'array', 'object'}
CHECKS = {'minimum', 'maximum', 'enum', 'pattern', 'format'}
NESTED = {'items', 'properties', 'additionalProperties'}   # JSON Schema for list entries and object members
FORMATS = {'file-path', 'directory-path'}
SCHEMA_ID = 'https://raw.githubusercontent.com/lipovseklab/qc-pipeline/v2/nextflow_schema.json'


def load(path: Path = TABLE) -> Dict[str, Any]:
    with open(path) as f:
        table = yaml.safe_load(f)
    check(table)
    return table


def param_name(group: str, name: str) -> str:
    if group == 'run' or name == group or name.startswith(f'{group}_'):
        return name
    return f'{group}_{name}'


def params(table: Dict[str, Any]) -> Iterator[Tuple[str, str, Dict[str, Any]]]:
    """(group, parameter name, spec) for every setting, in table order."""
    for group, block in table.items():
        for name, spec in block['settings'].items():
            yield group, param_name(group, name), spec


def _type_ok(value: Any, kind: str) -> bool:
    if value is None:
        return True
    return {'string': isinstance(value, str), 'boolean': isinstance(value, bool),
            'integer': isinstance(value, int) and not isinstance(value, bool),
            'number': isinstance(value, (int, float)) and not isinstance(value, bool),
            'array': isinstance(value, list), 'object': isinstance(value, dict)}[kind]


def check(table: Dict[str, Any]) -> None:
    """Stop with every problem in the table at once: unknown types or checks, missing descriptions, defaults of the
    wrong type or outside their limits, duplicate parameter names."""
    problems, seen = [], {}
    for group, block in table.items():
        for key in ('title', 'description', 'settings'):
            if key not in block:
                problems.append(f'group {group}: no {key}')
    if problems:
        raise ValueError('; '.join(problems))
    for group, name, spec in params(table):
        where = f'{group}.{name}'
        if name in seen:
            problems.append(f'{where}: same parameter name as {seen[name]}')
        seen[name] = where
        kind = spec.get('type')
        if kind not in TYPES:
            problems.append(f'{where}: type {kind!r} is not one of {sorted(TYPES)}')
            continue
        if not spec.get('description'):
            problems.append(f'{where}: no description')
        if 'default' not in spec:
            problems.append(f'{where}: no default (write default: null for none)')
        extra = set(spec) - CHECKS - NESTED - {'type', 'default', 'description', 'required'}
        if extra:
            problems.append(f'{where}: unknown keys {sorted(extra)}')
        if spec.get('format') and spec['format'] not in FORMATS:
            problems.append(f'{where}: format {spec["format"]!r} is not one of {sorted(FORMATS)}')
        d = spec.get('default')
        if not _type_ok(d, kind):
            problems.append(f'{where}: default {d!r} is not a {kind}')
        elif d is not None:
            if 'enum' in spec and d not in spec['enum']:
                problems.append(f'{where}: default {d!r} is not one of {spec["enum"]}')
            if 'minimum' in spec and kind in ('integer', 'number') and d < spec['minimum']:
                problems.append(f'{where}: default {d} is below the minimum {spec["minimum"]}')
            if 'maximum' in spec and kind in ('integer', 'number') and d > spec['maximum']:
                problems.append(f'{where}: default {d} is above the maximum {spec["maximum"]}')
            pattern = spec.get('pattern')
            if pattern and kind == 'string' and _regex_ok(pattern) and not re.search(pattern, d):
                problems.append(f'{where}: default {d!r} does not match its pattern {pattern}')
        problems += _nested_problems(where, spec, d)
    if problems:
        raise ValueError('settings table: ' + '; '.join(problems))


def _regex_ok(pattern: str) -> bool:
    try:
        re.compile(pattern)
        return True
    except re.error:
        return False


def _nested_problems(where: str, spec: Dict[str, Any], default: Any) -> list:
    """Problems with `pattern`, `items` and `properties`, and with a default's entries and members against them."""
    problems = []
    if 'pattern' in spec and not _regex_ok(spec['pattern']):
        problems.append(f'{where}: pattern {spec["pattern"]!r} is not a valid regular expression')
    items, members = spec.get('items'), spec.get('properties')
    if items is not None and not isinstance(items, dict):
        problems.append(f'{where}: items must be one schema (a mapping)')
        items = None
    if members is not None and not (isinstance(members, dict) and all(isinstance(m, dict) for m in members.values())):
        problems.append(f'{where}: properties must map each member to a schema')
        members = None
    known = CHECKS | NESTED | {'type', 'required', 'oneOf', 'anyOf'}
    for name, sub in ([('items', items)] if items else []) + list((members or {}).items()):
        if set(sub) - known:
            problems.append(f'{where}.{name}: unknown keys {sorted(set(sub) - known)}')
    entries = default if isinstance(default, list) and items else []
    for v in entries:
        if 'type' in items and not _type_ok(v, items['type']):
            problems.append(f'{where}: default {default!r} has entries that are not {items["type"]}s')
            break
        if isinstance(v, (int, float)) and ('minimum' in items and v < items['minimum']
                                            or 'maximum' in items and v > items['maximum']):
            problems.append(f'{where}: default entry {v} is outside its limits')
            break
    if isinstance(default, dict) and members is not None:
        if spec.get('additionalProperties') is False and set(default) - set(members):
            problems.append(f'{where}: default has unknown members {sorted(set(default) - set(members))}')
        for k, v in default.items():
            kind = members.get(k, {}).get('type')
            if kind and not _type_ok(v, kind):
                problems.append(f'{where}: default member {k} is not a {kind}')
    return problems


def schema(table: Dict[str, Any]) -> Dict[str, Any]:
    """nextflow_schema.json (JSON Schema draft 2020-12, as nf-schema 2 reads it): one $defs block per group."""
    defs = {}
    for group, block in table.items():
        props, required = {}, []
        for name, spec in block['settings'].items():
            p = param_name(group, name)
            nullable = spec.get('default') is None and not spec.get('required')   # "none" is a valid value
            prop = {'type': [spec['type'], 'null'] if nullable else spec['type'], 'description': spec['description']}
            if spec.get('default') is not None:
                prop['default'] = spec['default']
            for k in sorted((CHECKS | NESTED) & set(spec)):
                prop[k] = spec[k]
            if 'enum' in prop and isinstance(prop['type'], list):
                prop['enum'] = list(prop['enum']) + [None]
            props[p] = prop
            if spec.get('required'):
                required.append(p)
        defs[group] = {'title': block['title'], 'type': 'object', 'description': block['description'],
                       'properties': props}
        if required:
            defs[group]['required'] = required
    return {'$schema': 'https://json-schema.org/draft/2020-12/schema', '$id': SCHEMA_ID,
            'title': 'lipovseklab/qc-pipeline parameters',
            'description': ('Built from assets/settings.yaml by bin/helpers/build_schema.py; '
                            'edit that file, not this one.'),
            'type': 'object', '$defs': defs, 'allOf': [{'$ref': f'#/$defs/{g}'} for g in defs]}


def _show(value: Any) -> str:
    if value is None:
        return '–'
    return f'`{json.dumps(value) if isinstance(value, (list, dict, bool)) else value}`'


def docs(table: Dict[str, Any]) -> str:
    """docs/parameters.md: one table per group."""
    out = ['# Parameters', '',
           '<!-- Built from assets/settings.yaml by bin/helpers/build_schema.py. Edit that file, not this one. -->', '',
           'Every setting, by stage. Write the ones you change in your params file; the rest keep these defaults.', '']
    for group, block in table.items():
        out += [f'## {block["title"]}', '', block['description'], '', '| Parameter | Default | Description |',
                '|---|---|---|']
        for name, spec in block['settings'].items():
            limits = []
            if 'enum' in spec:
                limits.append('one of ' + ', '.join(f'`{v}`' for v in spec['enum']))
            if 'minimum' in spec:
                limits.append(f'≥ {spec["minimum"]}')
            if 'maximum' in spec:
                limits.append(f'≤ {spec["maximum"]}')
            text = spec['description'] + (f' ({"; ".join(limits)})' if limits else '')
            req = ' (required)' if spec.get('required') else ''
            out.append(f'| `{param_name(group, name)}`{req} | {_show(spec.get("default"))} | {text} |')
        out.append('')
    return '\n'.join(out)
