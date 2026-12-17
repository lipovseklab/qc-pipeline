"""The v2 settings table (assets/settings.yaml): load it, and build nextflow_schema.json and
docs/reference/settings.md from it.

Parameter names are flat, as nf-core pipelines use them: `<group>_<name>` (e.g. `qc_min_genes`), except the `run`
group, whose names stay as they are (`input`, `seed`). A setting whose name already starts with its group keeps that
name (`cellbender` in the cellbender group).
"""
from __future__ import annotations

import json
from pathlib import Path
from typing import Any, Dict, Iterator, Tuple

import jsonschema
import yaml

ROOT = Path(__file__).resolve().parents[2]
TABLE = ROOT / 'assets' / 'settings.yaml'
TYPES = {'string', 'integer', 'number', 'boolean', 'array', 'object'}
CHECKS = {'minimum', 'maximum', 'exclusiveMinimum', 'exclusiveMaximum', 'enum', 'pattern', 'format', 'minItems',
          'maxItems', 'errorMessage'}       # errorMessage: nf-schema's own message for a value the checks refuse
NESTED = {'items', 'properties', 'additionalProperties'}   # JSON Schema for list entries and object members
# every JSON Schema keyword the table may use, at any depth (anything else is taken for a typo)
KEYWORDS = CHECKS | NESTED | {'type', 'description', 'default', 'required', 'oneOf', 'anyOf', 'allOf', 'not',
                              'minItems', 'maxItems', 'minProperties', 'maxProperties', 'exclusiveMinimum',
                              'exclusiveMaximum'}
FORMATS = {'file-path', 'directory-path'}
SCHEMA_ID = 'https://raw.githubusercontent.com/lipovseklab/scstages/v2/nextflow_schema.json'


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


def check(table: Dict[str, Any]) -> None:
    """Stop with every problem in the table at once.

    The table's own shape is checked here (groups, types, descriptions, defaults, duplicate names); each setting's
    schema and default are then checked with jsonschema, the same rules nf-schema applies to a run's params, so a
    default can never fail its own schema.
    """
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
        if spec.get('type') not in TYPES:
            problems.append(f'{where}: type {spec.get("type")!r} is not one of {sorted(TYPES)}')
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
        problems += _schema_problems(where, _property(spec))
    if problems:
        raise ValueError('settings table: ' + '; '.join(problems))


def _schema_problems(where: str, prop: Dict[str, Any]) -> list:
    """Problems with one setting's schema (e.g. a bad pattern or nested type) and with its default against it."""
    validator = jsonschema.Draft202012Validator
    checker = validator.FORMAT_CHECKER          # also checks that every `pattern` is a valid regular expression
    try:
        validator.check_schema(prop, format_checker=checker)
    except jsonschema.SchemaError as e:
        path = '.'.join(str(x) for x in e.path)
        return [f'{where}: schema error{" at " + path if path else ""}: {e.message}']
    typos = sorted(set(_keywords(prop)) - KEYWORDS)       # JSON Schema ignores unknown keywords, e.g. `minimun`
    if typos:
        return [f'{where}: unknown schema keywords {typos}']
    if prop.get('default') is None:
        return []
    errors = sorted(validator(prop, format_checker=checker).iter_errors(prop['default']), key=str)
    return [f'{where}: default {prop["default"]!r}: {e.message}' for e in errors]


def _keywords(node: Any) -> Iterator[str]:
    """Every keyword used in a schema, nested ones included (member names under `properties` are not keywords)."""
    if not isinstance(node, dict):
        return
    for k, v in node.items():
        yield k
        if k == 'properties' and isinstance(v, dict):
            for member in v.values():
                yield from _keywords(member)
        elif k in ('items', 'not', 'additionalProperties'):
            yield from _keywords(v)
        elif k in ('oneOf', 'anyOf', 'allOf') and isinstance(v, list):
            for branch in v:
                yield from _keywords(branch)


def _property(spec: Dict[str, Any]) -> Dict[str, Any]:
    """One setting as a JSON Schema property. A setting with no default and not required also accepts null."""
    nullable = spec.get('default') is None and not spec.get('required')
    prop = {'type': [spec['type'], 'null'] if nullable else spec['type'],
            'description': plain_text(spec.get('description', ''))}
    if spec.get('default') is not None:
        prop['default'] = spec['default']
    for k in sorted((CHECKS | NESTED) & set(spec)):
        prop[k] = spec[k]
    if 'enum' in prop and nullable:
        prop['enum'] = list(prop['enum']) + [None]
    return prop


def schema(table: Dict[str, Any]) -> Dict[str, Any]:
    """nextflow_schema.json (JSON Schema draft 2020-12, as nf-schema 2 reads it): one $defs block per group."""
    defs = {}
    for group, block in table.items():
        props = {param_name(group, name): _property(spec) for name, spec in block['settings'].items()}
        required = [param_name(group, n) for n, spec in block['settings'].items() if spec.get('required')]
        defs[group] = {'title': block['title'], 'type': 'object', 'description': plain_text(block['description']),
                       'properties': props}
        if required:
            defs[group]['required'] = required
    return {'$schema': 'https://json-schema.org/draft/2020-12/schema', '$id': SCHEMA_ID,
            'title': 'lipovseklab/scstages parameters',
            'description': ('Built from assets/settings.yaml by bin/helpers/build_schema.py; '
                            'edit that file, not this one.'),
            'type': 'object', '$defs': defs, 'allOf': [{'$ref': f'#/$defs/{g}'} for g in defs]}


def _groovy(value: Any) -> str:
    """A default as a Nextflow config literal: null, true/false, numbers, quoted text, [lists] and [key: value] maps."""
    if value is None:
        return 'null'
    if isinstance(value, bool):
        return 'true' if value else 'false'
    if isinstance(value, (int, float)):
        return repr(value)
    if isinstance(value, list):
        return '[' + ', '.join(_groovy(v) for v in value) + ']'
    if isinstance(value, dict):
        return '[' + ', '.join(f'{k}: {_groovy(v)}' for k, v in value.items()) + ']'
    return "'" + str(value).replace('\\', '\\\\').replace("'", "\\'") + "'"


def config(table: Dict[str, Any]) -> str:
    """conf/params.config: every setting's default, so nextflow.config never repeats a default by hand."""
    out = ['// Built from assets/settings.yaml by bin/helpers/build_schema.py. Edit that file, not this one.', '',
           'params {']
    for group, block in table.items():
        out.append(f'    // {block["title"]}')
        width = max(len(param_name(group, n)) for n in block['settings'])
        for name, spec in block['settings'].items():
            out.append(f'    {param_name(group, name):<{width}} = {_groovy(spec.get("default"))}')
        out.append('')
    out[-1] = '}'
    return '\n'.join(out) + '\n'


def _show(value: Any) -> str:
    if value is None:
        return '–'
    return f'`{json.dumps(value) if isinstance(value, (list, dict, bool)) else value}`'


def _range(spec: Dict[str, Any]) -> str:
    """The limits of a number as the Settings page writes them: '(0–1)' for a range (a closed one, or ≥ a and < b),
    '(≥ 1)' or '(> 0)' for a single bound. Empty without limits."""
    low = spec.get('minimum')
    high = spec.get('maximum', spec.get('exclusiveMaximum'))
    if low is not None and high is not None:
        return f'({low}–{high})'
    for k, sign in (('minimum', '≥'), ('exclusiveMinimum', '>'), ('maximum', '≤'), ('exclusiveMaximum', '<')):
        if k in spec:
            return f'({sign} {spec[k]})'
    return ''


def plain_text(description: str) -> str:
    """A description for the schema (and so the command-line help): the page's line breaks become spaces."""
    return description.replace('<br>', ' ')


def docs(table: Dict[str, Any]) -> str:
    """docs/reference/settings.md: one table per group (Setting, Default, Description)."""
    required = [param_name(g, n) for g, b in table.items() for n, spec in b['settings'].items() if spec.get('required')]
    if len(required) == 1:
        req = f'Only `{required[0]}` is required. Every other setting is optional.'
    else:
        req = 'Required: ' + ', '.join(f'`{r}`' for r in required) + '. Every other setting is optional.'
    out = ['# Settings', '',
           '<!-- Built from assets/settings.yaml by bin/helpers/build_schema.py. Edit that file, not this one. -->', '',
           '<div class="cols-settings" markdown>', '',
           'This page gives the default of every setting, by stage. The pipeline uses these defaults unless you change '
           'them in', 'your params file.', '', req, '']
    for group, block in table.items():
        out += [f'## {block["title"]}', '', block['description'], '', '| Setting | Default | Description |',
                '|---|---|---|']
        for name, spec in block['settings'].items():
            limits = _range(spec)
            # a blank line between the paragraphs of a cell
            text = spec['description'].replace('<br>', '<br><br>') + (f' {limits}' if limits else '')
            out.append(f'| `{param_name(group, name)}` | {_show(spec.get("default"))} | {text} |')
        out.append('')
    return '\n'.join(out + ['</div>', ''])
