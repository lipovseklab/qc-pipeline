"""bin/core/settings.py and bin/helpers/build_schema.py: one settings table, the schema and the parameters page."""
import copy
import subprocess
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / 'bin'))
from core import settings  # noqa: E402

TABLE = settings.load()


def test_the_table_is_valid_and_names_are_flat():
    names = [p for _, p, _ in settings.params(TABLE)]
    assert len(names) == len(set(names))
    assert settings.param_name('run', 'seed') == 'seed'
    assert settings.param_name('qc', 'min_genes') == 'qc_min_genes'
    assert settings.param_name('cellbender', 'cellbender') == 'cellbender'
    assert 'outliers_nmads' in names and 'programmes_k_step' in names


def test_decided_defaults():
    """Defaults decided for v2 (docs/v2-settings-audit.md): a change here is a change of results."""
    d = {p: s.get('default') for _, p, s in settings.params(TABLE)}
    assert d['seed'] == 444 and d['species'] == 'mouse'
    assert (d['outliers_nmads'], d['outliers_reads_max'], d['outliers_mito_max'], d['outliers_rrna_max']) == \
        (4, 75000, 1, 3)
    assert d['outliers_transform'] == 'log1p' and d['outliers_ambient_max'] == 0.5
    assert d['qc_leiden'] == 'igraph' and d['qc_basis'] == 'auto'
    assert d['programmes_k_step'] == 10


@pytest.mark.parametrize('edit, message', [
    (lambda t: t['outliers']['settings']['nmads'].update(default='four'), "'four' is not of type 'number'"),
    (lambda t: t['outliers']['settings']['nmads'].update(default=-1), 'less than the minimum'),
    (lambda t: t['qc']['settings']['leiden'].update(default='louvain'), 'is not one of'),
    (lambda t: t['qc']['settings']['leiden'].pop('description'), 'no description'),
    (lambda t: t['qc']['settings']['leiden'].pop('default'), 'no default'),
    (lambda t: t['qc']['settings']['leiden'].update(typo=1), 'unknown keys'),
    (lambda t: t['qc']['settings']['leiden'].update(pattern='^good$'), "does not match '\\^good\\$'"),
    (lambda t: t['qc']['settings']['resolutions'].update(default=['a']), "'a' is not of type 'number'"),
    (lambda t: t['outliers']['settings']['metrics']['default'].update(umis='x'), "'umis' was unexpected"),
    (lambda t: t['run']['settings'].update(qc_leiden={'type': 'string', 'default': None, 'description': 'x'}),
     'same parameter name'),
])
def test_check_finds_problems(edit, message):
    t = copy.deepcopy(TABLE)
    edit(t)
    with pytest.raises(ValueError, match=message):
        settings.check(t)


def test_schema_allows_none_where_the_default_is_none():
    s = settings.schema(TABLE)
    props = {k: v for block in s['$defs'].values() for k, v in block['properties'].items()}
    assert props['stop']['type'] == ['string', 'null'] and None in props['stop']['enum']
    assert props['seed'] == {'type': 'integer', 'description': props['seed']['description'], 'default': 444,
                             'minimum': 0}
    assert s['$defs']['run']['required'] == ['input']
    assert [a['$ref'] for a in s['allOf']] == [f'#/$defs/{g}' for g in TABLE]


def test_generated_files_are_up_to_date():
    """assets/nextflow_schema_v2.json and docs/parameters.md match assets/settings.yaml."""
    r = subprocess.run([sys.executable, str(ROOT / 'bin' / 'helpers' / 'build_schema.py'), '--check'],
                       capture_output=True, text=True)
    assert r.returncode == 0, r.stderr + r.stdout


def test_list_entries_and_object_members_reach_the_schema():
    s = settings.schema(TABLE)
    props = {k: v for block in s['$defs'].values() for k, v in block['properties'].items()}
    assert props['programmes_k']['items'] == {'type': 'integer', 'minimum': 2}
    assert props['subsets']['items']['required'] == ['name']
    assert props['outliers_metrics']['additionalProperties'] is False


@pytest.mark.parametrize('edit, message', [
    (lambda t: t['qc']['settings']['leiden'].update(pattern='^[a-'), "is not a 'regex'"),
    (lambda t: t['qc']['settings']['resolutions'].update(items=[{'type': 'number'}]), 'schema error at items'),
    (lambda t: t['programmes']['settings']['k_rule_reproducibility'].update(default=[0.8, 1.5]),
     'greater than the maximum'),
    (lambda t: t['programmes']['settings']['k'].update(items={'type': 'integer', 'minimun': 2}),
     'unknown schema keywords'),
    (lambda t: t['outliers']['settings']['metrics']['default'].update(reads=3), "3 is not of type 'string'"),
])
def test_nested_schema_problems_are_listed(edit, message):
    t = copy.deepcopy(TABLE)
    edit(t)
    with pytest.raises(ValueError, match=message):
        settings.check(t)
