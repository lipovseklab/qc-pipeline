"""The docs and the report Methods agree with the code.

The reports' Methods tabs read their numbers from the stage records (settings and code constants), and each report's
own tests check that text. This file checks the other side: where a docs page states a fixed rule, the number is the
code's constant; and where a docs page states a setting's default as a count, it names the setting on the same line,
so a reader can change it. The constants are read from the source files, so no stage module is imported.
"""
import ast
import re
from pathlib import Path

import pytest
import yaml

from core.settings import param_name

ROOT = Path(__file__).resolve().parents[2]
BIN = ROOT / 'bin'
DOCS = ROOT / 'docs'


def py_constant(path: str, name: str):
    """A module-level constant (NAME = literal) of a bin/ Python file."""
    for node in ast.parse((BIN / path).read_text()).body:
        if isinstance(node, ast.Assign) and any(isinstance(t, ast.Name) and t.id == name for t in node.targets):
            return ast.literal_eval(node.value)
    raise AssertionError(f'bin/{path}: no constant {name}')


def r_constant(name: str) -> float:
    """A number of bin/clusters_edger.R: `NAME <- 15` or `name = 0.1` inside NUCLEUS_FILTER."""
    text = (BIN / 'clusters_edger.R').read_text()
    m = re.search(rf'\b{re.escape(name)}\s*(?:<-|=)\s*([\d.]+)', text)
    assert m, f'bin/clusters_edger.R: no value for {name}'
    return float(m.group(1))


HALF = {'half': 0.5}

# (code value, docs page, pattern with the number(s) as groups, how to read a group)
STATED = [
    (lambda: py_constant('topometry.py', 'HALF_MIN_CELLS'), 'concepts/count-split.md',
     r'genes found in at least (\d+) nuclei of half A', int),
    (lambda: py_constant('programme_rules/k_rule.py', 'GAP_BINS'), 'stages/programmes.md',
     r'first run of (\d+) or more empty bins', int),
    (lambda: py_constant('programme_rules/k_rule.py', 'GAP_BINS'), 'concepts/choosing-k.md',
     r'first run of (\d+) or more empty bins', int),
    (lambda: py_constant('programme_rules/k_rule.py', 'HIST_BINS'), 'stages/programmes.md',
     r'\((\d+) bins, as the report draws them\)', int),
    (lambda: py_constant('programme_rules/k_rule.py', 'HIST_BINS'), 'concepts/choosing-k.md',
     r'\((\d+) bins, as the report draws them\)', int),
    (lambda: py_constant('programme_rules/k_rule.py', 'OUTLIER_SHARE'), 'stages/programmes.md',
     r'the cut would leave out (half) of the components', HALF.get),
    (lambda: py_constant('programme_rules/k_rule.py', 'OUTLIER_SHARE'), 'concepts/choosing-k.md',
     r'the cut would remove (half) of the components', HALF.get),
    (lambda: py_constant('programme_rules/membership.py', 'MIN_GROUPS'), 'concepts/interpreting-programmes.md',
     r'With fewer than (\d+) groups', int),
    (lambda: py_constant('reports/programmes_page.py', 'LOG2_PSEUDO'), 'stages/programmes-report.md',
     r'log2\(\(group mean \+ ([\d.]+)\)', float),
    (lambda: py_constant('reports/programmes_page.py', 'LOG2_CLIP'), 'stages/programmes-report.md',
     r'Colours end at ±(\d+)', int),
    (lambda: py_constant('communication.py', 'RANK_CUTOFF'), 'stages/communication.md',
     r'\| `rank` \| below ([\d.]+) \|', float),
    (lambda: py_constant('clusters.py', 'CHECK_MIN_NUCLEI'), 'concepts/estimating-dispersion.md',
     r'clusters with at least (\d+) nuclei in a replicate', int),
    (lambda: r_constant('SET_MIN'), 'stages/clusters.md', r'Gene sets of (\d+) to \d+ tested genes', float),
    (lambda: r_constant('SET_MAX'), 'stages/clusters.md', r'Gene sets of \d+ to (\d+) tested genes', float),
    (lambda: r_constant('min.prop'), 'stages/clusters.md', r'a gene is tested only if (\d+)% of the',
     lambda v: int(v) / 100),
]


@pytest.mark.parametrize('value, page, pattern, read', STATED,
                         ids=[f'{s[1]}: {s[2][:30]}' for s in STATED])
def test_docs_state_the_code_constant(value, page, pattern, read):
    text = re.sub(r'\s+', ' ', (DOCS / page).read_text())         # a sentence can wrap
    m = re.search(pattern, text)
    assert m, f'docs/{page}: the sentence {pattern!r} is gone; update this test with the new wording'
    assert read(m.group(1)) == value(), f'docs/{page} says {m.group(1)}, the code {value()}'


def setting_default(name: str):
    groups = yaml.safe_load((ROOT / 'assets' / 'settings.yaml').read_text())
    for group, spec in groups.items():
        for key, s in spec['settings'].items():
            if param_name(group, key) == name:
                return s['default']
    raise AssertionError(f'no setting {name} in assets/settings.yaml')


# settings whose default the docs give as a count: the number of what, as a pattern after the number
COUNTS = {'programmes_n_iters': r'(?:runs|times)', 'programmes_stride': r'factorisations',
          'communication_n_perms': r'permutations'}


@pytest.mark.parametrize('name, what', COUNTS.items())
def test_docs_name_the_setting_where_they_give_its_default(name, what):
    """'100 runs' must come with programmes_n_iters on the same line, so the reader knows it can change."""
    default = setting_default(name)
    number = rf'(?<![\d,.])(?:{default}|{default:,})(?![\d,.])'
    lines = [f'{p.relative_to(DOCS)}:{i}' for p in sorted(DOCS.rglob('*.md'))
             for i, line in enumerate(p.read_text().splitlines(), 1)
             if re.search(rf'{number}\)? {what}', line) and name not in line]
    assert lines == [], f'{name}: the default {default} without the setting name'
