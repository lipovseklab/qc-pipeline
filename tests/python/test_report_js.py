"""The report scripts parse: `node --check` on each bin/reports/templates/*.js. A syntax error would only show in a
browser, as an empty report. Skipped where node is not installed (GitHub's runners have it)."""
import shutil
import subprocess
from pathlib import Path

import pytest

SCRIPTS = sorted((Path(__file__).resolve().parents[2] / 'bin' / 'reports' / 'templates').glob('*.js'))
NODE = shutil.which('node')


@pytest.mark.skipif(NODE is None, reason='node is not installed')
@pytest.mark.parametrize('script', SCRIPTS, ids=lambda p: p.name)
def test_report_script_parses(script):
    done = subprocess.run([NODE, '--check', str(script)], capture_output=True, text=True)
    assert done.returncode == 0, done.stderr


def test_there_are_scripts_to_check():
    assert len(SCRIPTS) >= 4
