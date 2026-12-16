"""CHANGELOG.md and the version in nextflow.config stay in step (Keep a Changelog 1.1.0, SemVer).

- A release version (no 'dev' suffix) has a heading '## [<version>] - YYYY-MM-DD' and a link line
  '[<version>]: https://github.com/lipovseklab/scstages/...' in the links block at the end of the file.
- On a tag push (CI, GITHUB_REF_TYPE=tag), the tag is v<version>.
- A dev version (e.g. 2.0.0dev) skips the heading check. On a tag push it fails: a tag needs a release version.
- '## [Unreleased]' should always be there: a warning only, since it may be left out just after a release.
"""
import os
import re
import warnings
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[2]
CHANGELOG = ROOT / 'CHANGELOG.md'


def manifest_version() -> str:
    text = (ROOT / 'nextflow.config').read_text()
    m = re.search(r"^\s*version\s*=\s*'([^']+)'", text, re.M)
    assert m, 'no manifest version in nextflow.config'
    return m.group(1)


def is_dev(version: str) -> bool:
    return 'dev' in version


def release_problems(changelog: str, version: str) -> list:
    """What CHANGELOG.md lacks for a release `version`; empty when it is complete."""
    v = re.escape(version)
    problems = []
    if not re.search(rf'^## \[{v}\] - \d{{4}}-\d{{2}}-\d{{2}}$', changelog, re.M):
        problems.append(f'no heading "## [{version}] - YYYY-MM-DD"')
    # the link line must be in the links block at the end: after the last heading
    last_heading = max((m.end() for m in re.finditer(r'^#+ .*$', changelog, re.M)), default=0)
    if not re.search(rf'^\[{v}\]: https://github\.com/lipovseklab/scstages/\S+$', changelog[last_heading:], re.M):
        problems.append(f'no link line "[{version}]: https://github.com/lipovseklab/scstages/..." at the end')
    return problems


def test_a_release_version_has_its_changelog_heading_and_link():
    version = manifest_version()
    if is_dev(version):
        pytest.skip(f'{version} is a dev version')
    assert release_problems(CHANGELOG.read_text(), version) == [], f'CHANGELOG.md for {version}'


def test_a_tag_push_matches_the_manifest_version():
    if os.environ.get('GITHUB_REF_TYPE') != 'tag':
        pytest.skip('not a tag push')
    version = manifest_version()
    assert not is_dev(version), f'tag {os.environ.get("GITHUB_REF_NAME")}: manifest.version {version} is a dev version'
    assert os.environ.get('GITHUB_REF_NAME') == f'v{version}', \
        f"tag {os.environ.get('GITHUB_REF_NAME')} does not match manifest.version {version} (expected v{version})"


def test_changelog_has_an_unreleased_heading():
    if not re.search(r'^## \[Unreleased\]', CHANGELOG.read_text(), re.M):
        warnings.warn('CHANGELOG.md has no "## [Unreleased]" heading (fine just after a release)', stacklevel=1)


def test_release_problems_finds_a_missing_heading_and_link():
    good = ('# Changelog\n\n## [Unreleased]\n\n## [2.0.0] - 2026-12-17\n\n### Added\n\n- x\n\n'
            '[unreleased]: https://github.com/lipovseklab/scstages/compare/v2.0.0...HEAD\n'
            '[2.0.0]: https://github.com/lipovseklab/scstages/releases/tag/v2.0.0\n')
    assert release_problems(good, '2.0.0') == []
    assert len(release_problems(good, '2.0.1')) == 2
    no_date = good.replace('## [2.0.0] - 2026-12-17', '## [2.0.0]')
    assert release_problems(no_date, '2.0.0') == ['no heading "## [2.0.0] - YYYY-MM-DD"']
    link_too_early = ('## [2.0.0] - 2026-12-17\n[2.0.0]: https://github.com/lipovseklab/scstages/x\n\n'
                      '## [1.0.0] - 2026-12-02\n')
    assert len(release_problems(link_too_early, '2.0.0')) == 1


def test_nf_core_yml_matches_the_manifest_version():
    m = re.search(r'^\s*version:\s*"?([^"\n]+?)"?\s*$', (ROOT / '.nf-core.yml').read_text(), re.M)
    assert m, 'no version in .nf-core.yml'
    assert m.group(1) == manifest_version(), '.nf-core.yml version differs from manifest.version in nextflow.config'
