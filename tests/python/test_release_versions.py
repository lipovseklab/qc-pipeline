"""The files that name the newest release agree with manifest.version (docs/reference/development.md, "Make a release").

For a release version (no 'dev' suffix):
- README.md: the quick start names v<version> (archive and `-r`), and no `<version>` placeholder is left; the
  reference under Citing names the version.
- CITATIONS.md: the reference under "How to cite scstages" names the version.
- CITATION.cff: `version` is the version; `date-released` is the date of the CHANGELOG.md heading.
A dev version skips these checks: between releases the files still name the last release.
The title of the reference is the same in CITATION.cff, CITATIONS.md and README.md (checked for every version).
"""
import re

import pytest

from test_changelog import CHANGELOG, ROOT, is_dev, manifest_version


def release_version() -> str:
    version = manifest_version()
    if is_dev(version):
        pytest.skip(f'{version} is a dev version')
    return version


def cff_field(name: str) -> str:
    m = re.search(rf'^{name}:\s*"?([^"\n]+)"?\s*$', (ROOT / 'CITATION.cff').read_text(), re.M)
    assert m, f'no {name} in CITATION.cff'
    return m.group(1).strip()


def test_readme_names_the_release():
    version = release_version()
    readme = (ROOT / 'README.md').read_text()
    assert '<version>' not in readme, 'README.md still has a <version> placeholder'
    assert f'refs/tags/v{version}.tar.gz' in readme, f'README.md quick start: archive of v{version}'
    assert f'-r v{version} ' in readme, f'README.md quick start: -r v{version}'
    assert f'Version {version}.' in readme, f'README.md Citing: Version {version}.'


def test_citations_reference_names_the_release():
    version = release_version()
    assert f'Version {version}.' in (ROOT / 'CITATIONS.md').read_text(), f'CITATIONS.md How to cite: Version {version}.'


def test_citation_cff_names_the_release_and_its_date():
    version = release_version()
    assert cff_field('version') == version, 'CITATION.cff version'
    m = re.search(rf'^## \[{re.escape(version)}\] - (\d{{4}}-\d{{2}}-\d{{2}})$', CHANGELOG.read_text(), re.M)
    assert m, f'no dated CHANGELOG.md heading for {version}'
    assert cff_field('date-released') == m.group(1), 'CITATION.cff date-released (the CHANGELOG.md heading date)'


def test_the_reference_title_is_the_same_everywhere():
    title = cff_field('title')
    for name in ['CITATIONS.md', 'README.md']:
        text = (ROOT / name).read_text()
        assert f'Lipovsek M. {title}. Version' in text, f'{name}: the reference title is not {title!r}'
