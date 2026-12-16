"""Code, messages and settings point only to doc pages that exist (pages move when the docs change)."""
import re
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
SITE = 'https://lipovseklab.github.io/scstages/'
SOURCES = ['bin', 'modules', 'subworkflows', 'conf', 'assets', 'examples', '.github', 'main.nf', 'nextflow.config',
           'README.md']
SUFFIXES = {'.py', '.R', '.nf', '.json', '.yaml', '.yml', '.j2', '.js', '.config', '.md'}
PAGE = re.compile(r'(?<![\w/.-])docs/[\w./-]+\.md')    # not inside another site's URL
URL = re.compile(re.escape(SITE) + r'([\w./-]*)')


def files():
    for name in SOURCES:
        path = ROOT / name
        yield from ([path] if path.is_file() else (p for p in path.rglob('*') if p.suffix in SUFFIXES and p.is_file()))


def test_every_doc_page_named_in_the_code_exists():
    missing = [f'{f.relative_to(ROOT)}: {m}' for f in files() for m in PAGE.findall(f.read_text(errors='ignore'))
               if not (ROOT / m).is_file()]
    assert not missing, missing


def site_path(match: str) -> str:
    """A site path without the full stop that may end its sentence, and without its slashes."""
    return match.rstrip('.').strip('/')


def has_page(path: str) -> bool:
    """A site path has a page: docs/<path>.md, or docs/<path>/index.md ('' = docs/index.md)."""
    return (path != '' and (ROOT / 'docs' / f'{path}.md').is_file()) or (ROOT / 'docs' / path / 'index.md').is_file()


def test_every_site_link_in_the_code_has_a_page():
    missing = [f'{f.relative_to(ROOT)}: {SITE}{m}' for f in files() for m in URL.findall(f.read_text(errors='ignore'))
               if not has_page(site_path(m))]
    assert not missing, missing


def test_the_patterns_skip_other_sites_and_sentence_ends():
    text = ('see docs/stages/clusters.md and https://github.com/nf-core/configs/blob/master/docs/ucl_myriad.md; '
            f'build it ({SITE}reference/resources/). Or see {SITE}reference/resources.')
    assert PAGE.findall(text) == ['docs/stages/clusters.md']
    assert [site_path(m) for m in URL.findall(text)] == ['reference/resources', 'reference/resources']
    assert has_page('reference/resources') and has_page('') and not has_page('reference/nothing')
