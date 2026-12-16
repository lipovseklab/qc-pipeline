"""Code, messages and settings point only to doc pages that exist (pages move when the docs change)."""
import re
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
SITE = 'https://lipovseklab.github.io/scstages/'
SOURCES = ['bin', 'modules', 'subworkflows', 'conf', 'assets', 'examples', '.github', 'main.nf', 'nextflow.config',
           'README.md']
SUFFIXES = {'.py', '.R', '.nf', '.json', '.yaml', '.yml', '.j2', '.js', '.config', '.md'}
PAGE = re.compile(r'docs/[\w./-]+\.md')
URL = re.compile(re.escape(SITE) + r'([\w./-]*)')


def files():
    for name in SOURCES:
        path = ROOT / name
        yield from ([path] if path.is_file() else (p for p in path.rglob('*') if p.suffix in SUFFIXES and p.is_file()))


def test_every_doc_page_named_in_the_code_exists():
    missing = [f'{f.relative_to(ROOT)}: {m}' for f in files() for m in PAGE.findall(f.read_text(errors='ignore'))
               if not (ROOT / m).is_file()]
    assert not missing, missing


def test_every_site_link_in_the_code_has_a_page():
    def page(path):                                    # site path -> its markdown page ('' = docs/index.md)
        path = path.strip('/')
        return ROOT / 'docs' / (f'{path}.md' if path else 'index.md')
    missing = [f'{f.relative_to(ROOT)}: {SITE}{m}' for f in files() for m in URL.findall(f.read_text(errors='ignore'))
               if not (page(m).is_file() or (ROOT / 'docs' / m.strip('/') / 'index.md').is_file())]
    assert not missing, missing
