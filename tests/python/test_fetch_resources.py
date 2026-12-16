"""bin/helpers/fetch_resources.py: the <file>.json record beside each reference file."""
import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / 'bin' / 'helpers'))
import fetch_resources as fr  # noqa: E402

ABC = 'edeaaff3f1774ad2888673770c6d64097e391bc362d7d6fb34982ddf0efd18cb'      # sha256 of b'abc\n'


def test_a_new_file_gets_its_source_time_and_sha256(tmp_path):
    fr.fetch(tmp_path / 'go.gmt', lambda tmp: Path(tmp).write_bytes(b'abc\n'), {'url': 'https://example.org/go.gmt'})
    rec = json.loads((tmp_path / 'go.gmt.json').read_text())
    assert rec['file'] == 'go.gmt' and rec['sha256'] == ABC and rec['source'] == {'url': 'https://example.org/go.gmt'}
    assert rec['fetched'].endswith('+00:00')


def test_a_file_already_there_gets_a_record_with_no_fetch_time(tmp_path):
    (tmp_path / 'go.gmt').write_bytes(b'abc\n')
    fr.fetch(tmp_path / 'go.gmt', lambda tmp: (_ for _ in ()).throw(AssertionError('no download')), {'url': 'u'})
    rec = json.loads((tmp_path / 'go.gmt.json').read_text())
    assert rec['fetched'] is None and rec['sha256'] == ABC and rec['source'] == fr.UNKNOWN


def test_a_record_with_another_sha256_is_replaced(tmp_path):
    (tmp_path / 'go.gmt').write_bytes(b'abc\n')
    (tmp_path / 'go.gmt.json').write_text('{"sha256": "0000", "fetched": "2026-12-01T09:30:00+00:00"}')
    fr.fetch(tmp_path / 'go.gmt', lambda tmp: None, {'url': 'u'})
    rec = json.loads((tmp_path / 'go.gmt.json').read_text())
    assert rec['sha256'] == ABC and rec['fetched'] is None and rec['source'].startswith('unknown')


def test_an_existing_record_is_kept(tmp_path):
    (tmp_path / 'go.gmt').write_bytes(b'abc\n')
    (tmp_path / 'go.gmt.json').write_text(f'{{"sha256": "{ABC}", "fetched": "2026-12-01T09:30:00+00:00"}}')
    fr.fetch(tmp_path / 'go.gmt', lambda tmp: None, {'url': 'u'})
    assert json.loads((tmp_path / 'go.gmt.json').read_text())['fetched'] == '2026-12-01T09:30:00+00:00'


def test_an_unreadable_record_is_written_again(tmp_path, caplog):
    (tmp_path / 'go.gmt').write_bytes(b'abc\n')
    for bad in ('{"sha256": ', '[1, 2]'):                     # cut off, and not an object
        (tmp_path / 'go.gmt.json').write_text(bad)
        fr.fetch(tmp_path / 'go.gmt', lambda tmp: None, {'url': 'u'})
        rec = json.loads((tmp_path / 'go.gmt.json').read_text())
        assert rec['sha256'] == ABC and rec['source'] == fr.UNKNOWN and rec['fetched'] is None
    assert 'cannot be read' in caplog.text
    assert [p.name for p in tmp_path.iterdir() if p.name.startswith('.')] == []      # no temporary file left
