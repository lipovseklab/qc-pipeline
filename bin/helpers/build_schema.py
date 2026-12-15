#!/usr/bin/env python3
"""Build the parameter schema and the Settings page from assets/settings.yaml.

  python bin/helpers/build_schema.py           # write the three files below
  python bin/helpers/build_schema.py --check   # exit 1 if any of them is out of date (pytest runs this)

It writes nextflow_schema.json (checked by nf-schema before a run), conf/params.config (the defaults, included
by nextflow.config) and docs/reference/settings.md (the Settings page). All three come from assets/settings.yaml,
so a default, its limits and its description are written in one place only.
"""
import argparse
import json
import logging
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from core import settings  # noqa: E402
from core.log import setup_logging  # noqa: E402

log = logging.getLogger('build_schema')

OUT = {'schema': settings.ROOT / 'nextflow_schema.json', 'config': settings.ROOT / 'conf' / 'params.config',
       'docs': settings.ROOT / 'docs' / 'reference' / 'settings.md'}


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument('--check', action='store_true', help='only check that the files match the table')
    args = p.parse_args()
    table = settings.load()
    text = {'schema': json.dumps(settings.schema(table), indent=2, ensure_ascii=False) + '\n',
            'config': settings.config(table), 'docs': settings.docs(table)}
    stale = [str(OUT[k].relative_to(settings.ROOT)) for k in OUT
             if not OUT[k].exists() or OUT[k].read_text() != text[k]]
    if args.check:
        if stale:
            sys.exit(f'Out of date (run python bin/helpers/build_schema.py): {", ".join(stale)}')
        log.info('schema, params.config and Settings page match assets/settings.yaml')
        return
    for k, path in OUT.items():
        path.write_text(text[k])
    log.info(f'wrote {", ".join(str(p.relative_to(settings.ROOT)) for p in OUT.values())}')


if __name__ == '__main__':
    setup_logging()
    main()
