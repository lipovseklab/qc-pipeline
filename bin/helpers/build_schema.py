#!/usr/bin/env python3
"""Build the parameter schema and the parameters page from assets/settings.yaml.

  python bin/helpers/build_schema.py           # write assets/nextflow_schema_v2.json and docs/parameters.md
  python bin/helpers/build_schema.py --check   # exit 1 if either file is out of date (CI)

The v2 schema is written next to the v1 one until the stage skeleton (build step 2) switches main.nf over; then it
becomes nextflow_schema.json.
"""
import argparse
import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from core import settings  # noqa: E402

OUT = {'schema': settings.ROOT / 'assets' / 'nextflow_schema_v2.json', 'docs': settings.ROOT / 'docs' / 'parameters.md'}


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument('--check', action='store_true', help='only check that the files match the table')
    args = p.parse_args()
    table = settings.load()
    text = {'schema': json.dumps(settings.schema(table), indent=2, ensure_ascii=False) + '\n',
            'docs': settings.docs(table)}
    stale = [str(OUT[k].relative_to(settings.ROOT)) for k in OUT
             if not OUT[k].exists() or OUT[k].read_text() != text[k]]
    if args.check:
        if stale:
            sys.exit(f'Out of date (run python bin/helpers/build_schema.py): {", ".join(stale)}')
        print('schema and parameters page match assets/settings.yaml')
        return
    for k, path in OUT.items():
        path.write_text(text[k])
    print(f'wrote {", ".join(str(p.relative_to(settings.ROOT)) for p in OUT.values())}')


if __name__ == '__main__':
    main()
