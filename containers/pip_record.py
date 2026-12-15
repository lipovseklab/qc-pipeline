"""Writes the pip record of the env it runs in (envs/<name>.pip.txt) to stdout.

The lines of `pip list --format=freeze` (name==version), but a package pip installed from an https URL as
name @ URL. `pip freeze --all` is no use here: it writes the packages conda installed as file:// paths of conda's
build machines. pip does not store a URL's #sha256=: add it to such a line in envs/<name>.pip.txt by hand.
Run it with the env's own Python, from containers/conda.def.
"""

import json
import subprocess
import sys
from importlib import metadata


def key(name):
    return name.lower().replace("_", "-")


urls = {}
for dist in metadata.distributions():
    url = json.loads(dist.read_text("direct_url.json") or "{}").get("url", "")
    if url.startswith("https://"):
        urls[key(dist.metadata["Name"])] = url
listed = subprocess.run(
    [sys.executable, "-m", "pip", "list", "--format=freeze"], capture_output=True, text=True, check=True
).stdout
for line in listed.splitlines():
    name = line.split("==")[0]
    print(f"{name} @ {urls[key(name)]}" if key(name) in urls else line)
