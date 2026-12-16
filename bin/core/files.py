"""Writing a file so that it is either complete or not there (used by the helpers that download reference files)."""
import os
import tempfile
from pathlib import Path


def write_atomically(path: Path, write) -> None:
    """Call `write(temporary path)`, then rename the result to `path`, so an interrupted write leaves no partial file
    that looks complete. The temporary file is hidden, in the same folder, and keeps the suffixes of `path` (pandas
    picks the compression from them)."""
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    fd, tmp = tempfile.mkstemp(dir=path.parent, prefix=f'.{path.name}.', suffix=''.join(path.suffixes))
    os.close(fd)
    try:
        write(tmp)
        # mkstemp makes the file readable by its owner only; give it the usual mode (0666 minus the umask), so other
        # accounts on a shared filesystem can read it
        umask = os.umask(0)
        os.umask(umask)
        os.chmod(tmp, 0o666 & ~umask)
        os.replace(tmp, path)
    finally:
        if os.path.exists(tmp):
            os.unlink(tmp)
