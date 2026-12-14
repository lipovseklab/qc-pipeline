"""One logging set-up for every script: `{asctime} {levelname} {message}` on stderr.

The rule (every script and library):
- stdout is for data another program reads (e.g. cellbender_batches.py prints the batch names Nextflow reads).
- Everything else is a log record: INFO for what was done and how many, WARNING when the run goes on but the user
  should look, ERROR (then exit 1) when the run cannot go on. Nextflow keeps stderr in each task's .command.err.
- Library code (core, reports, programme_rules) only calls logging.getLogger(__name__); the script sets the format.
"""
import logging

FORMAT = '{asctime} {levelname} {message}'


def setup_logging(level: int = logging.INFO) -> None:
    """Send log records to stderr in the pipeline's format; call once, in the script's `if __name__ == '__main__'`."""
    handler = logging.StreamHandler()
    handler.setFormatter(logging.Formatter(FORMAT, style='{'))
    logging.basicConfig(level=level, handlers=[handler], force=True)
