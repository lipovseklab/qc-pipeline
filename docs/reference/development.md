# Development and testing

This page is for people who change the pipeline. This includes the tests, the test data, the pipeline's settings, and
the docs.

## Layout

The layout follows nf-core conventions:

| Path | Holds |
|---|---|
| `main.nf` | the stage chain: checks, provenance, then one subworkflow per stage |
| `subworkflows/local/stage_<stage>/` | one subworkflow per stage |
| `subworkflows/local/utils_pipeline/`, `provenance/` | shared Groovy functions: launch checks, stage order, and provenance |
| `modules/local/<stage>_<step>/` | one process per step |
| `bin/` | the scripts the processes run, named `<stage>_<function>` or `<stage>.py <step>` |
| `bin/core/`, `bin/reports/`, `bin/programme_rules/` | shared Python packages: shared code, the HTML reports, and the programmes rules |
| `bin/helpers/` | scripts run by hand: `setup.sh`, `setup-containers.sh`, `fetch_resources.py`, `build_liana_resource.py`, and `build_schema.py` |
| `assets/` | the settings table (`settings.yaml`), the column glossary, the samplesheet schema, and the species files |
| `conf/` | task sizes (`base.config`), profiles, and the generated defaults (`params.config`) |
| `containers/`, `envs/` | the image recipe, the licence script, and the environment and lock files |
| `pyproject.toml` | pytest and ruff settings |
| `tests/` | nf-test (`main.nf.test`), Python tests (`tests/python/`), and test data (`tests/data/`) |
| `docs/`, `zensical.toml`, `includes/` | this site |

`nf-core pipelines lint` is not part of CI yet: nf-core tools 4.1.0 stops on list and map settings. CI runs
`nextflow lint` and ruff instead.

## Run the tests

1. Run the stub tests. They need no containers and no data:

    ```bash
    nf-test test tests/
    ```

2. Check the Nextflow syntax (Nextflow 25.04 or later):

    ```bash
    nextflow lint . -exclude nf-test.config
    ```

3. Install the Python test packages once, then run the Python tests:

    ```bash
    pip install -r tests/python/requirements.txt
    pytest
    ```

4. Check the Python style with the ruff version that CI uses: `pip install ruff==0.17.7`, then `ruff check .`

CI runs all four on every pull request (`.github/workflows/ci.yml`). R tests run only where `Rscript` has edgeR, or
with `RSCRIPT=<path>`. CI's Python job skips them.

The report scripts (`bin/reports/templates/*.js`) are checked with `node --check` (`tests/python/test_report_js.py`).
A syntax error there only shows in a browser, as an empty report. The test is skipped where `node` is not installed.
CI's runners have it.

For an end-to-end check, run the `test` profile with real images, to `programmes` (see [First run](../first-run.md)).

## Test data

`tests/data/adata_test.h5ad` comes from a public dataset:

> Parse Biosciences, *Performance of Evercode™ WT in Mouse Lymph Node Nuclei* (Evercode WT v2, split-pipe v1.0.5),
> <https://www.parsebiosciences.com/datasets/performance-of-evercode-wt-in-mouse-lymph-node-nuclei/>, licensed
> [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/).

Changes from the source:

- 600 randomly selected nuclei from the dataset, split into two pseudo-plates (`plate1`, `plate2`) and four pseudo-samples.
- Genes not detected in those nuclei are dropped (mitochondrial genes kept).
- 3,000 simulated empty droplets (10–100 counts, drawn from the summed profile of all nuclei). The download holds
  called nuclei only.
- Details are in `adata.uns['test_data']`.

Samplesheets:

| File | Replicate column | Tests |
|---|---|---|
| `samplesheet.csv` | none | the nucleus-level cluster tests |
| `samplesheet_replicate.csv` | the pseudo-sample | the pseudobulk (paired) cluster tests |

To rebuild the test data (downloads about 310 MB once, and checks the pinned sha256 of each file):

```bash
python tests/data/make_test_data.py --download-dir <folder>
```

## Add or change a pipeline setting

This section is for adding a setting to the pipeline, or changing its name, type, default, or description. To
change a value for your own run, write it in your params file instead (see [Settings](settings.md)).

Every pipeline setting is defined in one file, `assets/settings.yaml`. Do not edit the files made from it.

1. Edit `assets/settings.yaml`: type, default, checks, and a one-sentence description.
2. Rebuild the generated files:

    ```bash
    python bin/helpers/build_schema.py
    ```

    It writes `nextflow_schema.json`, `conf/params.config`, `docs/reference/settings.md`, and
    `docs/reference/columns.md`.

3. Commit `settings.yaml` and the generated files together. `build_schema.py --check` (run by pytest and the docs build)
   fails if they differ.

Setting names are flat: `<stage>_<name>` (`qc_min_genes`). Run settings have no prefix (`seed`, `species`).

## Branches

- `dev`: the work in progress. Open each pull request into `dev`. Squash merge is fine.
- `main`: releases only. A release is a pull request from `dev` into `main`, merged with a **merge commit** (not
  squash), so that `dev` and `main` keep the same history.
- The documentation site deploys from `main`, so it always shows the latest release.
- CI runs on every pull request, on `main` and on each `v*` tag.

## Make a release

1. In `CHANGELOG.md`, rename `## [Unreleased]` to `## [<version>] - <YYYY-MM-DD>`. Add a new, empty
   `## [Unreleased]` above it.
2. Sort the items into `Added`, `Changed`, `Deprecated`, `Removed`, `Fixed`, and `Security`. Leave out the empty ones.
3. Add the version link at the end of the file:
   `[<version>]: https://github.com/lipovseklab/scstages/compare/v<previous>...v<version>`.
4. Set the same version, without `dev`, in `manifest.version` in `nextflow.config` and in `version` in
   `.nf-core.yml`.
5. Set the version in the places that name the newest release:
    - `README.md`: the quick start (`refs/tags/v<version>.tar.gz` and `-r v<version>`) and the reference under
      Citing.
    - `CITATIONS.md`: the reference under "How to cite scstages" (the Citations page includes it).
    - `CITATION.cff`: `version` and `date-released` (the date of the `CHANGELOG.md` heading).
6. Open a pull request from `dev` into `main` and merge it with a merge commit.
7. Push the tag `v<version>` on that merge commit. Then create the GitHub release from the tag, with the release
   notes.

CI checks that the version, its dated heading and link line in `CHANGELOG.md`, and the tag agree
(`tests/python/test_changelog.py`). It also checks that the README, `CITATIONS.md` and `CITATION.cff` agree
(`tests/python/test_release_versions.py`).
A development version (for example `2.0.1dev`) skips the checks.
After a release, set `manifest.version` and `.nf-core.yml` on `dev` to the next version with `dev` (for example
`2.0.1dev`). Runs from `dev` then do not record the release version.

During development, add each user-facing change under `## [Unreleased]` in the same pull request as the change:
one short line in plain words that says what a user notices, with a link to the docs page for details
([Keep a Changelog](https://keepachangelog.com/en/1.1.0/)).

## Change an image

See [Containers](containers.md#for-maintainers-change-an-image).

## Change the docs

1. Install Zensical once: `pip install zensical`.
2. Preview the site while you edit, at <http://localhost:8000>:

    ```bash
    zensical serve
    ```

3. Check that every page builds, with no broken links:

    ```bash
    zensical build --clean --strict
    ```

The site is published from `main` by `.github/workflows/docs.yml`.
