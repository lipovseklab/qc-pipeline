# Communication stage

The communication stage finds ligand-receptor interactions between groups of labelled nuclei with LIANA+ (Dimitrov et
al. 2024, Nat Cell Biol 26:1613-1622, doi:10.1038/s41556-024-01469-w). It runs once per replicate, then counts in how
many replicates each interaction is found.

Like the clusters and programmes stages, it runs on the whole data and on each subset in `subsets`. Each of these is a
**scope**. A scope runs only when it has labels.

## Run it

1. Give the labels (see [Labels](#labels)): set `labels` for the whole data, or `labels` in a subset's entry.
2. Build the ligand-receptor resource once, on a machine with internet access, in the communication image, into the
   folder `resources_dir` names: `apptainer exec <container_dir>/communication.sif python
   bin/helpers/build_liana_resource.py --species <species> --out <resources_dir>/cellchat_connectome_<species>.csv.gz`
   (see [Resource](#resource)). Or set `communication_resource` to your own CSV. Without a resource, the run stops at
   launch.
3. Optional: set `communication_compare_within` to an obs column (for example age) when replicates of different
   conditions must not be compared with each other. A subset's own `compare_within` replaces it for that subset (an
   obs column, or null for none).
4. Optional: set `communication_adjacency` to a CSV of which groups touch, for caveat labels.
5. Run the pipeline with `stop: communication`. With `labels` set, communication is also the default last stage.
6. Open `communication/reports/communication_report.html` (or
   `communication_<subset>/reports/communication_report_<subset>.html`).

### Labels from a notebook

The stage reads labels from an obs column, so you can label clusters in a notebook and run only this stage:

1. Open the programmes AnnData (`programmes/anndatas/adata_programmes.h5ad`) in Jupyter.
2. Add a column with your labels, for example `cell_type`. For a subset, add `cell_type_<subset>`, or use the same
   column for every scope.
3. Save the AnnData under a new name. Keep the column as plain strings or a category, not the pandas `string` type.
4. Run with `start: communication`, `labels: cell_type` and the new AnnData as input.
   An outdir that holds an earlier run stops the run at launch: use a new `outdir`, add `-resume`, or set
   `overwrite: true`.

## Labels

| where | value | meaning |
|---|---|---|
| top-level `labels` | obs column, or CSV | the labels of the whole data |
| `labels` in a subset entry | obs column, or CSV | the labels of that subset only |

- A CSV has two columns: `barcode,label` (one row per nucleus) or `cluster,label` (one row per cluster). The top-level
  CSV names the whole data's clusters (`cluster`); a subset's own CSV names that subset's clusters
  (`cluster_<subset>`). A subset that uses the top-level CSV matches its nuclei by the whole data's clusters, so the
  CSV may name clusters the subset does not hold.
- A subset without its own `labels` uses the top-level `labels`. When that is a column, the stage first tries
  `<column>_<subset>`, then `<column>`.
- A subset with its own labels must have them. A subset that inherits labels and has none of its nuclei labelled is
  skipped with a warning.
- Nuclei without a label (empty or missing) are left out.

## How it works

**Prepare (once per scope):**

1. Keep the nuclei of the scope (`cluster[_<subset>]` has a label, or the subset rule).
2. Read the labels. A CSV is joined in as obs `label[_<subset>]`.
3. Count the nuclei of each group in each replicate. A group is **tested** in a replicate when it has at least
   `communication_min_nuclei` nuclei there (default 60).
4. List the replicates with at least 2 tested groups. Each of these gets its own LIANA+ run. There is no pooled run.

Without a replicate column, the whole scope is one run.

**Run (once per replicate):** LIANA+ `rank_aggregate` on log-normalised X, with the resource. It combines CellPhoneDB,
Connectome, log2FC, NATMI and SingleCellSignalR scores into two ranks with robust rank aggregation:

- `specificity_rank`: how specific the interaction is to this pair of groups;
- `magnitude_rank`: how strongly the groups express it.

A gene counts only when at least `communication_expr_prop` of the group's nuclei express it (default 0.05). The
permutation test uses `communication_n_perms` permutations and the run's seed.

**Edges (once per replicate):** an **edge** is an interaction that passes the edge rule.

| `communication_edges` | rule |
|---|---|
| `below_tie` (default) | `specificity_rank` below the tie value. Many interactions have a CellPhoneDB p-value of 0, so their specificity ranks tie at one value. The tie value is the most common `specificity_rank` among interactions with p = 0. An edge must rank better than this block. |
| `rank` | `specificity_rank` < 0.01 |

When a run has no tie (fewer than 2 interactions share a value), it uses the `rank` rule. The replicates table gives
the rule, the cut-off and the size of the tie for each run.

**Agreement:** for each interaction, the stage counts:

| column | what |
|---|---|
| `tested_in` | replicates that tested both groups (N) |
| `edge_in` | replicates where it is an edge (n of N) |
| `top_n_in` | replicates where it is in its pairing's top `communication_top_n` |

With `communication_compare_within`, N counts only replicates with the same value (for example the same age). An
interaction with N = 1 gets the label `not replicated`. Different conditions can have different numbers of
replicates: the counts always say "n of N", so a value with one replicate is never compared with a value with six.

**Caveats** are labels only; nothing is removed:

| caveat | when |
|---|---|
| `contact, not adjacent` | a contact-type interaction between groups the adjacency table calls `distant` |
| `type disputed` | the resource's databases disagree on contact or secreted |
| `connectomeDB rejected` | connectomeDB2020 excluded the pair after reading its papers |

The last two need the resource's `type check` and `connectomedb rejected` columns.

## Outputs

Each scope writes a folder: `communication/` for the whole data, `communication_<subset>/` for a subset. `<record>`
is `communication` or `communication_<subset>`.

| file | what |
|---|---|
| `anndatas/adata_<record>.h5ad` | the scope's AnnData, with `uns['<record>']` |
| `reports/communication_report[_<subset>].html` | the report: one self-contained page |
| `tables/interactions.csv.gz` | every interaction of every run: groups, ligand, receptor, ranks, edge, agreement, caveats, the resource's label columns |
| `tables/pairings.csv.gz` | per sender-receiver pairing and run: number of edges and weights |
| `tables/replicates.csv.gz` | per run: edge rule, cut-off, tie size, interactions, edges, groups tested |
| `tables/groups.csv.gz` | nuclei per group and replicate, and whether the group was tested |
| `tables/<record>.xlsx` | one tab of edges per sender group; an info tab |

Every table has a `subset` column first, so the tables of all scopes can be joined. In `interactions.csv.gz`,
`ligand` and `receptor` are the complexes (subunits joined by `_`); `ligand_subunit` and `receptor_subunit` name the
subunit LIANA+ took the expression values from.

The report has these tabs: Overview, Network (circle plot after CellChat), Heatmaps, Pathways (when the resource has a
`pathway` column), Dot plot, Table, Methods, Provenance and References. A list in the header chooses the replicate.
When the resource has a `type` column, a Type list in the header (all types, contact, secreted, ECM, other types,
no type) redraws every tab from the interactions of one type, as "research-backed only" does. Observed / expected is
then within that type. A resource without types (e.g. the LIANA+ consensus resource), or with only one type, gives no
Type list.

The Network tab shows each sender's strongest pairings by default. "Each receiver's strongest" shows the strongest
pairings into each receiver; its Receiver list shows one receiver, or all receivers.

## Remake the report

The report reads only the stage's outputs: the scope's AnnData (`anndatas/`) and its tables (`tables/`). To change
its display rules, make it again in the communication image. LIANA+ does not run again, so this takes seconds:

```bash
apptainer exec <container_dir>/communication.sif python bin/communication_report.py \
    --adata results/communication/anndatas/adata_communication.h5ad --tables results/communication/tables \
    --min-pathway 5 --top-pairs 12 --top-share 0.2 --top-n 20
```

| option | default | what |
|---|---|---|
| `--top-n` | the run's `communication_top_n` | rows per sender-receiver pairing in the table (`top_n_in` keeps the run's) |
| `--top-share` | 0.1 | the network: each sender's (or each receiver's) strongest share of pairings |
| `--min-pathway` | 10 | pathways listed: at least this many edges |
| `--top-pairs` | 8 | ligand-receptor pairs listed under a pathway |

For a subset, add `--scope <subset>` and use its folder (`communication_<subset>/`). In a notebook (Python, with the
pipeline's `bin/` on the path), `reports.communication_page.build_payload(adata, tables, record, top_n, ...)` returns
every number the plots use, and the tables are plain CSV files.

## Start at communication

With `start: communication`, the input AnnData must have:

- log-normalised counts in X (normalise_total, then natural log1p);
- the labels of each scope that runs (an obs column, or a CSV);
- `cluster[_<subset>]` for each subset, or a subset rule (`column` and `values`, or `where`).

The contract check names anything that is missing before a task runs.

## Settings

See the Communication section of the [Settings page](reference/settings.md).

## Resource

The stage needs a CSV with `ligand` and `receptor` columns. Complex subunits are joined by `_` (for example
`Tgfbr1_Tgfbr2`). Every other column is an optional label: it is copied into the tables and the report.

The pipeline's resource joins CellChatDB v2 and connectomeDB2020 (duplicates removed), with location labels from
OmniPath. Build it once with `bin/helpers/build_liana_resource.py --species <species>`, on a machine with internet
access. It writes `cellchat_connectome_<species>.csv.gz`, the file the species file names, into the pipeline's
`assets/resources` (`--out` puts it in your `resources_dir` instead), and a JSON file next to it with the sources, versions and the sha256 of every input. A first build takes about 4 minutes (most of
it PubMed queries); a rebuild from the saved downloads (`--cache-dir`, default `assets/resources/build_cache`) takes
about 15 seconds. Everything the helper needs is in the communication image (liana, omnipath, requests, openpyxl
and rdata, which reads CellChatDB's R data file without R). Other species: `--species` with an HCOP species name (for
example chicken); the gene names are translated from human with HCOP orthologs.

| column | what |
|---|---|
| `in` | the databases that list the pair (`CellChatDB v2`, `connectomeDB2020`); the report cites them |
| `pathway` | the signalling pathway; with it, the report has a Pathways tab |
| `type` | contact or secreted, for the caveats |
| `ligand location`, `receptor location` | from OmniPath (`location source`) |
| `receptor class` | `uptake` for receptors that take the ligand up (for example lipoprotein receptors) |

Other species: build the resource with the helper and HCOP orthologs (for example chicken), or give your own CSV in
`communication_resource` (for example mosquito, which HCOP does not cover).

## Resources (compute)

| job | size |
|---|---|
| `communication_prepare`, `communication_run`, `communication_finish` | `process_medium` |
| `communication_report` | `process_low` |

A job that stops for memory or time runs once more, with twice the memory and time.

## Reference data and licences

The resource file is not part of this repository. It is built from:

| database | licence | academic | commercial |
|---|---|---|---|
| CellChatDB v2 | GPL-3.0 | yes | yes |
| connectomeDB2020 | CC BY 4.0 | yes | yes |
| OmniPath location labels | each source keeps its own licence | yes | not all: 5 sources are CC BY-NC, 1 has no licence |
| HCOP (other species) | CC0 (HGNC data) | yes | yes |

The built file is a modified copy of CellChatDB, so it is released under GPL-3.0, with the date and the build
script. Its location labels use every OmniPath source, some of which do not allow commercial use. For a
commercial-use resource, build it with `bin/helpers/build_liana_resource.py --commercial-location-sources`. The pipeline code stays MIT. See the licence table in the [README](../README.md#license).
