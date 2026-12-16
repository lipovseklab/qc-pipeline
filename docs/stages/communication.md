# Communication

The communication stage finds ligand–receptor interactions between groups of nuclei that you label. It runs LIANA+
once per replicate, if available. Then it counts in how many replicates each interaction is found (replicate
agreement, "n of N").

- Each scope (the whole data and each subset) runs only when it has labels.
- How the labels work: [Your own labels](../your-data.md#5-your-own-labels).
- Why replicates matter: [Replicates](../concepts/replicates.md).

## Tools used

This stage would not be possible without LIANA+. Please cite it when you use the results
([Citations](../citations.md)).

| Package | What it does here | Version | Licence |
|---|---|---|---|
| [LIANA+](https://liana-py.readthedocs.io) | scores and ranks the interactions (`rank_aggregate`) | 2.1.2 | BSD-3-Clause |

The stage also uses [omnipath](https://github.com/saezlab/omnipath) 1.0.12 (resource build: location labels and
references), [rdata](https://github.com/vnmabus/rdata) 1.1.0 (reads the CellChatDB R data file, without R),
[Scanpy](https://scanpy.readthedocs.io) 1.12.5, [anndata](https://anndata.readthedocs.io) 0.13.5,
[NumPy](https://numpy.org) 2.4.2, [pandas](https://pandas.pydata.org) 2.3.3, and [Plotly](https://plotly.com/python/)
7.2.0, [Jinja](https://jinja.palletsprojects.com) 3.1.6 and [openpyxl](https://openpyxl.readthedocs.io) 3.1.5 for the
report and the Excel workbook. Each report's Provenance tab gives the versions of your run.

The resource joins two databases: CellChatDB v2 (GPL-3) and connectomeDB2020 (CC BY 4.0). See
[Resource files](../reference/resources.md#ligandreceptor-list).

## Process

For each scope:

1. **Prepare.** Keep the nuclei that pass QC (`qc_pass`) and have a label. Find the
   [groups tested in each replicate](#testing-across-replicates).
2. **Run (once per replicate).** LIANA+ `rank_aggregate` on log-normalised X, with the pipeline's resource. See
   [Scores and ranks](#scores-and-ranks).
3. **Edges (once per replicate).** An **edge** is an interaction that passes the [edge rule](#the-edge-rule).
4. **Replicate agreement.** For each interaction, count the replicates that tested it, and those where it is an edge.
   See [Replicate agreement](#replicate-agreement-n-of-n).
5. **Caveats.** Add labels for interactions that need care. Nothing is removed. See [Caveat labels](#caveat-labels).
6. **Report.** Write the report, the tables and the workbook.

### Testing across replicates

- A group is **tested** in a replicate when it has at least `communication_min_nuclei` nuclei there (default 60).
- Each replicate with at least 2 tested groups gets its own LIANA+ run.
- Without a replicate column, the whole scope is one run.

The stage never runs LIANA+ on all replicates together. A run ranks each group against the other groups of that run.
If the replicates of different conditions were pooled, the ranks would mix the conditions.

### Scores and ranks

The resource gives the list of ligand–receptor pairs. LIANA+ scores only those pairs (see
[Resource files](../reference/resources.md#ligandreceptor-list)).

- LIANA+ scores each interaction with five methods: [CellPhoneDB](https://doi.org/10.1038/s41596-020-0292-x),
  [Connectome](https://doi.org/10.1038/s41598-022-07959-x), [log2FC](https://doi.org/10.1038/s41467-022-30755-0),
  [NATMI](https://doi.org/10.1038/s41467-020-18873-z) and
  [SingleCellSignalR](https://doi.org/10.1093/nar/gkaa183).
- It combines their scores into two ranks by [robust rank aggregation](https://doi.org/10.1093/bioinformatics/btr709)
  (RRA). A lower rank is stronger evidence.
- `specificity_rank`: how specific the interaction is to this pair of groups. From the CellPhoneDB permutation
  p-value, the Connectome scaled weight, the log2 fold change and the NATMI specificity weight.
- `magnitude_rank`: how strongly the two groups express it. From the CellPhoneDB mean, the Connectome and NATMI
  expression product and the SingleCellSignalR score.

A gene counts only when at least `communication_expr_prop` of the group's nuclei express it (default 0.05). With the
defaults, that is at least 3 nuclei of a group of 60. The permutation test uses `communication_n_perms` permutations
(default 1000) and the run's seed.

### The edge rule

An edge is an interaction that is specific to its pair of groups in one replicate. The rule decides how low its
`specificity_rank` must be.

| `communication_edges` | An interaction is an edge when its `specificity_rank` is |
|---|---|
| `below_tie` (default) | below the tie value of its run |
| `rank` | below 0.01 |

The tie value, step by step:

1. The CellPhoneDB p-value comes from permutations (`communication_n_perms`, 1,000). Many interactions get the lowest
   value, p = 0.
2. For some of them, p = 0 is their only strong specificity score. These all get the same `specificity_rank`:
   the tie value. Together they form a tied block.
3. An edge must rank better than the tied block. Its specificity then rests on more than the p-value alone.

Why not a fixed cut-off:

- The tie value moves from run to run, with the share of interactions at p = 0.
- A fixed cut-off such as 0.01 keeps the whole tied block in one replicate and drops it in another. The replicates
  then disagree because of where the tie falls, not because of the biology.

When a run has no tie (fewer than 2 interactions share the value), it uses the `rank` rule and logs a warning. The
replicates table gives the rule, the cut-off and the size of the tie for each run.

### Replicate agreement (n of N)

| Column | What it counts |
|---|---|
| `tested_in` | replicates that tested both groups (N) |
| `edge_in` | replicates where the interaction is an edge (n) |
| `top_n_in` | replicates where it is in its pairing's top `communication_top_n` |

- With `communication_compare_within` (for example an age column), N counts only the replicates with the same value.
  A value with one replicate gets the label `not replicated`.
- The column can have any number of values. Each value is its own comparison group. Every replicate must have one
  value only: a replicate with two values (for example two ages) stops the run.
- The setting takes one column. To compare within two columns (for example age and sex), add a column that joins
  them (for example `P10_female`) and name it.
- A subset can set its own `compare_within` in its entry, or `null` for none. A subset without one uses
  `communication_compare_within`.
- The column cannot be the replicate column or a column that the stage writes (for example `edge` or `edge_rule`).
- Different conditions can have different numbers of replicates. The counts always say "n of N". So 1 of 1 and 6 of
  6 never look the same.

### Caveat labels

| Label | When |
|---|---|
| `contact, not adjacent` | a contact-type interaction between groups that the adjacency table calls `distant` |
| `type disputed` | the resource's databases disagree on contact or secreted |
| `connectomeDB rejected` | connectomeDB2020 excluded the pair after its authors read the papers |

The last two need the resource's `type check` and `connectomedb rejected` columns. The pipeline's resource has them.

## Running the stage

1. Give the labels: `labels` for the whole data, or `labels` in a subset's entry (see
   [Your own labels](../your-data.md#5-your-own-labels)).
2. Get the ligand–receptor resource. The setup script builds it (see [Install](../install.md)). Or set
   `communication_resource` to your own CSV. Without a resource, the run stops at launch.
3. Optional: set `communication_compare_within` to an obs column (for example age). Use it when replicates of
   different conditions must not be counted together. A subset can set its own `compare_within`.
4. Optional: set `communication_adjacency` to a CSV of which groups touch, for the `contact, not adjacent` label.
5. Run the pipeline with `stop: communication`. When `labels` is set, communication is also the default last stage.
6. Open `communication/reports/communication_report.html` (see [Communication report](communication-report.md)). For a subset, open
   `communication_<subset>/reports/communication_report_<subset>.html`.

### Labels from a notebook

You can label clusters in a notebook and run only this stage:

1. Open the programmes AnnData (`programmes/anndatas/adata_programmes.h5ad`).
2. Add a column with your labels, for example `cell_type`. For a subset, add `cell_type_<subset>`, or use one column
   for every scope.
3. Save the AnnData under a new name. Keep the column as plain strings or a category, not the pandas `string` type.
4. Run with `start: communication`, `adata: <the new file>` and `labels: cell_type`. You do not need to change the
   samplesheet (see [Starting from a saved AnnData](index.md#starting-from-a-saved-anndata)).
   An outdir that holds an earlier run stops the run at launch: use a new `outdir`, add `-resume`, or set
   `overwrite: true` (see [Running again into the same folder](index.md#running-again-into-the-same-folder)).

## The input AnnData

With `start: communication`, the input AnnData must have:

- log-normalised counts in X (`normalise_total`, then natural log1p)
- the labels of each scope that runs (an obs column, or a CSV)
- `cluster_<subset>` for each subset, or a subset rule (`column` and `values`, or `where`).

Optional: `qc_pass`. The stage uses only nuclei with `qc_pass` and a label. Labels on nuclei that failed QC are left
out, and the report's Methods tab gives the count. Without the column, it uses every labelled nucleus and warns.

The contract check names anything that is missing before a task runs. See
[Stage overview](index.md#the-input-check-contract).

The adjacency CSV has the columns `group_a`, `group_b` and `relation`. `relation` is one of `contact`, `near`,
`distant` or `unsure`. It describes your tissue, so the pipeline has no default.

## Options

You can change these options to suit your data.

| Setting | Default | What it does |
|---|---|---|
| `labels` | none | the obs column or CSV with the group of each nucleus. Without it, the stage does not run |
| `communication_resource` | the species file's, in `resources_dir` | the ligand–receptor CSV |
| `communication_min_nuclei` | 60 | smallest group that is tested in a replicate |
| `communication_expr_prop` | 0.05 | share of a group's nuclei that must express each gene of an interaction |
| `communication_n_perms` | 1000 | permutations for the specificity p-values |
| `communication_edges` | `below_tie` | the edge rule: `below_tie` or `rank` |
| `communication_top_n` | 10 | interactions per sender–receiver pairing in the table and dot plots (ties kept) |
| `communication_compare_within` | none | obs column: compare replicates only within each value. A subset entry's `compare_within` replaces it for that subset |
| `communication_adjacency` | none | CSV of which groups touch |

All settings: [Settings](../reference/settings.md#communication-liana).

## Outputs

Each scope writes a folder: `communication/` for the whole data, `communication_<subset>/` for a subset. Below,
`<record>` is `communication` or `communication_<subset>`.

| File | What it holds |
|---|---|
| `anndatas/adata_<record>.h5ad` | the scope's AnnData, with the run's record in `uns['<record>']` |
| `reports/communication_report[_<subset>].html` | the report: one self-contained page |
| `tables/interactions.csv.gz` | every interaction of every run: ranks, edge, replicate agreement, caveats ¹ |
| `tables/pairings.csv.gz` | per sender–receiver pairing and run: edges and weights |
| `tables/replicates.csv.gz` | per run: edge rule, cut-off, tie size, counts |
| `tables/groups.csv.gz` | nuclei per group and replicate, and whether the group was tested |
| `tables/<record>.xlsx` | one tab of edges per sender group, and an info tab |

1. `ligand` and `receptor` are the complexes (subunits joined by `_`). `ligand_subunit` and `receptor_subunit` name
   the subunit that LIANA+ took the expression values from. The resource's label columns follow.

Every table has a `subset` column first, so you can join the tables of all scopes.

The report and its tabs: [Communication report](communication-report.md).

## Remake the report

The report reads only the stage's outputs: the scope's AnnData and its tables. To change what it shows, make it again
in the communication image. LIANA+ does not run again, so this takes seconds. The script is in the release folder
(see [Install](../install.md)), so run it from there and give the run's files by full path:

```bash
cd ~/scstages/scstages-2.0.0
apptainer exec <container_dir>/communication.sif python bin/communication_report.py \
    --adata ~/my-project/results/communication/anndatas/adata_communication.h5ad \
    --tables ~/my-project/results/communication/tables \
    --out ~/my-project/communication_report_v2.html \
    --min-pathway 5 --top-pairs 12 --top-share 0.2 --top-n 20
```

Without `--out`, the report is written to the current folder as `communication_report.html` (or
`communication_report_<subset>.html`). If the files are outside your home folder, add `--bind <folder>` after
`apptainer exec`.

| Option | Default | What it changes |
|---|---|---|
| `--top-n` | the run's `communication_top_n` | rows per sender–receiver pairing in the table. `top_n_in` keeps the run's value |
| `--top-share` | 0.1 | the overall network: each sender's strongest share of pairings |
| `--min-pathway` | 10 | the Pathways tab lists pathways with at least this many edges |
| `--top-pairs` | 8 | ligand–receptor pairs listed under each pathway |

- For a subset, add `--scope <subset>` and use its folder (`communication_<subset>/`).
- In Python, with the pipeline's `bin/` on the path, `reports.communication_page.build_payload(adata, tables, record,
  top_n, ...)` returns every number that the plots use. The tables are plain CSV files.

## Resources

| Task | Size label |
|---|---|
| `communication_prepare`, `communication_run`, `communication_finish` | `process_medium` (4 CPUs, 32 GB, 6 h) |
| `communication_report` | `process_low` (2 CPUs, 24 GB, 2 h) |

A task that stops for memory or time runs once more, with twice the memory and time. See
[Task sizes](../hpc.md#task-sizes).

## References

Every package and method that this stage uses, with versions and licences: [Citations](../citations.md).

- LIANA+: Dimitrov D, et al. *Nat Cell Biol* 26:1613–1622 (2024).
  [doi:10.1038/s41556-024-01469-w](https://doi.org/10.1038/s41556-024-01469-w). Version 2.1.2. The log2FC method
  comes from the original LIANA paper: Dimitrov D, et al. *Nat Commun* 13:3224 (2022).
  [doi:10.1038/s41467-022-30755-0](https://doi.org/10.1038/s41467-022-30755-0)
- CellChatDB v2: Jin S, Plikus MV, Nie Q. *Nat Protoc* 20:180–219 (2025).
  [doi:10.1038/s41596-024-01045-4](https://doi.org/10.1038/s41596-024-01045-4)
- CellChat circle plot (emulated, Network tab): Jin S, et al. *Nat Commun* 12:1088 (2021).
  [doi:10.1038/s41467-021-21246-9](https://doi.org/10.1038/s41467-021-21246-9)
- connectomeDB2020: Hou R, et al. *Nat Commun* 11:5011 (2020).
  [doi:10.1038/s41467-020-18873-z](https://doi.org/10.1038/s41467-020-18873-z)
- CellPhoneDB: Efremova M, Vento-Tormo M, Teichmann SA, Vento-Tormo R. *Nat Protoc* 15:1484–1506 (2020).
  [doi:10.1038/s41596-020-0292-x](https://doi.org/10.1038/s41596-020-0292-x)
- Connectome: Raredon MSB, et al. *Sci Rep* 12:4187 (2022).
  [doi:10.1038/s41598-022-07959-x](https://doi.org/10.1038/s41598-022-07959-x)
- NATMI: Hou R, Denisenko E, Ong HT, Ramilowski JA, Forrest ARR. *Nat Commun* 11:5011 (2020).
  [doi:10.1038/s41467-020-18873-z](https://doi.org/10.1038/s41467-020-18873-z)
- SingleCellSignalR: Cabello-Aguilar S, et al. *Nucleic Acids Res* 48:e55 (2020).
  [doi:10.1093/nar/gkaa183](https://doi.org/10.1093/nar/gkaa183)
- HCOP (other species): Yates B, et al. *Brief Bioinform* 22:bbab155 (2021).
  [doi:10.1093/bib/bbab155](https://doi.org/10.1093/bib/bbab155)
- Robust rank aggregation: Kolde R, Laur S, Adler P, Vilo J. *Bioinformatics* 28:573–580 (2012).
  [doi:10.1093/bioinformatics/btr709](https://doi.org/10.1093/bioinformatics/btr709)
- OmniPath: Türei D, et al. *Mol Syst Biol* 17:e9923 (2021).
  [doi:10.15252/msb.20209923](https://doi.org/10.15252/msb.20209923). omnipath 1.0.12

*[edge]: An interaction that passes the edge rule in one replicate
*[edges]: Interactions that pass the edge rule in one replicate
*[pairing]: One sender group and one receiver group
*[n of N]: Replicate agreement. n = replicates where the interaction is an edge; N = replicates that tested both groups
