# Resource files

Resource files hold gene sets and the ligand–receptor list. They are not in the repository. The setup script gets
them once per species, into one folder (see [Install](../install.md)). Each run reads them from the folder that
`resources_dir` names. This page describes each file, and how to get them by hand
([Manual setup](../install.md#get-the-resource-files)).

- The species file (`assets/species/<species>.yaml`, under `resources:`) names the file of each resource. The scripts
  and the pipeline read the same names.
- The default `resources_dir` is the pipeline's own `assets/resources`. A run from GitHub uses a fresh copy of the
  pipeline, which has no resource files, so set `resources_dir` for it.

**Each resource keeps its own licence.** The pipeline code is MIT. Check the table before you use results
commercially.

Without a gene-set file, the stage that needs it skips that test and warns. Without the ligand–receptor list, the
communication stage stops at launch.

## Overview

| Resource | File (mouse) | Usage | Script | Licence |
|---|---|---|---|---|
| GO biological processes | `MOUSE_GO_bp_no_GO_iea_symbol.gmt` | [clusters](../stages/clusters.md), [programmes](../stages/programmes.md) | `fetch_resources.py` | CC BY 4.0 ¹ |
| PROGENy | `progeny_mouse_top500.parquet` | [programmes](../stages/programmes.md) | `fetch_resources.py` | Apache 2.0 |
| CollecTRI | `collectri_mouse.parquet` | [programmes](../stages/programmes.md) | `fetch_resources.py` | CC BY 4.0, some rows academic use only ² |
| Ligand–receptor list | `cellchat_connectome_mouse.csv.gz` | [communication](../stages/communication.md) | `build_liana_resource.py` | GPL-3 ³ |

1. The licence of the GO content: [GO citation policy](https://geneontology.org/docs/go-citation-policy/).
2. See [CollecTRI](#collectri).
3. From [CellChatDB](https://github.com/jinworks/CellChat). The location labels come from sources with their own
   licences: see [Ligand–receptor list](#ligandreceptor-list).

Beside each file, `fetch_resources.py` writes `<file>.json`, with the file's sha256:

- A new download: the source (the URL, or the decoupler call with its version) and the date of the download.
- A file that was already there: the source "unknown (…)" and a null date.
- A record that cannot be read, or that has another sha256 than the file: written again, with an unknown source.

The run's `provenance.json` gives the sha256 of the reference files it can read, so you can check that two runs used
the same files. The sha256 is taken when the run ends. Do not change reference files while a run uses them. A null
sha256 means the file could not be read.

## GO biological processes

| | |
|---|---|
| Resource | Gene Ontology biological process gene sets, as a GMT file from the [Bader lab](https://download.baderlab.org/EM_Genesets/) ([Merico et al. 2010](https://doi.org/10.1371/journal.pone.0013984)). Annotations inferred automatically are left out ¹ |
| Usage | [Clusters](../stages/clusters.md): camera on the cluster DGEs. [Programmes](../stages/programmes.md): enrichment |
| Licence | CC BY 4.0, from the [Gene Ontology](https://geneontology.org/docs/go-citation-policy/) |
| Notes | Requires first-time setup: see [Install](../install.md#3-run-the-setup-script). Only sets of 15 to 500 tested genes are used. Record the GO release date with your results |

1. GO marks these with the evidence code IEA (Inferred from Electronic Annotation). No curator has reviewed them. The
   `no_GO_iea` in the file name means they are left out.

## PROGENy

| | |
|---|---|
| Resource | Pathway footprints: the top 500 genes per pathway, from OmniPath through decoupler |
| Usage | [Programmes](../stages/programmes.md): enrichment |
| Licence | Apache 2.0 |
| Notes | Requires first-time setup: see [Install](../install.md#3-run-the-setup-script) |

## CollecTRI

| | |
|---|---|
| Resource | Transcription factor targets (regulons), from OmniPath through decoupler, translated to mouse |
| Usage | [Programmes](../stages/programmes.md): enrichment |
| Licence | The file is CC BY 4.0, but each source database in it keeps its own licence |
| Notes | Requires first-time setup: see [Install](../install.md#3-run-the-setup-script). Some rows are for academic use only (below) |

**Academic-use rows.** OmniPath marks one source, GEREDB, as academic use only (AFL 3.0). About one fifth of the
mouse network's rows cite GEREDB. decoupler does not filter by licence. For commercial use, check GEREDB's terms, or
remove the rows whose only source is GEREDB.

To remove the rows whose only source is GEREDB, run this in the programmes image, in a copy of your resource folder:

```python
import pandas as pd
net = pd.read_parquet('collectri_mouse.parquet')
only_geredb = net['resources'].str.split(';').apply(lambda s: set(s) == {'GEREDB'})
net[~only_geredb].to_parquet('collectri_mouse.parquet')
```

Then set `resources_dir` to the copy. The file keeps its name, because the species file names it.

## Ligand–receptor list

| | |
|---|---|
| Resource | Ligand–receptor pairs from [CellChatDB v2](https://github.com/jinworks/CellChat) and connectomeDB2020 (duplicates removed), with labels for pathway, type (contact or secreted), location, receptor class, and evidence |
| Usage | [Communication](../stages/communication.md). Its columns are described in [Outputs](../stages/communication.md#outputs) |
| Licence | GPL-3, plus the licences of the label sources (below) |
| Notes | Requires first-time setup: see [Install](../install.md#3-run-the-setup-script) |

- Or give your own CSV with `communication_resource`. It needs `ligand` and `receptor` columns (complex subunits
  joined by `_`, for example `Tgfbr1_Tgfbr2`). Every other column is a label that the tables and the report show.
- The build reads CellChatDB's R data file with `rdata`, so it does not need R.
- The build writes a JSON file next to the CSV: the sources, their versions, the sha256 checksum of every input, the
  location sources used and left out, the licence, and the build date.
- The label thresholds are fixed in the script, so every build gives the same file. For example, a gene is "secreted"
  when at least 3 OmniPath sources say so. The thresholds change labels only, not which pairs are in the file.

Licences:

| Part | Licence | What it means |
|---|---|---|
| CellChatDB v2 | GPL-3 | the built CSV is a changed copy of CellChatDB, so it is GPL-3 too ¹ |
| connectomeDB2020 | CC BY 4.0 | credit Hou et al. 2020 |
| location labels from OmniPath | each source's own | some sources do not allow commercial use ² |
| HCOP orthologs (other species only) | CC0 | no conditions |

1. If you share the CSV, share it under GPL-3.
2. By default the script uses every OmniPath location source. Baccin2019, Cellinker, HPMR, Matrisome and TopDB are
   CC BY-NC 4.0. ConnectomeDB2025 states no licence.

**For commercial use**, add `--commercial-location-sources` to the build command (see
[Install › Manual setup](../install.md#get-the-resource-files)). The script then leaves out every location source on
its non-commercial list (`NON_COMMERCIAL` in the script) and ConnectomeDB2025. The JSON file lists the sources that it
left out. Some ligand locations and types then change.

Results tables from LIANA+ are not GPL. Only a copy of the resource itself carries the GPL.

## Other species

v2.0.0 has species files for mouse and human. A new species needs its own species file and its own resource files.

- Ligand–receptor list: `build_liana_resource.py --species <name>` takes an HCOP species name (for example
  `chicken`). It translates the gene names from human with HCOP orthologs. Add `--taxon <NCBI taxon ID>` to use the
  species' own GO annotations for the receptor class.
- A species that HCOP does not cover: give your own CSV in `communication_resource`.
- Gene sets: `fetch_resources.py --species <your species .yaml>`, with the file names and the GO address in it.

## References

Every package and resource, with versions and licences: [Citations](../citations.md).

- Gene Ontology: The Gene Ontology Consortium. *Genetics* 224:iyad031 (2023).
  [doi:10.1093/genetics/iyad031](https://doi.org/10.1093/genetics/iyad031)
- [Bader lab gene sets](https://download.baderlab.org/EM_Genesets/): Merico D, Isserlin R, Stueker O, Emili A, Bader GD. *PLoS One* 5:e13984 (2010).
  [doi:10.1371/journal.pone.0013984](https://doi.org/10.1371/journal.pone.0013984)
- PROGENy: Schubert M, et al. *Nat Commun* 9:20 (2018).
  [doi:10.1038/s41467-017-02391-6](https://doi.org/10.1038/s41467-017-02391-6)
- CollecTRI: Müller-Dott S, et al. *Nucleic Acids Res* 51:10934–10949 (2023).
  [doi:10.1093/nar/gkad841](https://doi.org/10.1093/nar/gkad841)
- OmniPath: Türei D, et al. *Mol Syst Biol* 17:e9923 (2021).
  [doi:10.15252/msb.20209923](https://doi.org/10.15252/msb.20209923)
- CellChatDB v2: Jin S, Plikus MV, Nie Q. *Nat Protoc* 20:180–219 (2025).
  [doi:10.1038/s41596-024-01045-4](https://doi.org/10.1038/s41596-024-01045-4)
- connectomeDB2020: Hou R, et al. *Nat Commun* 11:5011 (2020).
  [doi:10.1038/s41467-020-18873-z](https://doi.org/10.1038/s41467-020-18873-z)
- HCOP: Yates B, et al. *Brief Bioinform* 22:bbab155 (2021).
  [doi:10.1093/bib/bbab155](https://doi.org/10.1093/bib/bbab155)
