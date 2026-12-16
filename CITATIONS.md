# scstages: citations

<!-- --8<-- [start:cite] -->
## How to cite scstages

> Honeyghan-Williams R, Lipovsek M. scstages: a modular Nextflow pipeline for single-nucleus RNA-seq. Version 2.0.0.
> Lipovsek Lab, UCL Ear Institute, University College London. <https://github.com/lipovseklab/scstages> (2026).

`CITATION.cff` has the same reference: on GitHub, use "Cite this repository". Please also cite the tools that your
run used (below).
<!-- --8<-- [end:cite] -->

## Tools and data

Cite the tools and data that your run used. Each report's References list names them, with the versions of the run.
Versions below are those in the v2.0.0 images.

<!-- Every DOI here is also in bin/reports/references.py (the reports' References); tests/python/test_reports.py checks that the two agree. -->

<!-- --8<-- [start:tables] -->

## Pipeline

| Tool | Role | Version | Reference | Licence |
|---|---|---|---|---|
| Nextflow | runs the pipeline | ≥ 25.10 | Di Tommaso P, et al. *Nat Biotechnol* 35:316–319 (2017). [doi:10.1038/nbt.3820](https://doi.org/10.1038/nbt.3820) | Apache-2.0 |
| nf-schema | checks the settings | 2.5.1 | [github.com/nextflow-io/nf-schema](https://github.com/nextflow-io/nf-schema) | Apache-2.0 |
| Apptainer / Singularity | runs the images | – | Kurtzer GM, Sochat V, Bauer MW. *PLoS ONE* 12:e0177459 (2017). [doi:10.1371/journal.pone.0177459](https://doi.org/10.1371/journal.pone.0177459) | BSD-3-Clause |

## QC stages

| Tool | Stage | Role | Version | Reference | Licence |
|---|---|---|---|---|---|
| CellBender | cellbender | used | 0.3.2 | Fleming SJ, et al. *Nat Methods* 20:1323–1335 (2023). [doi:10.1038/s41592-023-01943-7](https://doi.org/10.1038/s41592-023-01943-7) | BSD-3-Clause |
| Scanpy | all | used | 1.12.5 (vaeda image: 1.8.0) | Wolf FA, Angerer P, Theis FJ. *Genome Biol* 19:15 (2018). [doi:10.1186/s13059-017-1382-0](https://doi.org/10.1186/s13059-017-1382-0) | BSD-3-Clause |
| anndata | all | used | 0.12.10 (communication image: 0.13.5; vaeda image: 0.11.4) | Virshup I, Rybakov S, Theis FJ, Angerer P, Wolf FA. *J Open Source Softw* 9:4371 (2024). [doi:10.21105/joss.04371](https://doi.org/10.21105/joss.04371) | BSD-3-Clause |
| Matplotlib | all reports | used | 3.10.8 | Hunter JD. *Comput Sci Eng* 9:90–95 (2007). [doi:10.1109/MCSE.2007.55](https://doi.org/10.1109/MCSE.2007.55) | Matplotlib licence (PSF-based, BSD-compatible) |
| damage panel: Malat1 | qc (report) | data (damage-panel gene) | – | Montserrat-Ayuso T, Esteve-Codina A. *BMC Genomics* 25:1124 (2024). [doi:10.1186/s12864-024-11015-5](https://doi.org/10.1186/s12864-024-11015-5) | – |
| damage panel: Cdk8 | qc (report) | data (damage-panel gene) | – | Friedson B, et al. *Mol Biol Cell* 36:ar2 (2025). [doi:10.1091/mbc.E24-04-0164](https://doi.org/10.1091/mbc.E24-04-0164) | – |
| UCL colour palette | all reports | used (report colours) | – | Colours: the UCL colour palette (UCL brand guidelines), with lighter and darker shades when a plot needs more colours. [https://www.ucl.ac.uk/brand-and-experience/brand/visual-guidelines/colour](https://www.ucl.ac.uk/brand-and-experience/brand/visual-guidelines/colour) | – |
| TopOMetry | qc, clusters | used | 1.0.2 | Sidarta-Oliveira D, Domingos AI, Velloso LA. *eLife* 13:100361 (2026). [doi:10.7554/eLife.100361](https://doi.org/10.7554/eLife.100361) | MIT |
| Leiden (leidenalg) | qc, clusters | used | 0.10.2 | Traag VA, Waltman L, van Eck NJ. *Sci Rep* 9:5233 (2019). [doi:10.1038/s41598-019-41695-z](https://doi.org/10.1038/s41598-019-41695-z) | GPL-3.0-or-later |
| igraph (python-igraph) | qc, clusters | used | 0.11.9 | Csardi G, Nepusz T. *InterJournal Complex Systems* 1695 (2006); igraph C library, Zenodo. [doi:10.5281/zenodo.3630268](https://doi.org/10.5281/zenodo.3630268) | GPL-2.0-or-later |
| PaCMAP | qc, clusters (maps) | used | 0.9.1 | Wang Y, Huang H, Rudin C, Shaposhnik Y. *J Mach Learn Res* 22:1–73 (2021); arXiv:2012.04456. [doi:10.48550/arXiv.2012.04456](https://doi.org/10.48550/arXiv.2012.04456) | Apache-2.0 |
| hnswlib | qc, clusters (neighbours) | used | 0.8.0 | Malkov YA, Yashunin DA. *IEEE Trans Pattern Anal Mach Intell* 42:824–836 (2020). [doi:10.1109/TPAMI.2018.2889473](https://doi.org/10.1109/TPAMI.2018.2889473) | Apache-2.0 |
| scDblFinder | doublets | used | 1.24.10 | Germain PL, Lun A, Garcia Meixide C, Macnair W, Robinson MD. *F1000Research* 10:979 (2022). [doi:10.12688/f1000research.73600.2](https://doi.org/10.12688/f1000research.73600.2) | GPL-3.0 |
| vaeda | doublets (optional) | used | commit 7b4979c | Schriever H, Kostka D. *Bioinformatics* 39:btac720 (2023). [doi:10.1093/bioinformatics/btac720](https://doi.org/10.1093/bioinformatics/btac720) | MIT |
| MAD outlier rule | outliers | emulated | – | Heumos L, et al. *Nat Rev Genet* 24:550–572 (2023). [doi:10.1038/s41576-023-00586-w](https://doi.org/10.1038/s41576-023-00586-w); McCarthy DJ, et al. *Bioinformatics* 33:1179–1186 (2017). [doi:10.1093/bioinformatics/btw777](https://doi.org/10.1093/bioinformatics/btw777); Subramanian A, et al. (ddqc, MAD limits per cluster) *Genome Biol* 23:267 (2022). [doi:10.1186/s13059-022-02820-w](https://doi.org/10.1186/s13059-022-02820-w) | – |
| clustree | QC report (tree) | emulated | – | Zappia L, Oshlack A. *GigaScience* 7:giy083 (2018). [doi:10.1093/gigascience/giy083](https://doi.org/10.1093/gigascience/giy083) | – |

## Clusters stage

| Tool | Role | Version | Reference | Licence |
|---|---|---|---|---|
| count splitting | emulated (own Python code; same as `countsplit` 4.0.0) | – | Neufeld A, Gao LL, Popp J, Battle A, Witten D. *Biostatistics* 25:270–287 (2024). [doi:10.1093/biostatistics/kxac047](https://doi.org/10.1093/biostatistics/kxac047); Neufeld A, et al. arXiv:2307.12985 (2023). [doi:10.48550/arXiv.2307.12985](https://doi.org/10.48550/arXiv.2307.12985) | – |
| edgeR | used | 4.8.2 | Chen Y, Chen L, Lun ATL, Baldoni PL, Smyth GK. *Nucleic Acids Res* 53:gkaf018 (2025). [doi:10.1093/nar/gkaf018](https://doi.org/10.1093/nar/gkaf018) | GPL-2.0-or-later |
| TREAT (glmTreat) | used | edgeR 4.8.2 | McCarthy DJ, Smyth GK. *Bioinformatics* 25:765–771 (2009). [doi:10.1093/bioinformatics/btp053](https://doi.org/10.1093/bioinformatics/btp053) | – |
| camera (limma) | used | 3.66.0 | Wu D, Smyth GK. *Nucleic Acids Res* 40:e133 (2012). [doi:10.1093/nar/gks461](https://doi.org/10.1093/nar/gks461) | GPL-2.0-or-later |

## Programmes stage

| Tool | Role | Version | Reference | Licence |
|---|---|---|---|---|
| cNMF | used | 1.7.1 | Kotliar D, et al. *eLife* 8:e43803 (2019). [doi:10.7554/eLife.43803](https://doi.org/10.7554/eLife.43803) | MIT |
| Kneedle | emulated (active clusters) | – | Satopää V, Albrecht J, Irwin D, Raghavan B. *ICDCS Workshops* 166–171 (2011). [doi:10.1109/ICDCSW.2011.20](https://doi.org/10.1109/ICDCSW.2011.20) | – |
| seaborn boxenplot | emulated (the usage plots' boxen) | – | Waskom ML. *J Open Source Softw* 6:3021 (2021). [doi:10.21105/joss.03021](https://doi.org/10.21105/joss.03021) | BSD-3-Clause |
| SuperPlots | emulated (usage by cluster × condition: decile boxen of all nuclei plus each replicate's mean) | – | Lord SJ, et al. *J Cell Biol* 219:e202001064 (2020). [doi:10.1083/jcb.202001064](https://doi.org/10.1083/jcb.202001064) | – |
| membership rule | emulated (marker genes) | – | Tsukahara T, et al. *Cell* 184:6326–6343 (2021). [doi:10.1016/j.cell.2021.11.022](https://doi.org/10.1016/j.cell.2021.11.022); Brann DH, et al. *Cell* 189:3358–3379 (2026). [doi:10.1016/j.cell.2026.03.051](https://doi.org/10.1016/j.cell.2026.03.051) | – |
| decoupler (ULM) | used | 2.3.1 | Badia-i-Mompel P, et al. *Bioinform Adv* 2:vbac016 (2022). [doi:10.1093/bioadv/vbac016](https://doi.org/10.1093/bioadv/vbac016) | BSD-3-Clause |
| scikit-learn | used | 1.8.0 | Pedregosa F, et al. *J Mach Learn Res* 12:2825–2830 (2011); arXiv:1201.0490. [doi:10.48550/arXiv.1201.0490](https://doi.org/10.48550/arXiv.1201.0490) | BSD-3-Clause |

## Communication stage

| Tool | Role | Version | Reference | Licence |
|---|---|---|---|---|
| LIANA+ | used | 2.1.2 | Dimitrov D, et al. *Nat Cell Biol* 26:1613–1622 (2024). [doi:10.1038/s41556-024-01469-w](https://doi.org/10.1038/s41556-024-01469-w) | BSD-3-Clause |
| CellPhoneDB | used (inside LIANA+ `rank_aggregate`) | – | Efremova M, et al. *Nat Protoc* 15:1484–1506 (2020). [doi:10.1038/s41596-020-0292-x](https://doi.org/10.1038/s41596-020-0292-x) | – |
| Connectome | used (inside LIANA+) | – | Raredon MSB, et al. *Sci Rep* 12:4187 (2022). [doi:10.1038/s41598-022-07959-x](https://doi.org/10.1038/s41598-022-07959-x) | – |
| log2FC (LIANA) | used (inside LIANA+) | – | Dimitrov D, et al. *Nat Commun* 13:3224 (2022). [doi:10.1038/s41467-022-30755-0](https://doi.org/10.1038/s41467-022-30755-0) | – |
| NATMI | used (inside LIANA+) | – | Hou R, et al. *Nat Commun* 11:5011 (2020). [doi:10.1038/s41467-020-18873-z](https://doi.org/10.1038/s41467-020-18873-z) | – |
| SingleCellSignalR | used (inside LIANA+) | – | Cabello-Aguilar S, et al. *Nucleic Acids Res* 48:e55 (2020). [doi:10.1093/nar/gkaa183](https://doi.org/10.1093/nar/gkaa183) | – |
| robust rank aggregation | used (inside LIANA+) | – | Kolde R, et al. *Bioinformatics* 28:573–580 (2012). [doi:10.1093/bioinformatics/btr709](https://doi.org/10.1093/bioinformatics/btr709) | – |
| CellChat circle plot | emulated (the report's Network tab) | – | Jin S, et al. *Nat Commun* 12:1088 (2021). [doi:10.1038/s41467-021-21246-9](https://doi.org/10.1038/s41467-021-21246-9) | – |
| omnipath (Python client) | used (resource build) | 1.0.12 | [github.com/saezlab/omnipath](https://github.com/saezlab/omnipath); cite OmniPath (below) | MIT |
| rdata | used (resource build: reads CellChatDB without R) | 1.1.0 | [github.com/vnmabus/rdata](https://github.com/vnmabus/rdata) | MIT |

## Resource data

| Resource | Used by | Reference | Licence |
|---|---|---|---|
| Gene Ontology (Bader lab GMT) | clusters, programmes | The Gene Ontology Consortium. *Genetics* 224:iyad031 (2023). [doi:10.1093/genetics/iyad031](https://doi.org/10.1093/genetics/iyad031); Merico D, et al. *PLoS One* 5:e13984 (2010). [doi:10.1371/journal.pone.0013984](https://doi.org/10.1371/journal.pone.0013984) | CC BY 4.0 (GO) |
| PROGENy | programmes | Schubert M, et al. *Nat Commun* 9:20 (2018). [doi:10.1038/s41467-017-02391-6](https://doi.org/10.1038/s41467-017-02391-6); Holland CH, et al. (top 500 genes per pathway on single-cell data) *Genome Biol* 21:36 (2020). [doi:10.1186/s13059-020-1949-z](https://doi.org/10.1186/s13059-020-1949-z) | Apache-2.0 |
| CollecTRI | programmes | Müller-Dott S, et al. *Nucleic Acids Res* 51:10934–10949 (2023). [doi:10.1093/nar/gkad841](https://doi.org/10.1093/nar/gkad841) | CC BY 4.0 file; sources keep their own (GEREDB academic only) |
| OmniPath | programmes, communication | Türei D, et al. *Mol Syst Biol* 17:e9923 (2021). [doi:10.15252/msb.20209923](https://doi.org/10.15252/msb.20209923) | each source its own |
| CellChatDB v2 | communication | Jin S, Plikus MV, Nie Q. *Nat Protoc* 20:180–219 (2025). [doi:10.1038/s41596-024-01045-4](https://doi.org/10.1038/s41596-024-01045-4) | GPL-3.0 |
| connectomeDB2020 | communication | Hou R, et al. *Nat Commun* 11:5011 (2020). [doi:10.1038/s41467-020-18873-z](https://doi.org/10.1038/s41467-020-18873-z) | CC BY 4.0 |
| HCOP orthologs | communication (resources of other species) | Yates B, et al. *Brief Bioinform* 22:bbab155 (2021). [doi:10.1093/bib/bbab155](https://doi.org/10.1093/bib/bbab155); Eyre TA, et al. *Brief Bioinform* 8:2–5 (2007). [doi:10.1093/bib/bbl030](https://doi.org/10.1093/bib/bbl030) | CC0 (HGNC data) |
| Test data: Parse Biosciences mouse lymph node nuclei | tests | [Parse Biosciences dataset page](https://www.parsebiosciences.com/datasets/performance-of-evercode-wt-in-mouse-lymph-node-nuclei/) | CC BY 4.0 |

## Packaging

| Tool | Reference | Licence |
|---|---|---|
| Bioconda | Grüning B, et al. *Nat Methods* 15:475–476 (2018). [doi:10.1038/s41592-018-0046-7](https://doi.org/10.1038/s41592-018-0046-7) | MIT |
| conda-forge | conda-forge community. Zenodo (2015). [doi:10.5281/zenodo.4774216](https://doi.org/10.5281/zenodo.4774216) | BSD-3-Clause |

<!-- --8<-- [end:tables] -->
