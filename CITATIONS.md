# lipovseklab/sn-analysis: Citations

## Pipeline tools

- [Nextflow](https://doi.org/10.1038/nbt.3820)
  > Di Tommaso, P., Chatzou, M., Floden, E. W., Barja, P. P., Palumbo, E.
  > & Notredame, C. Nextflow enables reproducible computational
  > workflows. Nat Biotechnol 35, 316–319 (2017).

- [Apptainer/Singularity](https://doi.org/10.1371/journal.pone.0177459)
  > Kurtzer, G. M., Sochat, V. & Bauer, M. W. Singularity: Scientific
  > containers for mobility of compute. PLoS ONE 12(5): e0177459 (2017).

## Pipeline analysis tools

- [CellBender](https://doi.org/10.1038/s41592-023-01943-7)
  > Fleming, S. J. et al. Unsupervised removal of systematic background
  > noise from droplet-based single-cell experiments using CellBender.
  > Nat Methods 20, 1323–1335 (2023).

- [vaeda](https://doi.org/10.1093/bioinformatics/btac720) (optional: `doublets: vaeda` or `both`)
  > Schriever, H. C. & Kang, J. B. vaeda computationally annotates
  > doublets in single-cell RNA sequencing data. Bioinformatics 39(1),
  > btac720 (2023).

- [scDblFinder](https://doi.org/10.12688/f1000research.73600.2)
  > Germain, P.-L., Lun, A., Meixide, C. G., Macnair, W. & Robinson, M. D.
  > Doublet identification in single-cell sequencing data using
  > scDblFinder. F1000Research 10, 979 (2022).

- [scanpy](https://doi.org/10.1186/s13059-017-1382-0) /
  [AnnData](https://doi.org/10.1101/2021.12.16.473007)
  > Wolf, F. A., Angerer, P. & Theis, F. J. SCANPY: large-scale
  > single-cell gene expression data analysis. Genome Biol 19, 15 (2018).

- [clustree](https://doi.org/10.1093/gigascience/giy083)
  > Zappia, L. & Oshlack, A. Clustering trees: a visualization for
  > evaluating clusterings at multiple resolutions. GigaScience 7(7),
  > giy083 (2018).

- [cNMF](https://doi.org/10.7554/eLife.43803)
  > Kotliar, D. et al. Identifying gene expression programs of cell-type
  > identity and cellular activity with single-cell RNA-Seq. eLife 8,
  > e43803 (2019).

- [decoupler](https://doi.org/10.1093/bioadv/vbac016)
  > Badia-i-Mompel, P. et al. decoupleR: ensemble of computational methods
  > to infer biological activities from omics data. Bioinformatics
  > Advances 2, vbac016 (2022).

- [Membership rule for GEP genes](https://doi.org/10.1016/j.cell.2026.03.051)
  > Brann, D. H., Tsukahara, T., Tau, C. et al. & Datta, S. R. A spatial code
  > governs olfactory receptor choice and aligns sensory maps in the nose and
  > brain. Cell 189, 3358–3379 (2026).

  > Tsukahara, T. et al. A transcriptional rheostat couples past activity to
  > future sensory responses. Cell 184, 6326–6343 (2021). doi:10.1016/j.cell.2021.11.022

- [LIANA+](https://doi.org/10.1038/s41556-024-01469-w) (communication stage)
  > Dimitrov, D. et al. LIANA+ provides an all-in-one framework for cell-cell
  > communication inference. Nat Cell Biol 26, 1613–1622 (2024).

  The methods LIANA+ combines (`rank_aggregate`):

  > Efremova, M. et al. CellPhoneDB: inferring cell-cell communication from combined
  > expression of multi-subunit ligand-receptor complexes. Nat Protoc 15, 1484–1506 (2020).
  > doi:10.1038/s41596-020-0292-x

  > Raredon, M. S. B. et al. Computation and visualization of cell-cell signaling
  > topologies in single-cell systems data using Connectome. Sci Rep 12, 4187 (2022).
  > doi:10.1038/s41598-022-07959-x

  > Hou, R. et al. Predicting cell-to-cell communication networks using NATMI.
  > Nat Commun 11, 5011 (2020). doi:10.1038/s41467-020-18873-z

  > Cabello-Aguilar, S. et al. SingleCellSignalR: inference of intercellular networks
  > from single-cell transcriptomics. Nucleic Acids Res 48, e55 (2020). doi:10.1093/nar/gkaa183

  > Kolde, R. et al. Robust rank aggregation for gene list integration and
  > meta-analysis. Bioinformatics 28, 573–580 (2012). doi:10.1093/bioinformatics/btr709

- [CellChat circle plot](https://doi.org/10.1038/s41467-021-21246-9) (the report's network plot follows it)
  > Jin, S. et al. Inference and analysis of cell-cell communication using
  > CellChat. Nat Commun 12, 1088 (2021).

## Reference data (downloaded by `bin/helpers/fetch_resources.py`; licences in the README)

- [CellChatDB v2](https://doi.org/10.1038/s41596-024-01045-4) (GPL-3.0), in the communication resource
  > Jin, S., Plikus, M. V. & Nie, Q. CellChat for systematic analysis of cell-cell
  > communication from single-cell transcriptomics. Nat Protoc 20, 180–219 (2025).

- [connectomeDB2020](https://doi.org/10.1038/s41467-020-18873-z) (CC BY 4.0), in the communication resource
  > Hou, R. et al. Predicting cell-to-cell communication networks using NATMI.
  > Nat Commun 11, 5011 (2020).

- [HCOP](https://doi.org/10.1093/bib/bbab155) (CC0), orthologs for resources of other species
  > Yates, B. et al. Updates to HCOP: the HGNC comparison of orthology
  > predictions tool. Brief Bioinform 22, bbab155 (2021).

- [PROGENy](https://doi.org/10.1038/s41467-017-02391-6) (Apache 2.0)
  > Schubert, M. et al. Perturbation-response genes reveal signaling
  > footprints in cancer gene expression. Nat Commun 9, 20 (2018).

- [CollecTRI](https://doi.org/10.1093/nar/gkad841)
  > Müller-Dott, S. et al. Expanding the coverage of regulons from
  > high-confidence prior knowledge for accurate estimation of
  > transcription factor activities. Nucleic Acids Res 51, 10934–10949 (2023).

- [Gene Ontology](https://doi.org/10.1093/genetics/iyad031) (CC BY 4.0), as Bader lab GMT files
  > The Gene Ontology Consortium. The Gene Ontology knowledgebase in 2023.
  > Genetics 224, iyad031 (2023).

- [OmniPath](https://doi.org/10.15252/msb.20209923)
  > Türei, D. et al. Integrated intra- and intercellular signaling
  > knowledge for multicellular omics analysis. Mol Syst Biol 17, e9923 (2021).

## Software packaging/containerisation tools

- [Bioconda](https://doi.org/10.1038/s41592-018-0046-7)
  > Grüning, B. et al. Bioconda: sustainable and comprehensive software
  > distribution for the life sciences. Nat Methods 15, 475–476 (2018).

- [BioContainers](https://doi.org/10.1093/bioinformatics/btx237)
  > da Veiga Leprevost, F. et al. BioContainers: an open-source and
  > community-driven framework for software standardization. Bioinformatics
  > 33(16), 2580–2582 (2017).
