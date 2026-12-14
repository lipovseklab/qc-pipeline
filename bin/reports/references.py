"""References for the tools a report uses or emulates, shown in every report's Provenance tab.

`cite(tools)` takes {tool name: (version, role)} and returns rows for the Provenance table. Roles:
- 'used': the tool ran (version = the version that ran; None if not recorded)
- 'emulated': the report re-implements the tool's method or plot (version = the version the method follows)
- 'compared': shown for comparison only
DOIs were checked against PubMed (10-11 and 14 Dec 2026), except Kneedle and Otsu (IEEE, not in PubMed).
"""
REFERENCES = {
    'anndata': ('Virshup I, Rybakov S, Theis FJ, Angerer P, Wolf FA. anndata: Access and store annotated data '
                'matrices. J Open Source Softw 9, 4371 (2024)', '10.21105/joss.04371'),
    'camera': ('Wu D, Smyth GK. Camera: a competitive gene set test accounting for inter-gene correlation. Nucleic '
               'Acids Res 40, e133 (2012)', '10.1093/nar/gks461'),
    'CellChat circle plot': ('Jin S et al. Inference and analysis of cell-cell communication using CellChat. Nat '
                             'Commun 12, 1088 (2021)', '10.1038/s41467-021-21246-9'),
    'CellChatDB v2': ('Jin S, Plikus MV, Nie Q. CellChat for systematic analysis of cell-cell communication from '
                      'single-cell transcriptomics. Nat Protoc 20, 180-219 (2025)', '10.1038/s41596-024-01045-4'),
    'CellPhoneDB': ('Efremova M, Vento-Tormo M, Teichmann SA, Vento-Tormo R. CellPhoneDB: inferring cell-cell '
                    'communication from combined expression of multi-subunit ligand-receptor complexes. Nat Protoc 15, '
                    '1484-1506 (2020)', '10.1038/s41596-020-0292-x'),
    'CellBender': ('Fleming SJ et al. Unsupervised removal of systematic background noise from droplet-based '
                   'single-cell experiments using CellBender. Nat Methods 20, 1323-1335 (2023)',
                   '10.1038/s41592-023-01943-7'),
    'Connectome': ('Raredon MSB et al. Computation and visualization of cell-cell signaling topologies in single-cell '
                   'systems data using Connectome. Sci Rep 12, 4187 (2022)', '10.1038/s41598-022-07959-x'),
    'connectomeDB2020': ('Hou R, Denisenko E, Ong HT, Ramilowski JA, Forrest ARR. Predicting cell-to-cell '
                         'communication networks using NATMI. Nat Commun 11, 5011 (2020)',
                         '10.1038/s41467-020-18873-z'),
    'clustree': ('Zappia L, Oshlack A. Clustering trees: a visualization for evaluating clusterings at multiple '
                 'resolutions. GigaScience 7, giy083 (2018)', '10.1093/gigascience/giy083'),
    'cNMF': ('Kotliar D et al. Identifying gene expression programs of cell-type identity and cellular activity with '
             'single-cell RNA-Seq. eLife 8, e43803 (2019)', '10.7554/eLife.43803'),
    'count splitting': ('Neufeld A, Gao LL, Popp J, Battle A, Witten D. Inference after latent variable estimation '
                        'for single-cell RNA sequencing data. Biostatistics 25, 270-287 (2024); Neufeld A, Popp J, '
                        'Gao LL, Battle A, Witten D. Negative binomial count splitting for single-cell RNA sequencing '
                        'data. arXiv:2307.12985 (2023, not on PubMed)', '10.1093/biostatistics/kxac047'),
    'CollecTRI': ('Müller-Dott S et al. Expanding the coverage of regulons from high-confidence prior knowledge for '
                  'accurate estimation of transcription factor activities. Nucleic Acids Res 51, 10934-10949 (2023)',
                  '10.1093/nar/gkad841'),
    'Bader lab gene sets': ('Merico D, Isserlin R, Stueker O, Emili A, Bader GD. Enrichment map: a network-based '
                            'method for gene-set enrichment visualization and interpretation. PLoS One 5, e13984 '
                            '(2010)',
                            '10.1371/journal.pone.0013984'),
    'decoupler': ('Badia-i-Mompel P et al. decoupleR: ensemble of computational methods to infer biological activities '
                  'from omics data. Bioinform Adv 2, vbac016 (2022)', '10.1093/bioadv/vbac016'),
    'edgeR': ('Chen Y, Chen L, Lun ATL, Baldoni PL, Smyth GK. edgeR v4: powerful differential analysis of sequencing '
              'data with expanded functionality and improved support for small counts and larger datasets. Nucleic '
              'Acids Res 53, gkaf018 (2025)', '10.1093/nar/gkaf018'),
    'Gene Ontology': ('The Gene Ontology Consortium. The Gene Ontology knowledgebase in 2023. Genetics 224, iyad031 '
                      '(2023)', '10.1093/genetics/iyad031'),
    'GEP membership rule': ('Tsukahara T et al. A transcriptional rheostat couples past activity to future sensory '
                            'responses. Cell 184, 6326-6343 (2021); Brann DH et al. A spatial code governs olfactory '
                            'receptor choice and aligns sensory maps in the nose and brain. Cell 189, 3358-3379 (2026)',
                            '10.1016/j.cell.2021.11.022; 10.1016/j.cell.2026.03.051'),
    'HCOP': ('Yates B, Gray KA, Jones TEM, Bruford EA. Updates to HCOP: the HGNC comparison of orthology predictions '
             'tool. Brief Bioinform 22, bbab155 (2021)', '10.1093/bib/bbab155'),
    'igraph': ('Csardi G, Nepusz T. The igraph software package for complex network research. InterJournal Complex '
               'Systems 1695 (2006)', None),
    'Kneedle': ('Satopää V, Albrecht J, Irwin D, Raghavan B. Finding a "Kneedle" in a haystack: detecting knee points '
                'in system behavior. ICDCS Workshops, 166-171 (2011)', '10.1109/ICDCSW.2011.20'),
    'Leiden': ('Traag VA, Waltman L, van Eck NJ. From Louvain to Leiden: guaranteeing well-connected communities. '
               'Sci Rep 9, 5233 (2019)', '10.1038/s41598-019-41695-z'),
    'LIANA+': ('Dimitrov D et al. LIANA+ provides an all-in-one framework for cell-cell communication inference. Nat '
               'Cell Biol 26, 1613-1622 (2024)', '10.1038/s41556-024-01469-w'),
    'MAD outlier rule': ('Heumos L et al. Best practices for single-cell analysis across modalities. Nat Rev Genet 24, '
                         '550-572 (2023); McCarthy DJ et al. Scater: pre-processing, quality control, '
                         'normalization and visualization of single-cell RNA-seq data in R. Bioinformatics 33, '
                         '1179-1186 (2017)',
                         '10.1038/s41576-023-00586-w; 10.1093/bioinformatics/btw777'),
    'Nextflow': ('Di Tommaso P et al. Nextflow enables reproducible computational workflows. Nat Biotechnol 35, '
                 '316-319 (2017)', '10.1038/nbt.3820'),
    'NATMI': ('Hou R, Denisenko E, Ong HT, Ramilowski JA, Forrest ARR. Predicting cell-to-cell communication networks '
              'using NATMI. Nat Commun 11, 5011 (2020)', '10.1038/s41467-020-18873-z'),
    'OmniPath': ('Türei D et al. Integrated intra- and intercellular signaling knowledge for multicellular omics '
                 'analysis. Mol Syst Biol 17, e9923 (2021)', '10.15252/msb.20209923'),
    "Otsu's method": ('Otsu N. A threshold selection method from gray-level histograms. IEEE Trans Syst Man Cybern 9, '
                      '62-66 (1979)', '10.1109/TSMC.1979.4310076'),
    'PROGENy': ('Schubert M et al. Perturbation-response genes reveal signaling footprints in cancer gene expression. '
                'Nat Commun 9, 20 (2018)', '10.1038/s41467-017-02391-6'),
    'robust rank aggregation': ('Kolde R, Laur S, Adler P, Vilo J. Robust rank aggregation for gene list integration '
                                'and meta-analysis. Bioinformatics 28, 573-580 (2012)',
                                '10.1093/bioinformatics/btr709'),
    'Scanpy': ('Wolf FA, Angerer P, Theis FJ. SCANPY: large-scale single-cell gene expression data analysis. '
               'Genome Biol 19, 15 (2018)', '10.1186/s13059-017-1382-0'),
    'SingleCellSignalR': ('Cabello-Aguilar S et al. SingleCellSignalR: inference of intercellular networks from '
                          'single-cell transcriptomics. Nucleic Acids Res 48, e55 (2020)', '10.1093/nar/gkaa183'),
    'scikit-learn': ('Pedregosa F et al. Scikit-learn: machine learning in Python. J Mach Learn Res 12, 2825-2830 '
                     '(2011)', None),
    'scDblFinder': ('Germain PL et al. Doublet identification in single-cell sequencing data using scDblFinder. '
                    'F1000Research 10, 979 (2021)', '10.12688/f1000research.73600.2'),
    'TopOMetry': ('Sidarta-Oliveira D, Domingos AI, Velloso LA. TopoMetry systematically learns and evaluates '
                  'the latent geometry of single-cell data. eLife 13, 100361 (2026)', '10.7554/eLife.100361'),
    'TREAT': ('McCarthy DJ, Smyth GK. Testing significance relative to a fold-change threshold is a TREAT. '
              'Bioinformatics 25, 765-771 (2009)', '10.1093/bioinformatics/btp053'),
    'vaeda': ('Schriever H, Kostka D. Vaeda computationally annotates doublets in single-cell RNA sequencing data. '
              'Bioinformatics 39, btac720 (2023)', '10.1093/bioinformatics/btac720'),
}


def cite(tools: dict) -> list:
    """Rows [tool, version, role, reference, doi] for {tool: (version, role)}; unknown tools get no reference."""
    rows = []
    for name, (version, role) in tools.items():
        ref, doi = REFERENCES.get(name, ('', None))
        rows.append([name, version or ('–' if role == 'emulated' else 'not recorded'), role, ref, doi or ''])
    return rows
