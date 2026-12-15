"""References for the tools a report uses or emulates, shown in every report's Provenance tab.

`cite(tools)` takes {tool name: (version, role)} and returns rows for the Provenance table. Roles:
- 'used': the tool ran (version = the version that ran; None if not recorded)
- 'emulated': the report re-implements the tool's method or plot (version = the version the method follows)
- 'compared': shown for comparison only
- 'data': a resource file the run read (no version: the resources record their own source)
A method that runs inside another tool gets that tool's version: `inside('edgeR', versions.get('edgeR'))`.
Every entry has a DOI: PubMed checked (10-11, 14 and 15 Dec 2026); IEEE, Zenodo and arXiv DOIs checked at doi.org
(15 Dec 2026). A paper with no DOI of its own is cited with its arXiv DOI. A source that is not a paper (URL_ONLY)
has a web address in place of the DOI. CITATIONS.md lists the same references
(tests/python/test_reports.py checks that the two agree).
"""
from importlib.metadata import PackageNotFoundError
from importlib.metadata import version as installed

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
                        'data. arXiv:2307.12985 (2023)', '10.1093/biostatistics/kxac047; 10.48550/arXiv.2307.12985'),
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
             'tool. Brief Bioinform 22, bbab155 (2021); Eyre TA, Wright MW, Lush MJ, Bruford EA. HCOP: a searchable '
             'database of human orthology predictions. Brief Bioinform 8, 2-5 (2007)',
             '10.1093/bib/bbab155; 10.1093/bib/bbl030'),
    'igraph': ('Csardi G, Nepusz T. The igraph software package for complex network research. InterJournal Complex '
               'Systems 1695 (2006); Csardi G, Nepusz T, Horvát S et al. igraph (C library). Zenodo',
               '10.5281/zenodo.3630268'),
    'hnswlib': ('Malkov YA, Yashunin DA. Efficient and robust approximate nearest neighbor search using hierarchical '
                'navigable small world graphs. IEEE Trans Pattern Anal Mach Intell 42, 824-836 (2020)',
                '10.1109/TPAMI.2018.2889473'),
    'Kneedle': ('Satopää V, Albrecht J, Irwin D, Raghavan B. Finding a "Kneedle" in a haystack: detecting knee points '
                'in system behavior. ICDCS Workshops, 166-171 (2011)', '10.1109/ICDCSW.2011.20'),
    'damage panel: MALAT1': ('Montserrat-Ayuso T, Esteve-Codina A. High content of nuclei-free low-quality cells in '
                             'reference single-cell atlases: a call for more stringent quality control using nuclear '
                             'fraction. BMC Genomics 25, 1124 (2024)', '10.1186/s12864-024-11015-5'),
    'damage panel: CDK8': ('Friedson B et al. The CDK8 kinase module: a novel player in the transcription of '
                           'translation initiation and ribosomal genes. Mol Biol Cell 36, ar2 (2025)',
                           '10.1091/mbc.E24-04-0164'),
    'Leiden': ('Traag VA, Waltman L, van Eck NJ. From Louvain to Leiden: guaranteeing well-connected communities. '
               'Sci Rep 9, 5233 (2019)', '10.1038/s41598-019-41695-z'),
    'LIANA+': ('Dimitrov D et al. LIANA+ provides an all-in-one framework for cell-cell communication inference. Nat '
               'Cell Biol 26, 1613-1622 (2024)', '10.1038/s41556-024-01469-w'),
    'log2FC (LIANA)': ('Dimitrov D et al. Comparison of methods and resources for cell-cell communication inference '
                       'from single-cell RNA-Seq data. Nat Commun 13, 3224 (2022)', '10.1038/s41467-022-30755-0'),
    'Matplotlib': ('Hunter JD. Matplotlib: a 2D graphics environment. Comput Sci Eng 9, 90-95 (2007)',
                   '10.1109/MCSE.2007.55'),
    'MAD outlier rule': ('Heumos L et al. Best practices for single-cell analysis across modalities. Nat Rev Genet 24, '
                         '550-572 (2023); McCarthy DJ et al. Scater: pre-processing, quality control, '
                         'normalization and visualization of single-cell RNA-seq data in R. Bioinformatics 33, '
                         '1179-1186 (2017); Subramanian A et al. Biology-inspired data-driven quality control for '
                         'scientific discovery in single-cell transcriptomics (ddqc: MAD limits per cluster). Genome '
                         'Biol 23, 267 (2022)',
                         '10.1038/s41576-023-00586-w; 10.1093/bioinformatics/btw777; 10.1186/s13059-022-02820-w'),
    'Nextflow': ('Di Tommaso P et al. Nextflow enables reproducible computational workflows. Nat Biotechnol 35, '
                 '316-319 (2017)', '10.1038/nbt.3820'),
    'NATMI': ('Hou R, Denisenko E, Ong HT, Ramilowski JA, Forrest ARR. Predicting cell-to-cell communication networks '
              'using NATMI. Nat Commun 11, 5011 (2020)', '10.1038/s41467-020-18873-z'),
    'OmniPath': ('Türei D et al. Integrated intra- and intercellular signaling knowledge for multicellular omics '
                 'analysis. Mol Syst Biol 17, e9923 (2021)', '10.15252/msb.20209923'),
    "Otsu's method": ('Otsu N. A threshold selection method from gray-level histograms. IEEE Trans Syst Man Cybern 9, '
                      '62-66 (1979)', '10.1109/TSMC.1979.4310076'),
    'PaCMAP': ('Wang Y, Huang H, Rudin C, Shaposhnik Y. Understanding how dimension reduction tools work: an '
               'empirical approach to deciphering t-SNE, UMAP, TriMAP, and PaCMAP for data visualization. J Mach '
               'Learn Res 22, 1-73 (2021); arXiv:2012.04456', '10.48550/arXiv.2012.04456'),
    'PROGENy': ('Schubert M et al. Perturbation-response genes reveal signaling footprints in cancer gene expression. '
                'Nat Commun 9, 20 (2018); Holland CH et al. Robustness and applicability of transcription factor and '
                'pathway analysis tools on single-cell RNA-seq data (the top 500 genes per pathway). Genome Biol 21, '
                '36 (2020)', '10.1038/s41467-017-02391-6; 10.1186/s13059-020-1949-z'),
    'robust rank aggregation': ('Kolde R, Laur S, Adler P, Vilo J. Robust rank aggregation for gene list integration '
                                'and meta-analysis. Bioinformatics 28, 573-580 (2012)',
                                '10.1093/bioinformatics/btr709'),
    'Scanpy': ('Wolf FA, Angerer P, Theis FJ. SCANPY: large-scale single-cell gene expression data analysis. '
               'Genome Biol 19, 15 (2018)', '10.1186/s13059-017-1382-0'),
    'seaborn boxenplot': ('Waskom ML. seaborn: statistical data visualization. J Open Source Softw 6, 3021 (2021)',
                          '10.21105/joss.03021'),
    'SingleCellSignalR': ('Cabello-Aguilar S et al. SingleCellSignalR: inference of intercellular networks from '
                          'single-cell transcriptomics. Nucleic Acids Res 48, e55 (2020)', '10.1093/nar/gkaa183'),
    'scikit-learn': ('Pedregosa F et al. Scikit-learn: machine learning in Python. J Mach Learn Res 12, 2825-2830 '
                     '(2011); arXiv:1201.0490', '10.48550/arXiv.1201.0490'),
    'scDblFinder': ('Germain PL et al. Doublet identification in single-cell sequencing data using scDblFinder. '
                    'F1000Research 10, 979 (2021)', '10.12688/f1000research.73600.2'),
    'SuperPlots': ('Lord SJ, Velle KB, Mullins RD, Fritz-Laylin LK. SuperPlots: communicating reproducibility and '
                   'variability in cell biology. J Cell Biol 219, e202001064 (2020)', '10.1083/jcb.202001064'),
    'TopOMetry': ('Sidarta-Oliveira D, Domingos AI, Velloso LA. TopoMetry systematically learns and evaluates '
                  'the latent geometry of single-cell data. eLife 13, 100361 (2026)', '10.7554/eLife.100361'),
    'TREAT': ('McCarthy DJ, Smyth GK. Testing significance relative to a fold-change threshold is a TREAT. '
              'Bioinformatics 25, 765-771 (2009)', '10.1093/bioinformatics/btp053'),
    'UCL colour palette': ('Colours: the UCL colour palette (UCL brand guidelines), with lighter and darker shades '
                           'when a plot needs more colours', 'https://www.ucl.ac.uk/brand-and-experience/brand/visual-guidelines/colour'),
    'vaeda': ('Schriever H, Kostka D. Vaeda computationally annotates doublets in single-cell RNA sequencing data. '
              'Bioinformatics 39, btac720 (2023)', '10.1093/bioinformatics/btac720'),
}

# entries with a web address in place of a DOI (not papers)
URL_ONLY = {'UCL colour palette'}


def inside(tool: str, version) -> str:
    """The version of a method that runs inside `tool`: 'in <tool> <version>'."""
    return f'in {tool} {version}' if version else f'in {tool}'


def plotting() -> dict:
    """The plotting library every report uses (palettes, colour scales, figures), at the version that made the
    report, and the colour palette (bin/reports/style.py, palette.py; no version: '–')."""
    try:
        matplotlib = installed('matplotlib')
    except PackageNotFoundError:
        matplotlib = None
    return {'Matplotlib': (matplotlib, 'used'), 'UCL colour palette': ('–', 'used')}


def cite(tools: dict) -> list:
    """Rows [tool, version, role, reference, doi] for {tool: (version, role)}; unknown tools get no reference."""
    rows = []
    for name, (version, role) in tools.items():
        ref, doi = REFERENCES.get(name, ('', None))
        rows.append([name, version or ('–' if role in ('emulated', 'data') else 'not recorded'), role, ref, doi or ''])
    return rows
