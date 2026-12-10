"""References for the tools a report uses or emulates, shown in every report's Provenance tab.

`cite(tools)` takes {tool name: (version, role)} and returns rows for the Provenance table. Roles:
- 'used': the tool ran (version = the version that ran; None if not recorded)
- 'emulated': the report re-implements the tool's method or plot (version = the version the method follows)
- 'compared': shown for comparison only
DOIs were checked against PubMed (10 Dec 2026) unless marked otherwise.
"""
REFERENCES = {
    'anndata': ('Virshup I, Rybakov S, Theis FJ, Angerer P, Wolf FA. anndata: Access and store annotated data '
                'matrices. J Open Source Softw 9, 4371 (2024)', '10.21105/joss.04371'),
    'CellBender': ('Fleming SJ et al. Unsupervised removal of systematic background noise from droplet-based '
                   'single-cell experiments using CellBender. Nat Methods 20, 1323-1335 (2023)',
                   '10.1038/s41592-023-01943-7'),
    'clustree': ('Zappia L, Oshlack A. Clustering trees: a visualization for evaluating clusterings at multiple '
                 'resolutions. GigaScience 7, giy083 (2018)', '10.1093/gigascience/giy083'),
    'cNMF': ('Kotliar D et al. Identifying gene expression programs of cell-type identity and cellular activity with '
             'single-cell RNA-Seq. eLife 8, e43803 (2019)', '10.7554/eLife.43803'),
    'CollecTRI': ('Müller-Dott S et al. Expanding the coverage of regulons from high-confidence prior knowledge for '
                  'accurate estimation of transcription factor activities. Nucleic Acids Res 51, 10934-10949 (2023)',
                  '10.1093/nar/gkad841'),
    'decoupler': ('Badia-i-Mompel P et al. decoupleR: ensemble of computational methods to infer biological activities '
                  'from omics data. Bioinform Adv 2, vbac016 (2022)', '10.1093/bioadv/vbac016'),
    'GEP membership rule': ('Tsukahara T et al. A transcriptional rheostat couples past activity to future sensory '
                            'responses. Cell 184, 6326-6343 (2021); Brann DH et al. A spatial code governs olfactory '
                            'receptor choice and aligns sensory maps in the nose and brain. Cell 189, 3358-3379 (2026)',
                            '10.1016/j.cell.2021.11.022; 10.1016/j.cell.2026.03.051'),
    'igraph': ('Csardi G, Nepusz T. The igraph software package for complex network research. InterJournal Complex '
               'Systems 1695 (2006)', None),
    'Leiden': ('Traag VA, Waltman L, van Eck NJ. From Louvain to Leiden: guaranteeing well-connected communities. '
               'Sci Rep 9, 5233 (2019)', '10.1038/s41598-019-41695-z'),
    'MAD outlier rule': ('Heumos L et al. Best practices for single-cell analysis across modalities. Nat Rev Genet 24, '
                         '550-572 (2023); McCarthy DJ et al. Scater: pre-processing, quality control, '
                         'normalization and visualization of single-cell RNA-seq data in R. Bioinformatics 33, '
                         '1179-1186 (2017)',
                         '10.1038/s41576-023-00586-w; 10.1093/bioinformatics/btw777'),
    'Nextflow': ('Di Tommaso P et al. Nextflow enables reproducible computational workflows. Nat Biotechnol 35, '
                 '316-319 (2017)', '10.1038/nbt.3820'),
    'PROGENy': ('Schubert M et al. Perturbation-response genes reveal signaling footprints in cancer gene expression. '
                'Nat Commun 9, 20 (2018)', '10.1038/s41467-017-02391-6'),
    'Scanpy': ('Wolf FA, Angerer P, Theis FJ. SCANPY: large-scale single-cell gene expression data analysis. '
               'Genome Biol 19, 15 (2018)', '10.1186/s13059-017-1382-0'),
    'scDblFinder': ('Germain PL et al. Doublet identification in single-cell sequencing data using scDblFinder. '
                    'F1000Research 10, 979 (2021)', '10.12688/f1000research.73600.2'),
    'TopOMetry': ('Sidarta-Oliveira D, Domingos AI, Velloso LA. TopoMetry systematically learns and evaluates '
                  'the latent geometry of single-cell data. eLife 13, 100361 (2026)', '10.7554/eLife.100361'),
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
