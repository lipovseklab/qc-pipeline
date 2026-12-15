#!/usr/bin/env python3
# Licence: this script is MIT, like the rest of the repository. The resource it writes is derived from CellChatDB v2
# (GPL-3) and connectomeDB2020 (CC BY 4.0, Hou et al. 2020), so the built CSV is GPL-3.0-or-later, not MIT. Ship it
# with the GPL-3 text and its sidecar JSON (which records that it was changed, and when).
"""Build the ligand-receptor resource that the communication stage reads (run once per species, with internet access).

    python bin/helpers/build_liana_resource.py --species mouse [--out FILE] [--cache-dir DIR] [--refetch-missing]
        [--taxon ID] [--commercial-location-sources]

Needs liana 2.1, omnipath 1.0, requests, rdata (reads CellChatDB's .rda file; no R needed) and openpyxl (reads the
connectomeDB2020 supplement): all in the communication image, so it runs as
    apptainer exec <container_dir>/communication.sif python bin/helpers/build_liana_resource.py --species mouse

Writes
- <out> (default assets/resources/cellchat_connectome_<species>.csv.gz): one row per ligand-receptor pair. Columns:
  ligand, receptor (complex subunits joined by _), then labels. Labels describe a pair; no label removes a pair.
- <out>.json: species, sources with versions and commits, sha256 of every input, counts per label, the location
  sources used and excluded, the licence and the build date.

Pairs
- CellChatDB v2, protein interactions only (Jin et al. 2021; 2025). Mouse uses CellChatDB.mouse; every other species
  uses CellChatDB.human (translated to the species with HCOP, except for human).
- Plus connectomeDB2020 pairs (Hou et al. 2020) that CellChatDB does not have already, as the same pair, inside a
  complex or reversed. connectomeDB2020 is human; other species get it through HCOP.
- HCOP orthologs (Eyre et al. 2007; Yates et al. 2021): min_evidence 3, one_to_many 1 (liana's translate_resource).

Labels
- in: the databases that have the pair ('CellChatDB v2', 'connectomeDB2020'; '; ' between them).
- orthologs: 'HCOP' when the gene names were translated from human.
- pathway, pathway source: CellChatDB's pathway; for a connectomeDB2020 pair, the CellChatDB pathway of the same
  ligand gene if it has exactly one, else of the ligand's gene family if all members share one, else the family
  (letters before the first digit, upper case: Rspo3 -> RSPO).
- type, type source, type check: CellChatDB's type, else from the ligand location; 'disputed' when CellChatDB says
  contact but the ligand is secreted only, or the reverse.
- ligand location, receptor location, location source: OmniPath intercell locational annotations (Türei et al. 2021):
  secreted in >= 3 sources; membrane = transmembrane in >= 3 sources or any plasma-membrane record. Every source is
  used by default; --commercial-location-sources leaves out sources with a non-commercial licence (NON_COMMERCIAL).
- location check: 'fails' for a connectomeDB2020 pair whose ligand is not secreted or at the surface, or whose
  receptor is not at the surface (a label only).
- receptor class: GO molecular function, is_a descendants (QuickGO); a complex only if all subunits have the class.
- evidence, n refs: PubMed publication types of the pair's PMIDs (CellChatDB, connectomeDB2020 and OmniPath
  references): research / review only / database only / KEGG only / none.
- connectomedb rejected, connectomedb rejected subunit pair: the reason connectomeDB2020 gave when it excluded the
  same gene pair, or a gene pair inside a complex.

All downloads and the PubMed cache stay in --cache-dir. When the cache is complete, a rerun is offline. PMIDs that
PubMed did not find are asked for again only with --refetch-missing.

References
- Jin S et al. (2021). Nat Commun 12:1088. doi:10.1038/s41467-021-21246-9 (CellChat, CellChatDB)
- Jin S, Plikus MV, Nie Q (2025). Nat Protoc 20:180-219. doi:10.1038/s41596-024-01045-4 (CellChatDB v2)
- Hou R et al. (2020). Nat Commun 11:5011. doi:10.1038/s41467-020-18873-z (connectomeDB2020)
- Eyre TA et al. (2007). Brief Bioinform 8:2-5. doi:10.1093/bib/bbl030 (HCOP)
- Yates B et al. (2021). Brief Bioinform 22:bbab155. doi:10.1093/bib/bbab155 (HCOP)
- Türei D et al. (2021). Mol Syst Biol 17:e9923. doi:10.15252/msb.20209923 (OmniPath)
- Dimitrov D et al. (2024). Nat Cell Biol 26:1613-1622. doi:10.1038/s41556-024-01469-w (LIANA+)
"""
import argparse
import datetime
import hashlib
import importlib.metadata
import io
import json
import logging
import os
import re
import sys
import tempfile
import time
import warnings
import xml.etree.ElementTree as ET
from pathlib import Path

import liana as li
import pandas as pd
import requests

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))   # bin/, for core
from core.log import setup_logging  # noqa: E402

CELLCHAT_COMMIT = '75253cd0c9e68410e6e721a6d3a0419a1d7e358f'   # jinworks/CellChat HEAD; both .rda files from 592ba49
CELLCHAT_URL = f'https://raw.githubusercontent.com/jinworks/CellChat/{CELLCHAT_COMMIT}/data/CellChatDB.{{db}}.rda'
CELLCHAT_SHA256 = {'mouse': 'dd59b19646e546b3ed41f394ad2cf64cf44f3d3fcfbb58ac176f0fe1322f9413',
                   'human': '582e99db2bb1b1e05c0364553893d804952bd007fef870720a9cc659a7bd3ad8'}
# Hou et al. 2020 Nat Commun 11:5011, Supplementary Data 1: PMIDs per pair and the pairs excluded after reading
CONNECTOMEDB_URL = ('https://static-content.springer.com/esm/art%3A10.1038%2Fs41467-020-18873-z/MediaObjects/'
                    '41467_2020_18873_MOESM4_ESM.xlsx')
CONNECTOMEDB_SHA256 = 'fdfc38890f57a6ab4796b5ec9e5465d6029df153f94cac7d35242946c0e19003'
HCOP_SPECIES = ('anole_lizard', 'c.elegans', 'cat', 'cattle', 'chicken', 'chimpanzee', 'dog', 'fruitfly', 'horse',
                'macaque', 'mouse', 'opossum', 'pig', 'platypus', 'rat', 's.cerevisiae', 's.pombe', 'xenopus',
                'zebrafish')
# Fixed on purpose (not CLI options), like the label thresholds below: every build of the resource gives the same
# file. Unlike them, this one also decides which human connectomeDB2020 pairs map to a non-human species
HCOP_MIN_EVIDENCE = 3
TAXON = {'human': 9606, 'mouse': 10090}
GO_TERMS = {'GO:0038024': 'cargo receptor activity', 'GO:0005044': 'scavenger receptor activity',
            'GO:0015276': 'ligand-gated ion channel activity', 'GO:0005216': 'ion channel activity',
            'GO:0099106': 'ion channel regulator activity', 'GO:0004888': 'transmembrane signaling receptor activity'}
QUICKGO_LIMIT = 200000
RECEPTOR_CLASSES = [('uptake', {'cargo receptor activity', 'scavenger receptor activity'}),
                    ('ligand-gated channel', {'ligand-gated ion channel activity'}),
                    ('channel', {'ion channel activity'}), ('channel regulator', {'ion channel regulator activity'})]
LOCATION_CATEGORIES = ['secreted', 'transmembrane', 'plasma_membrane_transmembrane', 'plasma_membrane_peripheral']
# Fixed on purpose (not CLI options): every build of the resource gives the same file. These, PREDICTED_MIN and
# DB_MIN_PAIRS shape labels only, not which pairs are in it
MIN_SECRETED, MIN_TM = 3, 3
# OmniPath's own sub-category of 'transmembrane': Phobius plus Almen2009's three predictors. OmniPath counts it as one
# source of 'transmembrane' when at least two of these predictions agree
PREDICTED, PREDICTED_MIN = 'transmembrane_predicted', 2
# OmniPath intercell sources whose licence does not allow commercial use (OmniPath /resources, checked Dec 2026).
# OmniPath's license=commercial query filter returned every row, so the script filters the 'database' column itself
NON_COMMERCIAL = {'Baccin2019': 'CC BY-NC 4.0', 'Cellinker': 'CC BY-NC 4.0', 'HPMR': 'CC BY-NC 4.0',
                  'Matrisome': 'CC BY-NC 4.0', 'TopDB': 'CC BY-NC 4.0',
                  'ConnectomeDB2025': 'no licence entry in OmniPath resources',
                  'CellCellInteractions': 'non-profit', 'Kirouac2010': 'CC BY-NC-ND 3.0',
                  'MCAM': 'non-commercial, share-alike', 'iTALK': 'CC BY-NC-SA 3.0'}
EXCLUDED_TYPES = {'Review', 'Systematic Review', 'Comment', 'Editorial', 'News', 'Newspaper Article', 'Guideline',
                  'Practice Guideline', 'Published Erratum', 'Retracted Publication', 'Retraction of Publication'}
DB_MIN_PAIRS = 50   # a database / software paper is cited for more pairs than this (approximate; a label only)
PUBMED_BATCH = 200
PM_COLS = ['pmid', 'year', 'title', 'pubtypes', 'mesh']
CCDB, CONNECTOMEDB = 'CellChatDB v2', 'connectomeDB2020'
COLUMNS = ['ligand', 'receptor', 'in', 'orthologs', 'pathway', 'pathway source', 'type', 'type source', 'type check',
           'cellchatdb type', 'cellchatdb pathway', 'ligand location', 'receptor location', 'location check',
           'location source', 'receptor class', 'evidence', 'n refs', 'datasets', 'connectomedb rejected',
           'connectomedb rejected subunit pair', 'cellchatdb evidence']
LABEL_COUNTS = ['in', 'orthologs', 'pathway source', 'type', 'type source', 'type check', 'ligand location',
                'receptor location', 'location check', 'location source', 'receptor class', 'evidence']

log = logging.getLogger('build_liana_resource')


def subunits(x) -> list:
    return str(x).split('_')


def pairs(df):
    """(ligand, receptor) per row."""
    return zip(df['ligand'], df['receptor'], strict=True)


def sorted_complex(x) -> str:
    return '_'.join(sorted(subunits(x)))


def pair_key(ligand, receptor) -> str:
    """The pair whatever the subunit order (one direction)."""
    return f'{sorted_complex(ligand)}|{sorted_complex(receptor)}'


def sha256(path) -> str:
    h = hashlib.sha256()
    with open(path, 'rb') as f:
        for block in iter(lambda: f.read(1 << 20), b''):
            h.update(block)
    return h.hexdigest()


def write_atomically(path: Path, write) -> None:
    """Call `write(temporary path)`, then rename it to `path`, so an interrupted run leaves no partial cache file."""
    path.parent.mkdir(parents=True, exist_ok=True)
    fd, tmp = tempfile.mkstemp(dir=path.parent, prefix=f'.{path.name}.', suffix=''.join(path.suffixes))
    os.close(fd)
    try:
        write(tmp)
        # mkstemp makes the file readable by its owner only; give it the usual mode (0666 minus the umask), so other
        # accounts on a shared filesystem can read the resource (as fetch_resources.py does)
        umask = os.umask(0)
        os.umask(umask)
        os.chmod(tmp, 0o666 & ~umask)
        os.replace(tmp, path)
    finally:
        if os.path.exists(tmp):
            os.unlink(tmp)


def download(url, path: Path, expected=None) -> None:
    """Download once; check the sha256 when the file is pinned (also for a cached copy)."""
    if not path.exists():
        log.info(f'downloading {url}')
        resp = requests.get(url, timeout=300)
        resp.raise_for_status()
        write_atomically(path, lambda tmp: Path(tmp).write_bytes(resp.content))
    if expected and sha256(path) != expected:
        raise SystemExit(f'{path}: sha256 is not the pinned {expected}; delete the file to download it again')


def cached_table(path: Path, fetch) -> Path:
    """Write `fetch()` (a DataFrame) to `path` once."""
    if not path.exists():
        table = fetch()
        write_atomically(path, lambda tmp: table.to_csv(tmp, index=False))
        log.info(f'downloaded {len(table):,} rows to {path}')
    return path


# --- inputs

def r_csv(table: pd.DataFrame, path: Path, row_names: bool) -> None:
    """Write a table of text columns as R's write.csv does (every value quoted, missing values as NA), so the exported
    CellChatDB tables are byte for byte what R gives (checked for CellChatDB.mouse and CellChatDB.human)."""
    def cell(v):
        return 'NA' if pd.isna(v) else '"' + str(v).replace('"', '""') + '"'
    lines = [','.join((['""'] if row_names else []) + [cell(c) for c in table.columns])]
    for name, row in zip(table.index, table.itertuples(index=False, name=None), strict=True):
        lines.append(','.join(([cell(name)] if row_names else []) + [cell(v) for v in row]))
    write_atomically(path, lambda tmp: Path(tmp).write_text('\n'.join(lines) + '\n', encoding='utf-8'))


def cellchatdb_tables(db, cache: Path) -> tuple:
    """CellChatDB's interaction and complex tables, exported once from the pinned .rda file (read with rdata)."""
    import rdata
    rda = cache / 'cellchatdb' / f'CellChatDB.{db}.rda'
    inter, cx = cache / 'cellchatdb' / f'{db}_interaction.csv', cache / 'cellchatdb' / f'{db}_complex.csv'
    if inter.exists() and cx.exists():
        return inter, cx
    download(CELLCHAT_URL.format(db=db), rda, CELLCHAT_SHA256[db])
    with warnings.catch_warnings():     # its geneInfo table is an R tibble, which rdata reads as a data.frame
        warnings.filterwarnings('ignore', message='Missing constructor for R class')
        tables = rdata.read_rda(rda)[f'CellChatDB.{db}']
    for name in ('interaction', 'complex'):
        if not all(pd.api.types.is_string_dtype(t) for t in tables[name].dtypes):
            raise SystemExit(f'CellChatDB.{db} {name}: expected text columns only, got {tables[name].dtypes.to_dict()}')
    r_csv(tables['interaction'], inter, row_names=False)    # the complex table's row names are the complex names
    r_csv(tables['complex'], cx, row_names=True)
    log.info(f'CellChatDB.{db} exported to {inter.parent}')
    return inter, cx


def connectomedb_tables(cache: Path) -> tuple:
    """connectomeDB2020's PMIDs per pair and its excluded pairs, from Supplementary Data 1."""
    folder = cache / 'connectomedb2020'
    support = folder / 'connectomedb2020_literature_support.csv'
    excluded = folder / 'connectomedb2020_excluded_pairs.csv'
    if support.exists() and excluded.exists():
        return support, excluded
    xlsx = folder / 'hou2020_supplementary_data_1.xlsx'
    download(CONNECTOMEDB_URL, xlsx, CONNECTOMEDB_SHA256)
    try:
        sheets = pd.read_excel(xlsx, sheet_name=['literature_support', 'excluded pairs'], dtype=str)
    except ImportError:
        raise SystemExit('reading the connectomeDB2020 supplement needs openpyxl (pip install openpyxl)') from None
    s = sheets['literature_support']
    # PMIDs are written as '1702392, 10652313,' with a few typos ('11511101)'); keep the digits, sorted, ';' between
    pmids = s['PMID support'].fillna('').map(lambda v: ';'.join(sorted(set(re.findall(r'\d+', v)))))
    lit = pd.DataFrame({'ligand': s['Ligand gene symbol'], 'receptor': s['Receptor gene symbol'],
                        'source': s['Source'], 'pmids': pmids})
    e = sheets['excluded pairs']
    exc = pd.DataFrame({'ligand': e['Ligand Approved Symbol'], 'receptor': e['Receptor Approved Symbol'],
                        'primary source': e['Primary source'], 'reason': e['Reason to exlcude']})
    write_atomically(support, lambda tmp: lit.to_csv(tmp, index=False))
    write_atomically(excluded, lambda tmp: exc.to_csv(tmp, index=False))
    return support, excluded


def omnipath_tables(cache: Path) -> dict:
    """OmniPath (human): interactions for their references, intercell roles and locational annotations."""
    folder = cache / 'omnipath'

    def op():
        import omnipath   # imported only to download: the import itself contacts the OmniPath server
        return omnipath

    def roles():
        t = op().requests.Intercell.get(causality='trans', scope='generic').assign(role='transmitter')
        r = op().requests.Intercell.get(causality='rec', scope='generic').assign(role='receiver')
        return pd.concat([t, r])[['uniprot', 'genesymbol', 'category', 'role']]

    return {
        'omnipath': cached_table(folder / 'interactions_omnipath_human.csv.gz',
                                 lambda: op().interactions.OmniPath.get(genesymbols=True)),
        'ligrecextra': cached_table(folder / 'interactions_ligrecextra_human.csv.gz',
                                    lambda: op().interactions.LigRecExtra.get(genesymbols=True)),
        'roles': cached_table(folder / 'intercell_roles_human.csv.gz', roles),
        # one row per source database, category and protein (database 'OmniPath' = its composite rows)
        'locational': cached_table(folder / 'intercell_locational_human.csv.gz',
                                   lambda: op().requests.Intercell.get(scope='generic', aspect='locational')),
    }


def hcop_table(species, cache: Path) -> Path:
    def fetch():
        raw = cache / 'hcop' / f'human_{species}_hcop_fifteen_column.txt.gz'
        raw.parent.mkdir(parents=True, exist_ok=True)
        return li.rs.get_hcop_orthologs(target_organism=species, filename=raw, min_evidence=HCOP_MIN_EVIDENCE,
                                        columns=['human_symbol', f'{species}_symbol'])
    return cached_table(cache / 'hcop' / f'hcop_human_{species}_min{HCOP_MIN_EVIDENCE}.csv.gz', fetch)


def go_table(taxon, cache: Path) -> Path:
    """GO MF annotations for the receptor classes. is_a descendants only: QuickGO's default also follows 'regulates'
    and similar relations."""
    def fetch():
        rows = []
        for term, name in GO_TERMS.items():
            r = requests.get('https://www.ebi.ac.uk/QuickGO/services/annotation/downloadSearch',
                             params={'goId': term, 'goUsage': 'descendants', 'goUsageRelationships': 'is_a',
                                     'taxonId': taxon, 'geneProductType': 'protein', 'downloadLimit': QUICKGO_LIMIT,
                                     'selectedFields': 'symbol,qualifier,goId,evidenceCode'},
                             headers={'Accept': 'text/tsv'}, timeout=300)
            r.raise_for_status()
            rows.append(pd.read_csv(io.StringIO(r.text), sep='\t').assign(term=name, taxon=taxon))
            if len(rows[-1]) >= QUICKGO_LIMIT:
                raise SystemExit(f'QuickGO returned its {QUICKGO_LIMIT:,}-row limit for {term} ({taxon}): '
                                 f'results are cut short')
        return pd.concat(rows)
    return cached_table(cache / 'go' / f'go_receptor_classes_isa_{taxon}.csv.gz', fetch)


# --- PubMed

def pubmed_types(want, path: Path, refetch_missing) -> pd.DataFrame:
    """Publication types and MeSH headings of every PMID (NCBI efetch), cached in `path`."""
    have = pd.read_csv(path, dtype=str, keep_default_na=False) if path.exists() else pd.DataFrame(columns=PM_COLS)
    have = have.drop_duplicates('pmid', keep='last')
    # with --refetch-missing, PMIDs cached as NOT FOUND (e.g. after an NCBI outage) are asked for again
    cached = set(have.loc[have['pubtypes'] != 'NOT FOUND', 'pmid'] if refetch_missing else have['pmid'])
    todo = [p for p in want if p not in cached]
    if todo:
        path.parent.mkdir(parents=True, exist_ok=True)
        have = have[~have['pmid'].isin(todo)]
    for k in range(0, len(todo), PUBMED_BATCH):
        batch = todo[k:k + PUBMED_BATCH]
        n = k // PUBMED_BATCH + 1
        for attempt in range(5):   # retry bad statuses, dropped connections and cut-off replies
            try:
                resp = requests.post('https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi',
                                     data={'db': 'pubmed', 'id': ','.join(batch), 'retmode': 'xml',
                                           'tool': 'scstages-liana-resource'}, timeout=300)
                resp.raise_for_status()
                root = ET.fromstring(resp.content)
                if not [*root.iter('PubmedArticle'), *root.iter('PubmedBookArticle')]:
                    raise ET.ParseError('reply holds no records (an error page?)')
                break
            except (requests.RequestException, ET.ParseError) as e:
                if attempt == 4:
                    raise SystemExit(f'PubMed: batch {n} failed 5 times ({e}); the cache keeps what was fetched, '
                                     f'run again to continue') from None
                log.warning(f'PubMed: batch {n}: {e}; retrying')
                time.sleep(5 * (attempt + 1))
        rows, found = [], set()
        for art in [*root.iter('PubmedArticle'), *root.iter('PubmedBookArticle')]:   # books have BookDocument/PMID
            pmid = art.findtext('.//MedlineCitation/PMID') or art.findtext('.//BookDocument/PMID')
            found.add(pmid)
            rows.append({'pmid': pmid, 'year': art.findtext('.//PubDate/Year') or '',
                         'title': (art.findtext('.//ArticleTitle') or '')[:200],
                         'pubtypes': '|'.join(t.text for t in art.iter('PublicationType')),
                         'mesh': '|'.join(d.text for d in art.iter('DescriptorName'))})
        rows += [{'pmid': p, 'year': '', 'title': '', 'pubtypes': 'NOT FOUND', 'mesh': ''}
                 for p in batch if p not in found]
        # one row per PMID: a merged record can come back under another PMID than the one asked for
        have = pd.concat([have, pd.DataFrame(rows, columns=PM_COLS)], ignore_index=True).drop_duplicates(
            'pmid', keep='last')
        # after every batch, so a failure keeps what was fetched (atomically: a stop mid-write keeps the last one)
        write_atomically(path, lambda tmp, table=have: table.to_csv(tmp, index=False))
        time.sleep(0.4)   # NCBI: at most 3 requests per second without an API key
    if todo:
        log.info(f'PubMed: {len(todo):,} PMIDs fetched; cache {path}')
    missing = (have['pubtypes'] == 'NOT FOUND').sum()
    if missing:
        log.warning(f'PubMed: {missing} cited PMIDs are cached as NOT FOUND (their pairs may lack evidence); '
                    f'--refetch-missing asks again. A PMID that PubMed merged into another stays NOT FOUND')
    return have.set_index('pmid')


def classify_pmids(pm: pd.DataFrame, links: pd.DataFrame) -> pd.Series:
    """Each PMID as research, review/comment, database/software or not found. A database or software paper has MeSH
    Software or 'Databases, ...' and is cited for more than DB_MIN_PAIRS distinct pairs over all sources."""
    pt = pm['pubtypes'].str.split('|').map(set)
    n_pairs = links.explode('pmid').dropna().drop_duplicates().groupby('pmid').size()
    mesh_db = pm['mesh'].str.split('|').map(lambda m: any(h == 'Software' or h.startswith('Databases, ') for h in m))
    is_db = mesh_db & (n_pairs.reindex(pm.index).fillna(0) > DB_MIN_PAIRS)
    kind = pd.Series('research', index=pm.index)
    kind[pt.map(lambda s: bool(s & EXCLUDED_TYPES))] = 'review/comment'
    kind[is_db & (kind == 'research')] = 'database/software'
    kind[pm['pubtypes'] == 'NOT FOUND'] = 'not found'
    log.info(f'PMIDs by kind: {kind.value_counts().to_dict()}')
    return kind


def evidence(pmids, kind: pd.Series) -> str:
    found = set(kind.reindex(list(pmids)).dropna())
    for label, wanted in (('research', 'research'), ('review only', 'review/comment'),
                          ('database only', 'database/software')):
        if wanted in found:
            return label
    return 'none'


# --- labels

def gene_locations(path, to_species, commercial_only) -> tuple:
    """secreted / membrane / both / unknown per gene, and the OmniPath source databases used and left out.

    OmniPath's consensus_score counts every source, so after leaving sources out it must be counted again. The count
    per category and protein is the number of distinct source databases with a resource-specific row whose category
    and parent are both that category, plus one for the transmembrane_predicted sub-category when at least
    PREDICTED_MIN of its predictions agree. OmniPath's composite rows (database 'OmniPath') are not used: they are built
    from all sources. With all sources this count equals OmniPath's consensus_score for these four categories; only a
    few composite plasma-membrane rows that no source supports are lost. The highest count over a gene's proteins is
    used.
    """
    ic = pd.read_csv(path, usecols=['category', 'parent', 'database', 'source', 'uniprot', 'genesymbol'])
    ic = ic[ic['source'] == 'resource_specific']
    excluded = sorted(set(ic['database']) & set(NON_COMMERCIAL)) if commercial_only else []
    ic = ic[~ic['database'].isin(excluded)]
    direct = ic[(ic['category'] == ic['parent']) & ic['category'].isin(LOCATION_CATEGORIES)]
    predicted = ic[ic['parent'] == PREDICTED]
    n_predicted = predicted.drop_duplicates(['uniprot', 'genesymbol', 'database', 'category']).groupby(
        ['uniprot', 'genesymbol']).size()
    sub = n_predicted[n_predicted >= PREDICTED_MIN].reset_index()[['uniprot', 'genesymbol']].assign(
        category='transmembrane', database=PREDICTED)
    counts = pd.concat([direct, sub]).groupby(['category', 'uniprot', 'genesymbol'])['database'].nunique().reset_index()
    counts['gene'] = to_species(counts['genesymbol'])
    sc = counts.dropna(subset=['gene']).groupby(['gene', 'category'])['database'].max().unstack()
    sc = sc.reindex(columns=LOCATION_CATEGORIES).fillna(0)
    sec = sc['secreted'] >= MIN_SECRETED
    mem = (sc['transmembrane'] >= MIN_TM) | (sc['plasma_membrane_transmembrane'] >= 1) | \
        (sc['plasma_membrane_peripheral'] >= 1)
    loc = pd.Series('unknown', index=sc.index)
    loc[sec & ~mem], loc[mem & ~sec], loc[sec & mem] = 'secreted', 'membrane', 'both'
    used = sorted(set(direct['database']) | set(predicted['database']))
    return loc, used, excluded


def receptor_classes(paths, taxon, to_species) -> pd.Series:
    """GO term names per gene. Annotations of the species itself are used as they are; human ones via orthologs."""
    go = pd.concat([pd.read_csv(p) for p in paths])
    go = go[~go['QUALIFIER'].str.startswith('NOT')]
    go['gene'] = go['SYMBOL'].where(go['taxon'] == taxon, to_species(go['SYMBOL']))
    return go.dropna(subset=['gene']).groupby('gene')['term'].agg(set)


def receptor_class(receptor, cls) -> str | None:
    terms = [cls.get(g, set()) for g in subunits(receptor)]
    for name, wanted in RECEPTOR_CLASSES:
        if all(t & wanted for t in terms):
            if name == 'uptake' and any('transmembrane signaling receptor activity' in t for t in terms):
                return 'uptake + signalling'
            return name
    return None


def complex_location(x, loc) -> str:
    found = {loc.get(g, 'unknown') for g in subunits(x)}
    return found.pop() if len(found) == 1 else 'mixed'


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument('--species', default='mouse', help='mouse, human or an HCOP species name (e.g. chicken)')
    p.add_argument('--out', help='default assets/resources/cellchat_connectome_<species>.csv.gz')
    p.add_argument('--cache-dir', default='assets/resources/build_cache', help='downloads and the PubMed cache')
    p.add_argument('--refetch-missing', action='store_true', help='ask PubMed again for PMIDs cached as NOT FOUND')
    p.add_argument('--taxon', type=int, help='NCBI taxon ID of the species, for its own GO annotations '
                                             '(known for mouse and human; without it, human annotations are used)')
    p.add_argument('--commercial-location-sources', action='store_true',
                   help='leave out OmniPath location sources with a non-commercial licence (default: use all)')
    args = p.parse_args()
    species = args.species
    if species not in ('human', *HCOP_SPECIES):
        p.error(f'--species: human or one of {", ".join(HCOP_SPECIES)}')
    setup_logging()     # replaces any handler a library set up first, so each line is logged once
    cache = Path(args.cache_dir)
    out = Path(args.out or f'assets/resources/cellchat_connectome_{species}.csv.gz')
    taxon = args.taxon or TAXON.get(species)
    ccdb_name = 'mouse' if species == 'mouse' else 'human'
    translate_ccdb = species not in ('mouse', 'human')

    inter_csv, complex_csv = cellchatdb_tables(ccdb_name, cache)
    support_csv, excluded_csv = connectomedb_tables(cache)
    op_files = omnipath_tables(cache)
    go_files = [go_table(t, cache) for t in sorted({TAXON['human'], taxon or TAXON['human']})]
    inputs = [inter_csv, complex_csv, support_csv, excluded_csv, *op_files.values(), *go_files]

    if species == 'human':
        hcop = None

        def to_species(s):
            return s
    else:
        hcop_csv = hcop_table(species, cache)
        inputs.append(hcop_csv)
        hcop = pd.read_csv(hcop_csv).dropna().set_axis(['source', 'target'], axis=1)
        hcop = hcop[(hcop['source'] != '-') & (hcop['target'] != '-')]
        # one-to-one orthologs only, for single genes (locations, GO classes)
        one = hcop.groupby('source')['target'].transform('nunique') == 1
        to_one = hcop[one].drop_duplicates('source').set_index('source')['target']

        def to_species(s):
            return s.map(to_one)

    def translate(df):
        if hcop is None:
            return df.copy()
        return li.rs.translate_resource(df, hcop, columns=['ligand', 'receptor'], one_to_many=1)

    # --- OmniPath ligand -> receptor pairs (human), for their references only
    roles = pd.read_csv(op_files['roles'])
    x = pd.concat([pd.read_csv(op_files[d]).assign(dataset=d) for d in ('omnipath', 'ligrecextra')],
                  ignore_index=True).dropna(subset=['source_genesymbol', 'target_genesymbol'])
    x['pmids'] = x['references'].fillna('').str.split(';').map(
        lambda rs: sorted({r.split(':')[1] for r in rs if ':' in r}))
    x = x.groupby(['source_genesymbol', 'target_genesymbol'], as_index=False).agg(
        pmids=('pmids', lambda s: sorted(set().union(*map(set, s)))))
    x = x[x['source_genesymbol'].isin(set(roles.loc[roles['role'] == 'transmitter', 'genesymbol']))
          & x['target_genesymbol'].isin(set(roles.loc[roles['role'] == 'receiver', 'genesymbol']))]
    x = x.rename(columns={'source_genesymbol': 'ligand', 'target_genesymbol': 'receptor'})
    log.info(f'OmniPath transmitter -> receiver pairs (human; for references): {len(x):,}')

    # --- PubMed publication types
    i = pd.read_csv(inter_csv, dtype=str, keep_default_na=False)
    i = i[i['annotation'] != 'Non-protein Signaling']
    ccdb_pmids = i['evidence'].str.findall(r'PMID:\s*(\d+)')
    cdb = pd.read_csv(support_csv, dtype=str, keep_default_na=False)
    cdb['pmids'] = cdb['pmids'].str.split(';').map(lambda q: [v for v in q if v])
    want = sorted(set().union(*map(set, x['pmids'])) | set().union(*map(set, ccdb_pmids))
                  | set().union(*map(set, cdb['pmids'])))
    pm_cache = cache / 'pubmed' / 'pubmed_types.csv.gz'
    pm = pubmed_types(want, pm_cache, args.refetch_missing)
    inputs.append(pm_cache)

    # distinct pairs citing each paper over all sources; a pair in several sources counts once (upper-case symbols,
    # either direction; CellChatDB complexes by their names)
    def undirected(lig, rec):
        return '|'.join(sorted([sorted_complex(str(lig).upper()), sorted_complex(str(rec).upper())]))
    links = pd.concat([pd.DataFrame({'pair': [undirected(a, b) for a, b in pairs(d)],
                                     'pmid': pmids})
                       for d, pmids in ((x, x['pmids']), (i, ccdb_pmids), (cdb, cdb['pmids']))])
    kind = classify_pmids(pm, links)

    # --- PMIDs per pair in the species: OmniPath and connectomeDB2020 references count in either direction
    def with_reverse(d):
        d = d.assign(key=[pair_key(a, b) for a, b in pairs(d)])
        rev = d.assign(key=[pair_key(b, a) for a, b in pairs(d)])
        return pd.concat([d[['key', 'pmids']], rev[['key', 'pmids']]])
    refs = pd.concat([with_reverse(translate(x[['ligand', 'receptor', 'pmids']])),
                      with_reverse(translate(cdb[['ligand', 'receptor', 'pmids']]))])
    pmids_by_key = refs.groupby('key')['pmids'].agg(lambda s: sorted(set().union(*map(set, s))))

    # --- CellChatDB v2 pairs, complexes as subunits
    cx = pd.read_csv(complex_csv, index_col=0, dtype=str, keep_default_na=False)

    def expand(name):
        return '_'.join(sorted(g for g in cx.loc[name] if g)) if name in cx.index else name
    ccdb = pd.DataFrame({'ligand': i['ligand'].map(expand), 'receptor': i['receptor'].map(expand),
                         'cellchatdb type': i['annotation'], 'cellchatdb pathway': i['pathway_name'],
                         'cellchatdb pmids': ccdb_pmids, 'cellchatdb evidence': i['evidence']})
    if translate_ccdb:
        ccdb = translate(ccdb).assign(orthologs='HCOP')
    ccdb['key'] = [pair_key(a, b) for a, b in pairs(ccdb)]
    ccdb = ccdb.drop_duplicates('key').assign(**{'in': CCDB})
    ccdb_sets = [(set(subunits(a)), set(subunits(b))) for a, b in pairs(ccdb)]

    # --- connectomeDB2020 pairs (liana's copy)
    cn = li.rs.select_resource('connectomedb2020')[['ligand', 'receptor']].drop_duplicates()
    log.info(f'connectomeDB2020: {len(cn):,} human pairs')
    m = translate(cn).assign(datasets=CONNECTOMEDB)
    if hcop is not None:
        m['orthologs'] = 'HCOP'
    m['key'] = [pair_key(a, b) for a, b in pairs(m)]
    m = m.drop_duplicates('key')

    def in_ccdb(lig, rec):
        lig, rec = set(subunits(lig)), set(subunits(rec))
        if any(lig <= a and rec <= b for a, b in ccdb_sets):
            return 'complex'
        if any(lig <= b and rec <= a for a, b in ccdb_sets):
            return 'reversed'
        return None

    m['in cellchatdb'] = [in_ccdb(a, b) for a, b in pairs(m)]
    log.info(f'connectomeDB2020 pairs in {species}: {len(m):,}; already in CellChatDB (not added): '
             f'{m["in cellchatdb"].value_counts().to_dict()}')
    ccdb.loc[ccdb['key'].isin(set(m['key'])), 'in'] = f'{CCDB}; {CONNECTOMEDB}'
    new = m[m['in cellchatdb'].isna()].drop(columns='in cellchatdb').assign(**{'in': CONNECTOMEDB})
    res = pd.concat([ccdb, new], ignore_index=True)
    from_connectomedb = res['in'] == CONNECTOMEDB

    # --- evidence
    res['pmids'] = [sorted(set(q if isinstance(q, list) else []) | set(pmids_by_key.get(k, [])))
                    for q, k in zip(res['cellchatdb pmids'], res['key'], strict=True)]
    res['evidence'] = res['pmids'].map(lambda q: evidence(q, kind))
    kegg = res['cellchatdb evidence'].fillna('').str.contains('KEGG')
    res.loc[(res['evidence'] == 'none') & kegg, 'evidence'] = 'KEGG only'
    res['n refs'] = res['pmids'].str.len()

    # --- connectomeDB2020's own exclusions, as labels
    exc = translate(pd.read_csv(excluded_csv, dtype=str).dropna(subset=['ligand', 'receptor']))
    reasons = {}
    for (a, b), why in zip(pairs(exc), exc['reason'].str.replace(r'^no\s+', '', regex=True), strict=True):
        reasons.setdefault((a, b), why)

    def rejected(lig, rec, exact):
        lig_genes, rec_genes = subunits(lig), subunits(rec)
        single = len(lig_genes) == 1 and len(rec_genes) == 1
        if exact:
            return reasons.get((lig, rec)) if single else None
        if single:
            return None
        # connectomeDB2020 judged one gene pair (usually on one citation), never the complex
        found = {f'{a}-{b}: {why}' for (a, b), why in reasons.items() if a in lig_genes and b in rec_genes}
        return '; '.join(sorted(found)) or None

    res['connectomedb rejected'] = [rejected(a, b, True) for a, b in pairs(res)]
    res['connectomedb rejected subunit pair'] = [rejected(a, b, False) for a, b in pairs(res)]
    log.info(f'connectomeDB2020 exclusions (labels only): exact pair {res["connectomedb rejected"].notna().sum():,}; '
             f'complex containing an excluded pair {res["connectomedb rejected subunit pair"].notna().sum():,}')

    # --- locations and receptor classes
    loc, loc_used, loc_excluded = gene_locations(op_files['locational'], to_species, args.commercial_location_sources)
    log.info(f'location sources used: {", ".join(loc_used)}')
    log.info(f'location sources left out (non-commercial licence): {", ".join(loc_excluded) or "none"}')
    res['ligand location'] = res['ligand'].map(lambda v: complex_location(v, loc))
    res['receptor location'] = res['receptor'].map(lambda v: complex_location(v, loc))
    res['location source'] = ((res['ligand location'] != 'unknown') | (res['receptor location'] != 'unknown')).map(
        {True: 'OmniPath', False: None})
    cls = receptor_classes(go_files, taxon, to_species)
    res['receptor class'] = res['receptor'].map(lambda v: receptor_class(v, cls))
    fails = from_connectomedb & (~res['ligand location'].isin(['secreted', 'membrane', 'both', 'mixed'])
                                 | ~res['receptor location'].isin(['membrane', 'both', 'mixed']))
    res['location check'] = fails.map({True: 'fails', False: None})
    log.info(f'location check (label only): {fails.sum():,} connectomeDB2020 pairs fail, e.g. '
             f'{res.loc[fails, ["ligand", "receptor"]].head(6).values.tolist()}')

    # --- type
    by_loc = {'secreted': 'Secreted Signaling', 'membrane': 'Cell-Cell Contact'}
    res['type'] = res['cellchatdb type'].fillna(res['ligand location'].map(by_loc))
    res['type source'] = res['cellchatdb type'].notna().map({True: 'CellChatDB', False: None})
    res.loc[res['cellchatdb type'].isna() & res['ligand location'].isin(list(by_loc)), 'type source'] = \
        'ligand location'
    disputed = ((res['cellchatdb type'] == 'Cell-Cell Contact') & (res['ligand location'] == 'secreted')) | \
               ((res['cellchatdb type'] == 'Secreted Signaling') & (res['ligand location'] == 'membrane'))
    res['type check'] = disputed.map({True: 'disputed', False: None})

    # --- pathway
    lig_pathways = ccdb.assign(g=ccdb['ligand'].str.split('_')).explode('g').groupby('g')['cellchatdb pathway'].agg(
        set)

    def family(lig):
        """The letters a ligand symbol starts with ('Wnt5a' -> 'WNT'); the whole symbol if it starts otherwise."""
        first = subunits(lig)[0]
        letters = re.match(r'[A-Za-z]+', first)
        return (letters.group(0) if letters else first).upper()
    fam_pathways = ccdb.assign(f=ccdb['ligand'].map(family)).groupby('f')['cellchatdb pathway'].agg(set)

    def pathway(lig, own):
        if isinstance(own, str) and own:
            return own, 'CellChatDB'
        found = lig_pathways.get(subunits(lig)[0], set())
        if len(found) == 1:
            return next(iter(found)), 'CellChatDB (same ligand)'
        fam = fam_pathways.get(family(lig), set())
        if len(fam) == 1:
            return next(iter(fam)), 'CellChatDB (ligand family)'
        return family(lig), 'ligand family'

    res[['pathway', 'pathway source']] = [pathway(a, q) for a, q in
                                          zip(res['ligand'], res['cellchatdb pathway'], strict=True)]

    # --- write
    res = res.reindex(columns=COLUMNS)
    counts = {c: {str(k) if pd.notna(k) else 'empty': int(v) for k, v in res[c].value_counts(dropna=False).items()}
              for c in LABEL_COUNTS}
    for c, v in counts.items():
        log.info(f'{c}: {v}')
    log.info('evidence by database:\n' + pd.crosstab(res['evidence'], res['in']).to_string())
    out.parent.mkdir(parents=True, exist_ok=True)
    write_atomically(out, lambda tmp: res.to_csv(tmp, index=False))
    today = datetime.date.today().isoformat()
    meta = {
        'species': species, 'pairs': len(res), 'columns': COLUMNS,
        'licence': 'GPL-3.0-or-later; derived from CellChatDB v2 (GPL-3) and connectomeDB2020 (CC BY 4.0, '
                   'Hou et al. 2020)',
        'modified': today,
        'sources': {
            'CellChatDB': {'table': f'CellChatDB.{ccdb_name}', 'url': CELLCHAT_URL.format(db=ccdb_name),
                           'commit': CELLCHAT_COMMIT, 'sha256': CELLCHAT_SHA256[ccdb_name]},
            'connectomeDB2020': {'pairs': f'liana {li.__version__} select_resource("connectomedb2020")',
                                 'supplement': CONNECTOMEDB_URL, 'sha256': CONNECTOMEDB_SHA256},
            'HCOP': None if hcop is None else {'min_evidence': HCOP_MIN_EVIDENCE, 'one_to_many': 1},
            'OmniPath': {'client': f'omnipath {importlib.metadata.version("omnipath")}',
                         'location sources used': loc_used,
                         'location sources excluded': {d: NON_COMMERCIAL[d] for d in loc_excluded}},
            'GO': {'service': 'QuickGO downloadSearch, is_a descendants', 'terms': GO_TERMS,
                   'taxa': sorted({TAXON['human'], taxon or TAXON['human']})},
            'PubMed': 'NCBI E-utilities efetch (publication types, MeSH)',
        },
        'inputs sha256': {str(f.relative_to(cache)) if f.is_relative_to(cache) else f.name: sha256(f) for f in inputs},
        'label counts': counts,
    }
    Path(f'{out}.json').write_text(json.dumps(meta, indent=2) + '\n')
    log.info(f'saved {out} ({len(res):,} pairs) and {out}.json')


if __name__ == '__main__':
    main()
