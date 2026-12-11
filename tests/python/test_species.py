"""bin/core/species.py: species files and the gene sets for the QC metrics."""
import gzip
import sys
from pathlib import Path

import pandas as pd
import pytest

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / 'bin'))
from core import species  # noqa: E402


def genes(*names):
    return pd.DataFrame(index=pd.Index(names))


@pytest.mark.parametrize('name', ['mouse', 'human'])
def test_shipped_species_files_load(name):
    spec = species.load(name)
    assert set(species.SETS) <= set(spec['gene_sets'])
    assert spec['damage_panel'] and spec['resources']


def test_unknown_species_names_the_known_ones():
    with pytest.raises(ValueError, match='Known species: .*mouse'):
        species.load('dodo')


def test_bad_rules_are_reported(tmp_path):
    f = tmp_path / 'bad.yaml'
    f.write_text("name: bad\ngene_sets:\n  mito: {suffix: x}\n  rrna: {names: '('}\n")
    with pytest.raises(ValueError, match='unknown rules.*not a valid regular expression'):
        species.load(f)


def test_mouse_sets():
    var = genes('mt-Co1', 'mt-Rnr2', 'Rn45s', 'Rn18s-rs5', 'Rn7sk', 'Lars2', 'Rpl3', 'Rps27a', 'Rplp0', 'Rps6ka1',
                'Rps6kb1', 'Hba-a1', 'Hbb-bs', 'Actb')
    sets = species.gene_sets(var, species.load('mouse'))
    hits = {k: list(var.index[m]) for k, m in sets.items()}
    assert hits['mito'] == ['mt-Co1', 'mt-Rnr2']
    assert hits['rrna'] == ['Rn45s', 'Rn18s-rs5']          # nuclear rRNA only: not 7SK, not Lars2
    assert hits['ribo'] == ['Rpl3', 'Rps27a', 'Rplp0']    # not the Rps6k kinases
    assert hits['hemo'] == ['Hba-a1', 'Hbb-bs']


def test_matching_ignores_case():
    """One rule serves mouse (Title case) and other species (upper case)."""
    sets = species.gene_sets(genes('MT-CO1', 'RN45S', 'RPL3'), species.load('mouse'))
    assert sets['mito'][0] and sets['rrna'][1] and sets['ribo'][2]


def test_human_sets():
    var = genes('MT-ND1', 'RNA45SN1', 'RNA5-8SN2', 'RPL3', 'RPS6KA1', 'HBA1', 'HBB', 'ACTB')
    hits = {k: list(var.index[m]) for k, m in species.gene_sets(var, species.load('human')).items()}
    assert hits == {'mito': ['MT-ND1'], 'rrna': ['RNA45SN1', 'RNA5-8SN2'], 'ribo': ['RPL3'], 'hemo': ['HBA1', 'HBB']}


def test_a_gtf_places_genes_by_chromosome_and_biotype(tmp_path):
    gtf = tmp_path / 'genes.gtf.gz'
    with gzip.open(gtf, 'wt') as f:
        f.write('#!header\n')
        f.write('MT\tx\tgene\t1\t9\t.\t+\t.\tgene_id "G1"; gene_name "COX1"; gene_biotype "protein_coding";\n')
        f.write('17\tx\tgene\t1\t9\t.\t+\t.\tgene_id "G2"; gene_name "Rn45s-like"; gene_biotype "rRNA";\n')
        f.write('17\tx\texon\t1\t9\t.\t+\t.\tgene_id "G2"; gene_name "Rn45s-like";\n')
        f.write('1\tx\tgene\t1\t9\t.\t+\t.\tgene_id "G3"; gene_type "lncRNA";\n')
    table = species.read_gtf_genes(gtf)
    assert list(table.index) == ['COX1', 'Rn45s-like', 'G3'] and table.loc['G3', 'biotype'] == 'lncRNA'
    # var by name, and var by gene ID: both get the annotation
    for var in (genes('COX1', 'Rn45s-like', 'Actb'), genes('G1', 'G2', 'G9')):
        sets = species.gene_sets(species.annotate(var, table), species.load('mouse'))
        assert list(sets['mito']) == [True, False, False]
        assert list(sets['rrna']) == [False, True, False]


def test_report_and_damage_panel():
    var = genes('mt-Co1', 'MALAT1', 'Cdk8')
    spec = species.load('mouse')
    assert species.report(var, spec)['mito'] == {'n': 1, 'examples': ['mt-Co1']}
    assert species.report(var, spec)['rrna']['n'] == 0
    panel = species.damage_panel(var.index, spec)
    assert set(panel) == {'MALAT1', 'Cdk8'} and 'nuclear' in panel['MALAT1']


@pytest.mark.parametrize('text, message', [
    ('', 'expected a mapping'),
    ('name: e\ngene_sets:\n  mito:\n', 'no rules'),
    ('name: e\ngene_sets:\n  rrna: {prefix: [x]}\n', 'no gene set mito'),
    ("name: e\ngene_sets:\n  mito: {names: ['A', 'B']}\n", 'one regular expression'),
    ('name: e\ngene_sets: [1, 2]\n', 'must be a mapping'),
    ('name: [e\n', 'not valid YAML'),
])
def test_malformed_species_files_name_the_problem(tmp_path, text, message):
    f = tmp_path / 'e.yaml'
    f.write_text(text)
    with pytest.raises(ValueError, match=message):
        species.load(f)


def test_gene_ids_sharing_a_name_are_all_placed(tmp_path):
    gtf = tmp_path / 'genes.gtf'
    gtf.write_text(''.join(f'17\tx\tgene\t1\t9\t.\t+\t.\tgene_id "R{i}"; gene_name "Rn5s"; gene_biotype "rRNA";\n'
                           for i in range(3)))
    var = species.annotate(genes('R0', 'R1', 'R2'), species.read_gtf_genes(gtf))
    assert list(var['biotype']) == ['rRNA'] * 3


def test_a_gene_id_beats_a_shared_symbol(tmp_path):
    gtf = tmp_path / 'genes.gtf'
    gtf.write_text('1\tx\tgene\t1\t9\t.\t+\t.\tgene_id "E1"; gene_name "Dup"; gene_biotype "protein_coding";\n'
                   'MT\tx\tgene\t1\t9\t.\t+\t.\tgene_id "E2"; gene_name "Dup"; gene_biotype "Mt_rRNA";\n')
    var = genes('E1', 'E2')
    out = species.annotate(var, species.read_gtf_genes(gtf), names=pd.Series(['Dup', 'Dup'], index=var.index))
    assert list(out['chromosome']) == ['1', 'MT']


def test_a_gene_found_by_id_never_takes_a_field_from_a_namesake(tmp_path):
    # E1 is in the GTF without a biotype; E2 shares its name and has one. E1 keeps its own value.
    gtf = tmp_path / 'genes.gtf'
    gtf.write_text('MT\tx\tgene\t1\t9\t.\t+\t.\tgene_id "E2"; gene_name "Dup"; gene_biotype "Mt_rRNA";\n'
                   '1\tx\tgene\t1\t9\t.\t+\t.\tgene_id "E1"; gene_name "Dup";\n')
    var = genes('E1').assign(biotype='kept')
    out = species.annotate(var, species.read_gtf_genes(gtf), names=pd.Series(['Dup'], index=var.index))
    assert out.loc['E1', 'biotype'] == 'kept'
    assert out.loc['E1', 'chromosome'] == '1'
