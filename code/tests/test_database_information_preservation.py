"""Compatibility and bug-fix checks for the established database conventions."""
import csv
import json
import os
import subprocess
import sys
from pathlib import Path
from types import SimpleNamespace

import pytest

DATABASE_DIR = Path(__file__).resolve().parents[1] / 'database'
sys.path.insert(0, str(DATABASE_DIR))
import build_funczyme_database as build


def record(index='1', **changes):
    return {**dict(INDEX=index, ENZYME_COMMON_NAME='enzyme', ENZYME_FULL_NAME='transferase',
                   SPECIES='Genus species', GENBANK_PROT='ABC12345.1', TITLE='An assay',
                   DOI='10.example/assay', SUBSTRATE='substrate'), **changes}


def ingest(records):
    enzymes, compounds, lookup = {}, {}, {}
    logs = {k: set() for k in ('SUBSTRATE', 'DONOR', 'ACCEPTOR', 'PRODUCT')}
    for row in records:
        build.ingest_enzyme_record(row, enzymes, compounds, lookup, logs)
    return enzymes, compounds


@pytest.mark.parametrize('name,species,expected', [
    ('HPT1', 'Actaea racemosa', 'Arac_HPT1'),
    ('Arac_HPT1', 'Actaea racemosa', 'Arac_HPT1'),
    ('UGT75L21', 'Stevia rebaudiana', 'Sreb_UGT75L21'),
    ('AkUGT75L21', 'Angelica keiskei', 'Akei_AkUGT75L21'),
    ('6-GT', 'Dorotheanthus bellidiformis', 'Dbel_6-GT'),
    ('enzyme', 'Malus x domestica', 'Mdom_enzyme'),
    ('enzyme', 'Malus × domestica Borkh.', 'Mdom_enzyme'),
])
def test_established_species_qualified_names(name, species, expected):
    assert build.qualify_enzyme_name(name, species) == expected
    enzyme = build.Enzyme(name, organism=species)
    assert enzyme.common_name == expected
    assert enzyme.enzyme_id == expected + '_NA'


@pytest.mark.parametrize('species', ['', 'NA', 'Dianthus', 'Avena spp.'])
def test_incomplete_species_is_flagged_without_inventing_a_code(species, capsys):
    assert build.qualify_enzyme_name('enzyme', species) == 'enzyme'
    assert 'cannot derive species prefix' in capsys.readouterr().err


def test_original_accession_priority_and_na_fallback():
    identifiers = dict(GENBANK_PROT='protein', SWISSPROT_ID='swiss', UNIPROT_ID='uniprot',
                       ALT_ID='gene', GENBANK_NUC='nucleotide')
    for field, accession in list(identifiers.items()):
        e = build.Enzyme('Arac_HPT1', organism='Actaea racemosa', sequence_ids=dict(identifiers))
        assert e.enzyme_id == 'Arac_HPT1_' + accession
        del identifiers[field]
    assert build.Enzyme('Arac_HPT1', organism='Actaea racemosa').enzyme_id == 'Arac_HPT1_NA'


def test_different_species_get_distinct_legible_ids():
    enzymes, _ = ingest([record(), record('2', SPECIES='Other species')])
    assert set(enzymes) == {'Gspe_enzyme_ABC12345.1', 'Ospe_enzyme_ABC12345.1'}


def test_missing_sequence_information_does_not_change_publication_grouping():
    enzymes, _ = ingest([record('1', GENBANK_PROT=''),
                         record('2', GENBANK_PROT='', TITLE='Other paper', DOI='10.example/other')])
    assert set(enzymes) == {'Gspe_enzyme_NA'}
    assert enzymes['Gspe_enzyme_NA'].row_index == {'1', '2'}
    assert len(enzymes['Gspe_enzyme_NA'].citations) == 2


def test_supplemental_metadata_fills_blanks_without_new_ids_or_types():
    enzymes, _ = ingest([record(), record('2', GENBANK_NUC='AB123456', KINGDOM='Plantae')])
    assert set(enzymes) == {'Gspe_enzyme_ABC12345.1'}
    enzyme = next(iter(enzymes.values()))
    assert enzyme.sequence_ids['GENBANK_NUC'] == 'AB123456'
    assert enzyme.additional_metadata['KINGDOM'] == 'Plantae'


def test_conflicting_metadata_is_flagged_without_changing_grouping(capsys):
    enzymes, _ = ingest([record('1', UNIPROT_ID='P11111'), record('2', UNIPROT_ID='P22222')])
    assert set(enzymes) == {'Gspe_enzyme_ABC12345.1'}
    assert next(iter(enzymes.values())).sequence_ids['UNIPROT_ID'] == 'P11111'
    warning = capsys.readouterr().err
    assert 'source row 2' in warning and 'P11111' in warning and 'P22222' in warning


def test_species_code_collision_is_reported_not_hashed(capsys):
    enzymes, _ = ingest([record(), record('2', SPECIES='Genus specialis')])
    assert set(enzymes) == {'Gspe_enzyme_ABC12345.1'}
    assert 'conflicting organism' in capsys.readouterr().err


def test_title_and_pmid_citations_survive_without_doi():
    enzymes, _ = ingest([record('1', DOI=''), record('2', DOI=''),
                         record('3', DOI='NA', TITLE='', PMID='12345')])
    enzyme = next(iter(enzymes.values()))
    assert len(enzyme.citations) == 2
    assert {i for c in enzyme.citations for i in c['row_index']} == {'1', '2', '3'}
    assert any(c['PMID'] == '12345' for c in enzyme.citations)


def test_missing_participant_representation_stays_compatible():
    enzymes, compounds = ingest([record(SUBSTRATE='', DONOR='NA', ACCEPTOR='', PRODUCT='')])
    assert set(compounds) == {'NA'}
    reaction = next(iter(next(iter(enzymes.values())).reactions)).to_dict()
    assert all(reaction[k] == ['NA'] for k in ('substrates', 'donors', 'acceptors', 'products'))


def test_alias_collisions_are_reported_with_source_rows(tmp_path, capsys):
    path = tmp_path / 'compounds.tsv'
    path.write_text('ROW_ID\tCOMPOUND_NAME\n1\tfirst; shared\n2\tsecond; shared\n')
    build.import_substrate_file(str(path))
    warning = capsys.readouterr().err
    assert "'shared'" in warning and '1, 2' in warning


def test_sequence_retrieval_rekeys_registry_and_fasta_consistently(tmp_path, monkeypatch):
    enzymes, _ = ingest([record(GENBANK_PROT='ABC12345')])
    monkeypatch.setattr(build, 'fetch_fasta', lambda accession, _: '>remote\nMTEST\n' if accession.endswith('.1') else None)
    fasta = tmp_path / 'seq.fa'
    build.fetch_sequences_for_enzymes(enzymes, str(fasta), 'test@example.org', 'protein', str(tmp_path / 'fail.log'))
    assert set(enzymes) == {'Gspe_enzyme_ABC12345.1'}
    enzyme = next(iter(enzymes.values()))
    assert enzyme.enzyme_id == enzyme.fasta_id == 'Gspe_enzyme_ABC12345.1'
    assert fasta.read_text().startswith('>Gspe_enzyme_ABC12345.1\n')
    assert next(iter(enzyme.reactions)).to_dict()['enzyme_id'] == enzyme.enzyme_id


def test_sequence_rekey_collision_fails_without_overwriting_a_record():
    enzymes, _ = ingest([record(), record('2', GENBANK_PROT='ABC12345')])
    before = dict(enzymes)
    with pytest.raises(ValueError, match='would overwrite'):
        build.rename_enzyme(enzymes, enzymes['Gspe_enzyme_ABC12345'], 'Gspe_enzyme_ABC12345.1')
    assert enzymes == before
    assert all(k == e.enzyme_id for k,e in enzymes.items())


def test_blast_resolution_restores_accession_id_and_keeps_old_alias(monkeypatch):
    enzymes, _ = ingest([record('1', GENBANK_PROT='')])
    old_id = next(iter(enzymes))
    hit = SimpleNamespace(hit_def='protein [Genus species]', accession='ABC12345.1',
                          hsps=[SimpleNamespace(identities=5, align_length=5, gaps=0)])
    monkeypatch.setattr(build.NCBIWWW, 'qblast', lambda *a, **k: SimpleNamespace(close=lambda: None))
    monkeypatch.setattr(build.NCBIXML, 'read', lambda *_: SimpleNamespace(alignments=[hit]))
    build.resolve_accessions_via_blast(enzymes, {e: 'MTEST' for e in enzymes.values()}, 'test@example.org', request_delay=0)
    assert set(enzymes) == {'Gspe_enzyme_ABC12345.1'}
    enzyme = next(iter(enzymes.values()))
    assert enzyme.alt_enzyme_id == old_id
    assert enzyme.enzyme_id == 'Gspe_enzyme_ABC12345.1'


def test_build_is_semantically_stable_for_compatible_rows(tmp_path):
    compound_path = tmp_path / 'compounds.tsv'
    compound_path.write_text('ROW_ID\tCOMPOUND_NAME\n1\tsubstrate\n')
    rows = [record(), record('2', SPECIES='Other species'), record('3', DOI='', PRODUCT='product')]
    outputs = []
    for seed, ordered in [('1', rows), ('2', list(reversed(rows)))]:
        activity = tmp_path / f'activities{seed}.tsv'
        with activity.open('w') as f:
            writer = csv.DictWriter(f, fieldnames=sorted({k for r in rows for k in r}), delimiter='\t')
            writer.writeheader(); writer.writerows(ordered)
        db = tmp_path / f'db{seed}.json'
        subprocess.run([sys.executable, str(DATABASE_DIR/'build_funczyme_database.py'),
                        '--compound_file', str(compound_path), '--activity_file', str(activity),
                        '--output_db', str(db), '--output_fasta', str(tmp_path/f'seq{seed}.fa'),
                        '--person', 'test', '--skip_kingdom_check', '--skip_npclassifier'],
                       env={**os.environ, 'PYTHONHASHSEED': seed}, check=True, capture_output=True)
        result = json.loads(db.read_text()); result.pop('log')
        outputs.append(result)
    assert outputs[0] == outputs[1]
