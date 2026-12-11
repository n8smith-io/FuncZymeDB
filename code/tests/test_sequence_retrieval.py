"""Reject plausible but incorrect sequence assignments at ingestion boundaries."""
import io
import json
import sys
from pathlib import Path

import pytest
from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqFeature import SeqFeature, FeatureLocation
from Bio.SeqRecord import SeqRecord

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'database'))
import sequence_retrieval as sr
import build_funczyme_database as build
from sequence_discovery import DiscoveryClient

@pytest.fixture(autouse=True)
def taxonomy_is_offline(monkeypatch):
    monkeypatch.setattr(DiscoveryClient, 'organism_evidence',
                        lambda self, source, returned: dict(matches=bool(sr.binomial(source)) and
                            sr.binomial(source)==sr.binomial(returned),method='test_binomial'))


def remote(sequence='MTEST', organism='Genus species', accession='ABC12345.2'):
    return dict(records=[dict(sequence=sequence, organism=organism, accession=accession,
                              name='Documented transferase', taxonomy=[])],
                retrieved_at='2026-09-16', response_sha256='test')


def resolve(tmp_path, monkeypatch, enzyme, response):
    calls = []
    def fetch(self, key):
        calls.append(key)
        return response
    monkeypatch.setattr(sr.SequenceClient, 'fetch', fetch)
    fasta = tmp_path / 'seq.fa'
    reports = sr.fetch_validated_sequences({enzyme.enzyme_id: enzyme}, str(fasta), 'test@example.org',
                                           tmp_path/'cache', tmp_path/'report.json')
    return reports[0], fasta.read_text(), calls


def enzyme(name='enzyme', organism='Genus species', **ids):
    return build.Enzyme(name, organism=organism, sequence_ids=ids or dict(GENBANK_PROT='ABC12345'))


def test_mixed_columns_and_aliases_are_classified_without_guessing():
    groups, unsupported = sr.accession_candidates(dict(UNIPROT_ID='At2g36800;Q9LZP1', GENBANK_NUC='CAN67608.1.pro'))
    assert groups == [('UNIPROT_ID', [('uniprot', 'Q9LZP1')]), ('GENBANK_NUC', [('protein', 'CAN67608.1')])]
    assert unsupported == [dict(field='UNIPROT_ID', value='At2g36800')]


def test_validated_result_preserves_source_id_and_fills_missing_name(tmp_path, monkeypatch):
    e = enzyme(name='GT I')
    report, fasta, _ = resolve(tmp_path, monkeypatch, e, remote())
    assert e.enzyme_id == e.fasta_id == 'Gspe_GT_I_ABC12345'
    assert e.common_name == 'Gspe_GT I'
    assert e.full_name == 'Documented transferase'
    assert report['resolved_accessions'] == ['ABC12345.2']
    assert fasta == '>Gspe_GT_I_ABC12345\nMTEST\n'


@pytest.mark.parametrize('response,status', [
    (remote(organism='Other species'), 'organism_mismatch'),
    (remote(sequence='MTEST*BAD'), 'no_usable_translation'),
    (dict(records=[]), 'no_usable_translation'),
    (dict(records=remote()['records']+remote(sequence='MOTHER')['records']), 'ambiguous_candidate_sequences'),
    (dict(records=[], error='HTTPError: 404'), 'fetch_error'),
])
def test_rejects_unusable_or_conflicting_responses(tmp_path, monkeypatch, response, status):
    e = enzyme()
    report, fasta, _ = resolve(tmp_path, monkeypatch, e, response)
    assert report['status'] == status
    assert fasta == '' and e.fasta_id == 'NA'


@pytest.mark.parametrize('name', ['UGT71G1 F148V', 'Os79 H122A/L123A', 'GT variant 5'])
def test_mutants_do_not_get_reference_sequences(tmp_path, monkeypatch, name):
    report, fasta, calls = resolve(tmp_path, monkeypatch, enzyme(name=name), remote())
    assert report['status'] == 'variant_requires_curated_sequence'
    assert fasta == '' and calls


def test_multiple_accessions_with_identical_sequences_are_resolved(tmp_path, monkeypatch):
    e = enzyme(GENBANK_PROT='AAB81682.1, AAB81683.1')
    report, fasta, calls = resolve(tmp_path, monkeypatch, e, remote())
    assert report['status'] == 'resolved'
    assert 'MTEST' in fasta and len(calls)==2


def test_missing_species_does_not_pass_validation(tmp_path, monkeypatch):
    report, fasta, _ = resolve(tmp_path, monkeypatch, enzyme(organism='NA'), remote())
    assert report['status'] == 'missing_source_organism' and not fasta


def test_genbank_translation_and_version_checks():
    r = SeqRecord(Seq('ATGACT'), id='AB123456.2', name='AB123456', description='test')
    r.annotations = dict(molecule_type='DNA', organism='Genus species')
    r.features = [SeqFeature(FeatureLocation(0,6), type='CDS',
                            qualifiers=dict(translation=['MT'], protein_id=['ABC12345.1'], product=['enzyme']))]
    handle = io.StringIO(); SeqIO.write(r, handle, 'genbank')
    records = sr.parse_genbank(handle.getvalue(), 'nuccore', 'AB123456')
    assert records[0]['sequence'] == 'MT' and records[0]['accession'] == 'ABC12345.1'
    with pytest.raises(ValueError, match='matching accession'):
        sr.parse_genbank(handle.getvalue(), 'nuccore', 'AB123456.1')


def test_uniprot_secondary_accession_but_not_isoform_is_accepted():
    payload = json.dumps(dict(primaryAccession='Q9M156', secondaryAccessions=['Q12345'],
                             sequence=dict(value='MTEST'), organism=dict(scientificName='Genus species')))
    assert sr.parse_uniprot(payload, 'Q12345')[0]['accession'] == 'Q9M156'
    with pytest.raises(ValueError):
        sr.parse_uniprot(payload, 'Q9M156-2')


def test_cache_prevents_repeat_requests(tmp_path, monkeypatch):
    class Response(io.BytesIO):
        pass
    payload = json.dumps(dict(primaryAccession='Q9M156', sequence=dict(value='MTEST'))).encode()
    calls = []
    def request(*a, **k):
        calls.append(a)
        return Response(payload)
    monkeypatch.setattr(sr, 'urlopen', request)
    client = sr.SequenceClient(tmp_path, 'test@example.org')
    first = client.fetch(('uniprot', 'Q9M156'))
    assert client.fetch(('uniprot', 'Q9M156')) == first
    assert len(calls) == 1


def test_conflicting_identifiers_do_not_silently_choose_a_sequence(tmp_path, monkeypatch):
    e = enzyme(GENBANK_PROT='ABC12345', UNIPROT_ID='Q9M156')
    monkeypatch.setattr(sr.SequenceClient, 'fetch', lambda self, key: remote(sequence='MTEST' if key[0] == 'protein' else 'MOTHER'))
    report = sr.fetch_validated_sequences({e.enzyme_id:e}, str(tmp_path/'seq.fa'), 'test@example.org', tmp_path/'cache', tmp_path/'report.json')[0]
    assert report['status'] == 'ambiguous_candidate_sequences'
    assert e.fasta_id == 'NA'


def test_merged_organism_conflict_cannot_acquire_a_sequence(tmp_path, monkeypatch):
    e = enzyme()
    e._source_organisms.add('Genus specialis')
    report, fasta, _ = resolve(tmp_path, monkeypatch, e, remote())
    assert report['status'] == 'conflicting_source_organisms' and not fasta


def test_normalized_name_collision_is_explicit():
    enzymes, compounds, lookup = {}, {}, {}
    logs = {k:set() for k in ('SUBSTRATE','DONOR','ACCEPTOR','PRODUCT')}
    row = dict(INDEX='1', SPECIES='Genus species', ENZYME_COMMON_NAME='GT I')
    build.ingest_enzyme_record(row, enzymes, compounds, lookup, logs)
    with pytest.raises(ValueError, match='same FASTA-safe ID'):
        build.ingest_enzyme_record({**row, 'INDEX':'2', 'ENZYME_COMMON_NAME':'GT_I'}, enzymes, compounds, lookup, logs)


def test_later_source_accessions_can_resolve_to_identical_sequences(tmp_path, monkeypatch):
    e = enzyme()
    build.merge_enzyme_metadata(e, enzyme(GENBANK_PROT='ABC54321'), '2')
    report, fasta, _ = resolve(tmp_path, monkeypatch, e, remote())
    assert report['status'] == 'resolved' and 'MTEST' in fasta


def test_gene_ids_are_not_misread_as_protein_accessions():
    groups, unsupported=sr.accession_candidates(dict(ALT_ID='LOC100265923;TEA006435'))
    assert not groups and len(unsupported)==2
    assert sr.accession_candidates(dict(GENBANK_PROT='ABC1234567'))[0][0][1]==[('protein','ABC1234567')]


def test_output_cannot_truncate_its_sequence_cache(tmp_path):
    import subprocess
    root=Path(__file__).resolve().parents[2]
    fasta=tmp_path/'seq.fa'; fasta.write_text('>keep\nMTEST\n')
    completed=subprocess.run([sys.executable, str(root/'code/database/build_funczyme_database.py'),
                              '--compound_file', str(root/'data/templates/compound_data.tsv'),
                              '--activity_file', str(root/'data/templates/activity_data.tsv'),
                              '--output_db', str(tmp_path/'db.json'), '--output_fasta', str(fasta),
                              '--seq_cache', str(fasta), '--person', 'test'], capture_output=True,text=True)
    assert completed.returncode != 0 and 'distinct' in completed.stderr
    assert fasta.read_text()=='>keep\nMTEST\n'


def test_refseq_separator_repaired_but_uniprot_versions_not_reinterpreted():
    groups, unsupported=sr.accession_candidates(dict(GENBANK_NUC='NM121711',UNIPROT_ID='O23406.2'))
    assert groups==[('GENBANK_NUC',[('nuccore','NM_121711')])]
    assert unsupported[0]['value']=='O23406.2'
    assert 'historical sequence' in unsupported[0]['reason']
