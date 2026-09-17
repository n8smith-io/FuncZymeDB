import csv
import hashlib
import json
import sys
from pathlib import Path
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/'database'))
from export_sequence_review import export_review, difference


@pytest.mark.parametrize('status', ['ambiguous_candidate_sequences', 'reference_sequences_disagree'])
def test_identical_candidates_collapse_and_student_edits_survive(tmp_path, status):
    eid = 'Gspe_GT1_NA'
    e = dict(enzyme_id=eid, common_name='Gspe_GT1', organism='Genus species', source_names=['GT1'],
             sequence_ids={'ALT_ID':'GT1'}, row_index=['1'], fasta_id='NA', citations=[])
    db = tmp_path/'db.json'; report = tmp_path/'report.json'; fasta = tmp_path/'candidates.fa'
    db.write_text(json.dumps({'enzymes':{eid:e}}))
    records = []
    for accession, seq in [('AAA00001','MTEST'),('AAA00002','MTEST'),('AAA00003','MTEAT')]:
        records.append(dict(accession=accession, provider='protein', length=len(seq), name='transferase',
                            organism='Genus species', candidate_fasta_id=accession,
                            sequence_sha256=hashlib.sha256(seq.encode()).hexdigest(),
                            matched_symbols=['GT1'], method='source_accession',
                            taxonomy_evidence={'matches':True,'method':'source_binomial'}))
    fasta.write_text('>AAA00001\nMTEST\n>AAA00002\nMTEST\n>AAA00003\nMTEAT\n')
    report.write_text(json.dumps([dict(enzyme_id=eid,status=status,
                                     candidate_fasta=str(fasta),candidates=records)]))
    assert export_review(db,report,tmp_path) == dict(unresolved=1,candidate_sequence_rows=2,ambiguous=1)
    with (tmp_path/'unresolved_candidates.tsv').open() as f:
        candidates = list(csv.DictReader(f,delimiter='\t'))
    assert any(c['accessions']=='AAA00001; AAA00002' for c in candidates)
    assert any(c['sequence_difference'].startswith('1 residue differences') for c in candidates)
    with (tmp_path/'unresolved_enzymes.tsv').open() as f:
        reader=csv.DictReader(f,delimiter='\t'); fields=reader.fieldnames; rows=list(reader)
    assert 'details' not in fields and 'taxonomy_evidence' not in fields
    rows[0].update(reviewer='AB', review_notes='Checked the supplement', chosen_accession='AAA00003')
    with (tmp_path/'unresolved_enzymes.tsv').open('w') as f:
        writer=csv.DictWriter(f,fieldnames=fields,delimiter='\t');writer.writeheader();writer.writerows(rows)
    export_review(db,report,tmp_path)
    with (tmp_path/'unresolved_enzymes.tsv').open() as f:
        assert next(csv.DictReader(f,delimiter='\t'))['reviewer']=='AB'
    assert 'Checked the supplement' in (tmp_path/'review_decisions.tsv').read_text()
    e['fasta_id']=eid;db.write_text(json.dumps({'enzymes':{eid:e}}))
    export_review(db,report,tmp_path)
    assert 'AAA00003' in (tmp_path/'review_decisions.tsv').read_text()


def test_fragment_and_sequence_differences_are_descriptive_not_assignments():
    assert difference('TEST','MTESTTAIL') == 'exact 4-aa segment of longest comparison sequence'
    assert difference('MTEST','MTEAT').startswith('1 residue differences')
    assert difference('MOTHER','MTESTTAIL').endswith('residue alignment needed')
