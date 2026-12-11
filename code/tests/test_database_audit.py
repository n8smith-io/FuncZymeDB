"""The release audit must catch links and sequence evidence broken after build."""
import csv
import hashlib
import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'database'))
import audit_database
import build_funczyme_database as build


def test_audit_detects_sequence_and_provenance_corruption(tmp_path):
    row = dict(INDEX='1', SPECIES='Genus species', ENZYME_COMMON_NAME='enzyme',
               TITLE='Evidence', SUBSTRATE='substrate', CURATED_BY='AB')
    activity = tmp_path/'activity.tsv'
    with activity.open('w') as handle:
        writer=csv.DictWriter(handle, fieldnames=list(row), delimiter='\t')
        writer.writeheader(); writer.writerow(row)
    enzymes, compounds = {}, {}
    build.ingest_enzyme_record(row, enzymes, compounds, {}, {k:set() for k in ('SUBSTRATE','DONOR','ACCEPTOR','PRODUCT')})
    e = next(iter(enzymes.values())); e.fasta_id=e.enzyme_id
    database=tmp_path/'db.json'; fasta=tmp_path/'seq.fa'; report=tmp_path/'report.json'
    build.export_data(enzymes, compounds, str(database))
    fasta.write_text(f'>{e.enzyme_id}\nMTEST\n')
    report.write_text(json.dumps([dict(enzyme_id=e.enzyme_id, status='resolved', sequence_sha256=hashlib.sha256(b'MTEST').hexdigest())]))
    assert not audit_database.audit(activity,database,fasta,report)['errors']
    fasta.write_text(f'>{e.enzyme_id}\nMOTHER\n')
    db=json.loads(database.read_text()); db['reactions']['1']['reaction_metadata']['CURATED_BY']='XX'
    database.write_text(json.dumps(db))
    errors=audit_database.audit(activity,database,fasta,report)['errors']
    assert any('sequence evidence mismatch' in error for error in errors)
    assert any('changed reaction evidence' in error for error in errors)


def test_audit_accepts_normalization_but_catches_lost_original_cells(tmp_path):
    row = dict(INDEX='1', SPECIES='Juglans regia', ENZYME_COMMON_NAME='JrGGT2', ALT_ID='NA;UGT84A74')
    activity = tmp_path/'activity.tsv'
    with activity.open('w') as handle:
        writer = csv.DictWriter(handle, fieldnames=list(row), delimiter='\t')
        writer.writeheader(); writer.writerow(row)
    enzymes, compounds = {}, {}
    build.ingest_enzyme_record(row, enzymes, compounds, {}, {k:set() for k in ('SUBSTRATE','DONOR','ACCEPTOR','PRODUCT')})
    database = tmp_path/'db.json'; fasta = tmp_path/'seq.fa'
    build.export_data(enzymes, compounds, str(database)); fasta.write_text('')
    result = audit_database.audit(activity, database, fasta)
    assert not result['errors']
    assert not any(i['kind'] == 'merged_source_conflict' for i in result['issues'])
    db = json.loads(database.read_text())
    e = next(iter(db['enzymes'].values()))
    e['source_annotations'][0]['sequence_ids']['ALT_ID'] = 'UGT84A74'
    database.write_text(json.dumps(db))
    assert 'changed source annotation: 1/ALT_ID' in audit_database.audit(activity, database, fasta)['errors']
