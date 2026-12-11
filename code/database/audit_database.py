#!/usr/bin/env python3
"""Audit assembled JSON/FASTA against activity input without changing evidence."""
import argparse
import csv
import hashlib
import json
import re
import unicodedata
from collections import Counter, defaultdict
from pathlib import Path

from Bio import SeqIO
from enzyme_identifiers import normalize_identifier_cell, IDENTIFIER_FIELDS


def present(value):
    return str(value or '').strip().upper() not in {'', 'NA', 'N/A', 'NONE', 'NULL', 'NAN'}


def audit(activity, database, fasta, sequence_report=None):
    with open(activity) as handle:
        rows = list(csv.DictReader(handle, delimiter='\t'))
    source = {r['INDEX']:r for r in rows}
    db = json.loads(Path(database).read_text())
    enzymes, reactions, compounds = (db[k] for k in ('enzymes','reactions','compounds'))
    errors, issues = [], []
    sequences = list(SeqIO.parse(fasta, 'fasta'))
    by_fasta = {r.id:str(r.seq) for r in sequences}
    if len(source) != len(rows):
        errors.append('duplicate source INDEX')
    if len(by_fasta) != len(sequences):
        errors.append('duplicate FASTA identifiers')
    if set(source) != set(reactions):
        errors.append('source/reaction INDEX mismatch')
    for eid, e in enzymes.items():
        if eid != e['enzyme_id'] or re.search(r'\s',eid):
            errors.append(f'invalid enzyme identifier: {eid}')
        if set(e['row_index']) != set(e['reactions']):
            errors.append(f'source/reaction mismatch: {eid}')
        if e['fasta_id'] != 'NA' and e['fasta_id'] not in by_fasta:
            errors.append(f'missing FASTA sequence: {eid}')
        if 'source_annotations' in e:
            annotations = {a['row_index']: a for a in e['source_annotations']}
            if set(annotations) != set(e['row_index']) or len(annotations) != len(e['source_annotations']):
                errors.append(f'source annotation rows mismatch: {eid}')
            for index, annotation in annotations.items():
                row = source.get(index, {})
                expected = {'common_name': row.get('ENZYME_COMMON_NAME', '')}
                actual = {'common_name': annotation.get('common_name'), **annotation.get('sequence_ids', {})}
                expected.update({k: row.get(k, '') for k in IDENTIFIER_FIELDS})
                for field, value in expected.items():
                    value = unicodedata.normalize('NFC', str(value).strip()) or 'NA'
                    if actual.get(field) != value:
                        errors.append(f'changed source annotation: {index}/{field}')
        for index in e['row_index']:
            if index not in source or index not in reactions or reactions[index]['enzyme_id'] != eid:
                errors.append(f'broken enzyme/reaction link: {eid}/{index}')
                continue
            row = source[index]
            for field, value in {'SPECIES':e['organism'], **e['sequence_ids'], **e['additional_metadata']}.items():
                expected = normalize_identifier_cell(row.get(field)) if field in IDENTIFIER_FIELDS else row.get(field, '').strip()
                if present(expected) and expected != value:
                    issues.append(dict(kind='merged_source_conflict', enzyme_id=eid, index=index,
                                       field=field, source=row[field], stored=value))
            if any(present(row.get(k)) for k in ('TITLE','DOI','PMID')) and not any(index in c['row_index'] for c in e['citations']):
                errors.append(f'missing citation: {index}')
        if e['common_name'].split('_',1)[-1] in ('NA','UGT','GT','UDPGT'):
            issues.append(dict(kind='generic_or_missing_name', enzyme_id=eid, source_rows=e['row_index']))
        if not present(e['full_name']):
            issues.append(dict(kind='missing_full_name', enzyme_id=eid, source_rows=e['row_index']))
    for index, r in reactions.items():
        if r['enzyme_id'] not in enzymes or index not in enzymes[r['enzyme_id']]['reactions']:
            errors.append(f'broken reaction/enzyme link: {index}')
        for role in ('substrates','donors','acceptors','products'):
            if any(c not in compounds for c in r[role]):
                errors.append(f'broken compound link: {index}/{role}')
        for role in ('donors','acceptors'):
            if set(r[role])-{'NA'}-set(r['substrates']):
                errors.append(f'role not in substrates: {index}/{role}')
        for field, value in r.get('reaction_metadata', {}).items():
            if index in source and present(source[index].get(field)) and value != source[index][field].strip():
                errors.append(f'changed reaction evidence: {index}/{field}')
    referenced = {e['fasta_id'] for e in enzymes.values()} - {'NA'}
    if set(by_fasta)-referenced:
        errors.append('orphan FASTA entries')
    reports = json.loads(Path(sequence_report).read_text()) if sequence_report else []
    if reports and ({r['enzyme_id'] for r in reports} != set(enzymes) or len(reports) != len(enzymes)):
        errors.append('sequence report/enzyme mismatch')
    for r in reports:
        if r['status'] == 'resolved':
            sequence = by_fasta.get(enzymes[r['enzyme_id']]['fasta_id'], '')
            if hashlib.sha256(sequence.encode()).hexdigest() != r['sequence_sha256']:
                errors.append(f'sequence evidence mismatch: {r["enzyme_id"]}')
    candidate_files = {r['candidate_fasta'] for r in reports if r.get('candidate_fasta')}
    candidate_sequences = {}
    for path in candidate_files:
        if not Path(path).exists():
            errors.append(f'missing candidate FASTA: {path}')
            continue
        records = list(SeqIO.parse(path, 'fasta'))
        if len({r.id for r in records}) != len(records):
            errors.append(f'duplicate candidate identifiers: {path}')
        candidate_sequences.update({r.id: str(r.seq) for r in records})
    for r in reports:
        for c in r.get('candidates', []):
            sequence = candidate_sequences.get(c['candidate_fasta_id'], '')
            if not sequence or hashlib.sha256(sequence.encode()).hexdigest() != c['sequence_sha256']:
                errors.append(f'candidate evidence mismatch: {r["enzyme_id"]}/{c["candidate_fasta_id"]}')
    duplicates = defaultdict(list)
    for r in rows:
        duplicates[tuple(r.get(k,'').strip().casefold() for k in ('TITLE','DOI','SPECIES','ENZYME_COMMON_NAME','SUBSTRATE','PRODUCT'))].append(r['INDEX'])
    summary = dict(activity_rows=len(rows), enzymes=len(enzymes), reactions=len(reactions), compounds=len(compounds),
                   fasta_sequences=len(sequences), unique_protein_sequences=len(set(by_fasta.values())),
                   enzymes_with_sequence=sum(e['fasta_id'] != 'NA' for e in enzymes.values()),
                   reactions_with_sequence=sum(enzymes[r['enzyme_id']]['fasta_id'] != 'NA' for r in reactions.values()),
                   structural_errors=len(errors), issue_counts=dict(Counter(i['kind'] for i in issues)),
                   resolution_status=dict(Counter(r['status'] for r in reports)),
                   enzymes_with_retrieved_candidates=sum(bool(r.get('candidate_count')) for r in reports),
                   candidate_fasta_entries=len(candidate_sequences),
                   duplicate_candidate_groups=sum(len(v)>1 for v in duplicates.values()),
                   compounds_without_chemical_identifiers=sum(not any(present(c[k]) for k in ('smiles','pubchem_id','inchi_key','chebi_id')) for name,c in compounds.items() if name!='NA'),
                   missing_source_fields={k:sum(not present(r.get(k)) for r in rows) for k in ('SPECIES','ENZYME_COMMON_NAME','ENZYME_FULL_NAME','SUBSTRATE','PRODUCT')})
    return dict(summary=summary, errors=errors, issues=issues,
                duplicate_candidates=[v for v in duplicates.values() if len(v)>1])


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ('activity','database','fasta','output'):
        parser.add_argument('--'+key, required=True)
    parser.add_argument('--sequence_report')
    args = parser.parse_args()
    result = audit(args.activity, args.database, args.fasta, args.sequence_report)
    Path(args.output).parent.mkdir(parents=True, exist_ok=True)
    Path(args.output).write_text(json.dumps(result, indent=2, sort_keys=True)+'\n')
    print(json.dumps(result['summary'], indent=2))
    raise SystemExit(bool(result['errors']))

if __name__ == '__main__':
    main()
