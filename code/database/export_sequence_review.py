#!/usr/bin/env python3
"""Export readable sequence curation tables; retain API evidence in JSON only."""
import argparse
import csv
import json
from collections import defaultdict
from pathlib import Path
from urllib.parse import quote

from Bio import SeqIO

REVIEW_FIELDS = ['review_decision', 'chosen_accession', 'reviewer', 'review_notes']
REASONS = {
    'ambiguous_candidate_sequences': ('Different supported protein sequences', 'Use the paper and accession/version to identify the assayed protein; compare candidates.'),
    'no_candidate_found': ('Searches found no protein', 'Check the paper and supplements for the sequence, accession, or another gene name.'),
    'no_exact_name_match': ('Retrieved proteins lack an exact gene/name match', 'Check which candidate, if any, corresponds to the gene in the paper.'),
    'organism_mismatch': ('Candidate species not supported after synonym checks', 'Verify the paper species and candidate organism; document any synonym.'),
    'no_searchable_identifier': ('No usable gene name or accession', 'Find a specific gene name, accession, or sequence in the paper.'),
    'no_usable_translation': ('No usable translated protein', 'Find the correct CDS/protein ID or supplemental amino-acid sequence.'),
    'variant_requires_curated_sequence': ('Mutant or construct sequence needed', 'Obtain the assayed construct; do not substitute the wild-type parent.'),
    'requested_version_requires_review': ('Requested version or isoform not established', 'Check the exact historical accession/version or isoform used in the assay.'),
    'discovery_error': ('Search failed or was too broad', 'Refine the gene/locus query or retry the recorded accession.'),
    'fetch_error': ('Accession retrieval failed', 'Check accession formatting, version, and the paper; retry the direct record.'),
    'missing_source_organism': ('Source organism missing', 'Find the organism in the paper before assigning a sequence.'),
    'conflicting_source_organisms': ('Merged rows name different organisms', 'Review the original rows and separate incorrect groupings if needed.'),
    'resolved': ('Assigned', 'No sequence-selection task pending.'),
    'existing_sequence': ('Previously supplied sequence', 'No sequence-selection task pending.'),
    'reference_match_ready': ('Unique reference sequence available', 'Review reference provenance or run the reference assignment stage.'),
    'reference_sequences_disagree': ('Reference-linked sequences differ', 'Compare workbook and accession sequences; check the exact assayed version in the paper.'),
    'reference_candidates_require_review': ('Reference candidates need identity review', 'Check the reference alias, annotations, and organism against the paper.'),
    'multiple_source_symbols_require_review': ('Source supplies several structured names', 'Identify which named protein each assay used; split source rows if necessary.'),
    'reference_conflicts_with_existing_candidate': ('Reference conflicts with another supported candidate', 'Resolve the conflicting accession/name evidence using the paper.'),
    'assay_variant_requires_review': ('Mutant or construct sequence needed', 'Obtain the assayed construct; do not substitute the reference parent.'),
}


def write_tsv(path, rows, fields):
    with Path(path).open('w', newline='') as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter='\t', extrasaction='ignore')
        writer.writeheader()
        for row in rows:
            writer.writerow({k: str(row.get(k, '')).replace('\t', ' ').replace('\r', ' ').replace('\n', ' ') for k in fields})


def joined(values):
    return '; '.join(sorted({str(v) for v in values if v and v != 'NA'}))


def accession_link(candidate):
    accession = candidate['accession']
    if candidate['provider'] not in {'uniprot', 'protein', 'nuccore'}:
        return ''
    if candidate['provider'] == 'uniprot':
        return 'https://www.uniprot.org/uniprotkb/' + quote(accession, safe='')
    # Nucleotide CDS candidates report the translated protein accession.
    return 'https://www.ncbi.nlm.nih.gov/protein/' + quote(accession, safe='')


def supported(candidate):
    return bool(candidate.get('taxonomy_evidence', {}).get('matches') and
                (candidate.get('method') == 'source_accession' or candidate.get('matched_symbols')))


def difference(sequence, longest):
    if sequence == longest:
        return 'same as longest comparison sequence'
    if len(sequence) == len(longest):
        return f'{sum(a != b for a, b in zip(sequence, longest))} residue differences versus longest comparison sequence'
    if sequence and sequence in longest:
        return f'exact {len(sequence)}-aa segment of longest comparison sequence'
    return f'{len(longest)-len(sequence)} aa shorter; residue alignment needed'


def export_review(database_path, report_path, output_dir):
    db = json.loads(Path(database_path).read_text())
    reports = json.loads(Path(report_path).read_text())
    out = Path(output_dir); out.mkdir(parents=True, exist_ok=True)
    decisions = {}
    # Preserve student edits on regeneration, including records now resolved.
    for name in ('review_decisions.tsv', 'unresolved_enzymes.tsv'):
        if (out/name).exists():
            with (out/name).open() as handle:
                for row in csv.DictReader(handle, delimiter='\t'):
                    values = {k: row.get(k, '') for k in REVIEW_FIELDS}
                    if any(values.values()):
                        decisions[row['enzyme_id']] = values
    sequences = {}
    for path in sorted({r['candidate_fasta'] for r in reports if r.get('candidate_fasta')}):
        sequences.update({r.id: str(r.seq) for r in SeqIO.parse(path, 'fasta')})
    main, candidate_rows, source_rows, reference_rows, ambiguities = [], [], [], [], []
    for r in sorted(reports, key=lambda x: x['enzyme_id']):
        e = db['enzymes'][r['enzyme_id']]
        unresolved = e['fasta_id'] == 'NA'
        groups = defaultdict(list)
        for c in r.get('candidates', []):
            groups[c['sequence_sha256']].append(c)
        supported_groups = {h: cs for h, cs in groups.items() if any(supported(c) for c in cs)}
        preferred = {h: cs for h, cs in supported_groups.items() if any(supported(c) and c.get('matched_symbols') for c in cs)}
        comparison = preferred or supported_groups
        comparison_sequences = {h: sequences[cs[0]['candidate_fasta_id']] for h, cs in comparison.items()}
        longest = max(comparison_sequences.values(), key=lambda v: (len(v), v), default='')
        longest_ids = joined(c['accession'] for cs in comparison.values() for c in cs if sequences[c['candidate_fasta_id']] == longest)
        reason, next_step = REASONS.get(r['status'], (r['status'].replace('_', ' '), 'Review the paper and candidate evidence.'))
        nomenclature = r.get('nomenclature', {})
        reference_candidates = [c for c in r.get('candidates', []) if c.get('reference_row')]
        if unresolved and reference_candidates:
            next_step = 'Compare reference-supported candidates with the paper. ' + next_step
        summary = dict(enzyme_id=e['enzyme_id'], enzyme_name=e['common_name'], species=e['organism'],
                       status=r['status'], reason=reason, next_step=next_step,
                       distinct_candidate_sequences=len(groups), supported_sequence_choices=len(comparison),
                       source_names=joined(e.get('source_names', [])),
                       source_alt_ids=e['sequence_ids'].get('ALT_ID', ''),
                       source_protein_ids=e['sequence_ids'].get('GENBANK_PROT', ''),
                       source_nucleotide_ids=e['sequence_ids'].get('GENBANK_NUC', ''),
                       source_uniprot_ids=joined(e['sequence_ids'].get(k, '') for k in ('UNIPROT_ID','SWISSPROT_ID')),
                       detected_reference_symbols=joined(nomenclature.get('detected_symbols', [])),
                       reference_sequence_choices=len({c['sequence_sha256'] for c in reference_candidates}),
                       reference_result=nomenclature.get('decision', '').replace('_',' '),
                       source_rows=joined(e['row_index']),
                       publications=joined(('https://doi.org/'+c['DOI'] if c.get('DOI') not in (None, '', 'NA') else c.get('TITLE', '')) for c in e['citations']),
                       **decisions.get(e['enzyme_id'], {}))
        main.append(summary)
        if not unresolved:
            continue
        for number, (digest, cs) in enumerate(sorted(groups.items(), key=lambda item: (-any(supported(c) for c in item[1]), -item[1][0]['length'], item[0])), 1):
            seq = sequences[cs[0]['candidate_fasta_id']]
            candidate_rows.append(dict(enzyme_id=e['enzyme_id'], candidate_number=number,
                comparison_role='supported_choice' if digest in comparison else 'other_retrieved_sequence',
                accessions=joined(c['accession'] for c in cs), length_aa=len(seq),
                protein_names=joined(c.get('name', '') for c in cs), organisms=joined(c.get('organism','') for c in cs),
                matched_names=joined(v for c in cs for v in c.get('matched_symbols', [])),
                evidence=joined(c.get('method','').replace('_',' ') for c in cs),
                organism_match=joined('yes: '+c['taxonomy_evidence'].get('method','') if c.get('taxonomy_evidence',{}).get('matches') else 'not supported' for c in cs),
                reference_symbols=joined(c.get('reference_symbol','') for c in cs),
                reference_rows=joined(c.get('reference_row','') for c in cs),
                reference_annotations=joined(c.get('reference_annotation','') for c in cs),
                compare_with_accessions=longest_ids,
                sequence_difference=difference(seq,longest) if longest and len(seq)<=len(longest) else 'not part of supported comparison',
                record_links=joined(accession_link(c) for c in cs),
                fasta_ids=joined(c['candidate_fasta_id'] for c in cs),
                sequence_sha256=digest, amino_acid_sequence=seq))
        if r['status'] == 'ambiguous_candidate_sequences' or (len(comparison) > 1 and r['status'] in {
                'reference_sequences_disagree', 'reference_conflicts_with_existing_candidate',
                'multiple_source_symbols_require_review'}):
            lengths = sorted({len(s) for s in comparison_sequences.values()})
            ambiguities.append(dict(enzyme_id=e['enzyme_id'], species=e['organism'], status=r['status'],
                supported_sequence_choices=len(comparison), lengths_aa='; '.join(map(str,lengths)),
                ambiguity_type='same-length sequence differences' if len(lengths)==1 else 'different lengths and/or sequences',
                possibilities=' | '.join(f"{joined(c['accession'] for c in cs if supported(c))} ({cs[0]['length']} aa)" for cs in comparison.values()),
                reference_result=summary['reference_result'], publications=summary['publications'], next_step=next_step))
        for a in e.get('source_annotations', []):
            citations = [c for c in e['citations'] if a['row_index'] in c.get('row_index', [])]
            source_rows.append(dict(enzyme_id=e['enzyme_id'], source_row=a['row_index'], original_name=a['common_name'],
                **a.get('sequence_ids', {}), paper_titles=joined(c.get('TITLE','') for c in citations),
                dois=joined(c.get('DOI','') for c in citations)))
        for match in nomenclature.get('matches', []):
            reference_rows.append(dict(enzyme_id=e['enzyme_id'], reference_symbol=match['symbol'],
                excel_row=match['reference_row'], species=match['reference_species'],
                name_match=match['match_kind'], source_name=match['matched_value'],
                species_supported='yes' if match['taxonomy_evidence']['matches'] else 'no',
                annotation=match['annotation'], protein_ids=match['protein_ids'], nucleotide_ids=match['nucleotide_ids'],
                workbook_sequence_length=match['workbook_sequence_length'],
                workbook_sequence_valid=match['workbook_sequence_valid'], retrieval_errors=joined(match['retrieval_errors'])))
    fields = ['enzyme_id','enzyme_name','species','status','reason','next_step',
              'distinct_candidate_sequences','supported_sequence_choices','source_names','source_alt_ids',
              'source_protein_ids','source_nucleotide_ids','source_uniprot_ids','detected_reference_symbols',
              'reference_sequence_choices','reference_result','source_rows','publications',*REVIEW_FIELDS]
    write_tsv(out/'enzyme_review.tsv', main, fields)
    write_tsv(out/'unresolved_enzymes.tsv', [r for r in main if db['enzymes'][r['enzyme_id']]['fasta_id']=='NA'], fields)
    write_tsv(out/'unresolved_candidates.tsv', candidate_rows,
              ['enzyme_id','candidate_number','comparison_role','accessions','length_aa','protein_names','organisms',
               'matched_names','evidence','organism_match','reference_symbols','reference_rows','reference_annotations',
               'compare_with_accessions','sequence_difference','record_links','fasta_ids','sequence_sha256','amino_acid_sequence'])
    write_tsv(out/'ambiguous_sequences.tsv', ambiguities,
              ['enzyme_id','species','status','supported_sequence_choices','lengths_aa','ambiguity_type','possibilities','reference_result','publications','next_step'])
    write_tsv(out/'unresolved_source_rows.tsv', source_rows,
              ['enzyme_id','source_row','original_name','GENBANK_PROT','GENBANK_NUC','UNIPROT_ID','SWISSPROT_ID','ALT_ID','paper_titles','dois'])
    write_tsv(out/'unresolved_reference_matches.tsv', reference_rows,
              ['enzyme_id','reference_symbol','excel_row','species','name_match','source_name','species_supported','annotation',
               'protein_ids','nucleotide_ids','workbook_sequence_length','workbook_sequence_valid','retrieval_errors'])
    write_tsv(out/'review_decisions.tsv', [dict(enzyme_id=eid, **values) for eid,values in sorted(decisions.items())], ['enzyme_id',*REVIEW_FIELDS])
    (out/'failed_seq_fetches.log').write_text(''.join(
        f"{r['enzyme_id']}\t{r['status']}\n" for r in reports
        if db['enzymes'][r['enzyme_id']]['fasta_id'] == 'NA'))
    return dict(unresolved=sum(db['enzymes'][r['enzyme_id']]['fasta_id']=='NA' for r in main),
                candidate_sequence_rows=len(candidate_rows), ambiguous=len(ambiguities))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ('database', 'sequence_report', 'output_dir'):
        parser.add_argument('--'+name, required=True)
    args = parser.parse_args()
    print(json.dumps(export_review(args.database, args.sequence_report, args.output_dir), indent=2))


if __name__ == '__main__':
    main()
