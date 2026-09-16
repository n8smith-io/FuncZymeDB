"""Accession-based protein retrieval with organism checks and auditable caching.

Source IDs are preserved. Never guess accession versions, translate arbitrary
nucleotide frames, choose among different CDSs, or attach wild type to mutants.
"""
from __future__ import annotations

import hashlib
import io
import json
import re
import threading
import time
from concurrent.futures import ThreadPoolExecutor
from datetime import datetime, timezone
from pathlib import Path
from urllib.error import HTTPError
from urllib.parse import urlencode
from urllib.request import Request, urlopen

from Bio import SeqIO

FIELDS = ('GENBANK_PROT', 'SWISSPROT_ID', 'UNIPROT_ID', 'GENBANK_NUC', 'ALT_ID')
MISSING = {'', 'NA', 'N/A', 'NONE', 'NULL', 'NAN', '-'}
PROTEIN = re.compile(r'(?:[A-Z]{3}\d{5}(?:\d{2})?|[NXYW]P_\d+)(?:\.\d+)?$')
NUCLEOTIDE = re.compile(r'(?:[A-Z]\d{5}|[A-Z]{2}\d{6,8}|[A-Z]{4}\d{8,10}|[A-Z]{6}\d{9,11}|[NX][MR]_\d+)(?:\.\d+)?$')
UNIPROT = re.compile(r'(?:[OPQ][0-9][A-Z0-9]{3}[0-9]|[A-NR-Z][0-9](?:[A-Z][A-Z0-9]{2}[0-9]){1,2})(?:-\d+)?$')
VARIANT = re.compile(r'(?<![A-Za-z0-9])[A-Z]\d+[A-Z](?![A-Za-z0-9])|\b(mutant|variant|deletion|chimera|chimeric|truncated|fusion)\b', re.I)


def accession_candidates(ids):
    """Classify complete tokens by syntax, independent of spreadsheet column.

    Gene symbols and prose are not accessions. Multiple real accessions in a
    cell remain ambiguous; one recognized accession alongside a gene alias is
    usable. The caller records unsupported tokens in its report.
    """
    candidates, unsupported = [], []
    for field in FIELDS:
        value = ids.get(field, '')
        tokens = re.split(r'[;,|]', value)
        found = []
        for token in tokens:
            token = token.strip()
            if token.upper() in MISSING:
                continue
            # Legacy GenBank export uses .pro as a file suffix.
            token = re.sub(r'\.pro$', '', token)
            # RefSeq prefixes reserve the underscore; spreadsheet exports
            # sometimes omit it (NM121711). Validate the repaired record too.
            token = re.sub(r'^([NXYW]P|[NX][MR])(\d+(?:\.\d+)?)$', r'\1_\2', token)
            base, dot, version = token.rpartition('.')
            if field in {'UNIPROT_ID', 'SWISSPROT_ID'} and dot and version.isdigit() and UNIPROT.fullmatch(base):
                unsupported.append({'field': field, 'value': token,
                                    'reason': 'UniProt version suffix is not an accession; historical sequence requires review'})
                continue
            provider = ('protein' if PROTEIN.fullmatch(token) else
                        'uniprot' if UNIPROT.fullmatch(token) else
                        'nuccore' if NUCLEOTIDE.fullmatch(token) else None)
            if provider:
                candidate = (provider, token)
                if candidate not in found:
                    found.append(candidate)
            else:
                unsupported.append({'field': field, 'value': token})
        if found:
            candidates.append((field, found))
    return candidates, unsupported


def binomial(value):
    tokens = re.sub(r'\s+[xX×]\s+', ' ', value or '').split()
    if len(tokens) < 2 or tokens[1].lower().rstrip('.') in {'sp', 'spp', 'cf', 'aff'}:
        return ''
    return ' '.join(tokens[:2]).casefold()


def valid_protein(sequence):
    return bool(sequence and re.fullmatch(r'[ACDEFGHIKLMNPQRSTVWYBXZJUO]+', sequence))


def same_accession(requested, returned):
    # An explicitly requested version must match; unversioned requests may
    # resolve to the version reported by the service, never an invented .1.
    return requested == returned or ('.' not in requested and requested == returned.split('.')[0])


def parse_genbank(payload, provider, accession):
    records = list(SeqIO.parse(io.StringIO(payload), 'genbank'))
    matches = [r for r in records if same_accession(accession, r.id)]
    if len(matches) != 1:
        raise ValueError('response does not contain exactly one matching accession')
    record = matches[0]
    organism = record.annotations.get('organism', '')
    common = dict(organism=organism, source_accession=record.id,
                  taxonomy=record.annotations.get('taxonomy', []))
    if provider == 'protein':
        return [{**common, 'accession': record.id, 'sequence': str(record.seq).upper(),
                 'name': re.sub(r'\s*\[[^\]]+\]\.?$', '', record.description)}]
    proteins = []
    for feature in record.features:
        if feature.type != 'CDS' or 'pseudo' in feature.qualifiers or 'pseudogene' in feature.qualifiers:
            continue
        q = feature.qualifiers
        translation = q.get('translation', [''])[0]
        if translation:
            proteins.append({**common, 'accession': q.get('protein_id', [record.id])[0],
                             'sequence': re.sub(r'\s+', '', translation).upper(),
                             'name': q.get('product', [''])[0],
                             'gene': q.get('gene', [''])[0]})
    return proteins


def parse_uniprot(payload, accession):
    entry = json.loads(payload)
    # Isoforms need their own sequence; canonical JSON is insufficient.
    if accession != entry.get('primaryAccession') and accession not in entry.get('secondaryAccessions', []):
        raise ValueError('UniProt response does not match requested accession')
    desc = entry.get('proteinDescription', {})
    name = desc.get('recommendedName', {}).get('fullName', {}).get('value', '')
    if not name:
        name = next((x.get('fullName', {}).get('value', '') for x in desc.get('submissionNames', [])), '')
    organism = entry.get('organism', {})
    return [dict(accession=entry['primaryAccession'], source_accession=entry['primaryAccession'],
                 sequence=entry.get('sequence', {}).get('value', ''), name=name,
                 organism=organism.get('scientificName', ''), taxonomy=organism.get('lineage', []))]


class SequenceClient:
    """Persist successful parsed responses; retry transient failures next run."""
    def __init__(self, cache_dir, email, timeout=30, retries=3):
        self.cache_dir = Path(cache_dir)
        self.cache_dir.mkdir(parents=True, exist_ok=True)
        self.email, self.timeout, self.retries = email, timeout, retries
        self.lock = threading.Lock()
        self.last_request = 0.0

    def fetch(self, key):
        provider, accession = key
        path = self.cache_dir / f'{provider}_{accession}.json'
        if path.exists():
            cached = json.loads(path.read_text())
            if cached.get('provider') == provider and cached.get('requested_accession') == accession:
                return cached
        if provider == 'uniprot':
            url = f'https://rest.uniprot.org/uniprotkb/{accession}.json'
        else:
            url = 'https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?' + urlencode(
                dict(db=provider, id=accession, rettype='gb', retmode='text', tool='FuncZymeDB', email=self.email))
        error = ''
        for attempt in range(self.retries):
            try:
                with self.lock:
                    time.sleep(max(0, .36 - (time.monotonic() - self.last_request)))
                    self.last_request = time.monotonic()
                with urlopen(Request(url, headers={'User-Agent': 'FuncZymeDB/1.0'}), timeout=self.timeout) as response:
                    payload = response.read().decode('utf-8')
                records = parse_uniprot(payload, accession) if provider == 'uniprot' else parse_genbank(payload, provider, accession)
                result = dict(provider=provider, requested_accession=accession, records=records,
                              retrieved_at=datetime.now(timezone.utc).isoformat(),
                              response_sha256=hashlib.sha256(payload.encode()).hexdigest(),
                              url=url.split('&email=')[0])
                temporary = path.with_suffix('.tmp')
                temporary.write_text(json.dumps(result, indent=2, sort_keys=True) + '\n')
                temporary.replace(path)
                return result
            except Exception as exc:
                error = f'{type(exc).__name__}: {exc}'
                if isinstance(exc, (ValueError, HTTPError)) and (not isinstance(exc, HTTPError) or exc.code in {400, 404, 410}):
                    break
                if attempt + 1 < self.retries:
                    time.sleep(2 ** attempt)
        return dict(provider=provider, requested_accession=accession, records=[], error=error)


def fetch_validated_sequences(enzymes, output_fasta, email, cache_dir, report_path, workers=4):
    client = SequenceClient(cache_dir, email)
    plans, keys = {}, set()
    for enzyme in enzymes.values():
        groups, unsupported = accession_candidates(enzyme.sequence_ids)
        plans[enzyme.enzyme_id] = (groups, unsupported)
        if enzyme.fasta_id != 'NA' or VARIANT.search(enzyme.common_name):
            continue
        for _, candidates in groups:
            if len(candidates) != 1:
                break
            keys.update(candidates)
    print(f'Retrieving {len(keys)} distinct accession records (including persistent cache hits).', flush=True)
    results = {}
    with ThreadPoolExecutor(max_workers=workers) as pool:
        for key, result in zip(sorted(keys), pool.map(client.fetch, sorted(keys))):
            results[key] = result
            if len(results) % 50 == 0:
                print(f'Accession records processed: {len(results)}/{len(keys)}', flush=True)
    reports = []
    with open(output_fasta, 'a') as out:
        for enzyme in enzymes.values():
            groups, unsupported = plans[enzyme.enzyme_id]
            report = dict(enzyme_id=enzyme.enzyme_id, source_rows=sorted(enzyme.row_index),
                          source_name=enzyme.common_name, source_organism=enzyme.organism,
                          unsupported_tokens=unsupported, attempts=[])
            reports.append(report)
            if enzyme.fasta_id != 'NA':
                report['status'] = 'existing_sequence'
                continue
            organisms = getattr(enzyme, '_source_organisms', {enzyme.organism})
            if len({binomial(s) for s in organisms if binomial(s)}) > 1:
                report.update(status='conflicting_source_organisms', source_organisms=sorted(organisms))
                continue
            if getattr(enzyme, '_sequence_conflicts', []):
                report.update(status='conflicting_source_accessions', conflicts=enzyme._sequence_conflicts)
                continue
            if VARIANT.search(enzyme.common_name):
                report['status'] = 'variant_requires_curated_sequence'
                continue
            report['status'] = 'no_supported_accession'
            for field, candidates in groups:
                if len(candidates) != 1:
                    report.update(status='ambiguous_accession_cell', field=field, candidates=candidates)
                    break
                key = candidates[0]
                result = results[key]
                attempt = dict(field=field, provider=key[0], requested_accession=key[1])
                report['attempts'].append(attempt)
                if 'error' in result:
                    attempt.update(status='fetch_error', error=result['error'])
                    report['status'] = 'fetch_error'
                    continue
                records = result['records']
                expected = binomial(enzyme.organism)
                if not expected:
                    report['status'] = attempt['status'] = 'missing_source_organism'
                    break
                if records and any(binomial(r['organism']) != expected for r in records):
                    attempt.update(status='organism_mismatch', returned_organisms=sorted({r['organism'] for r in records}))
                    report['status'] = 'organism_mismatch'
                    break
                sequences = {r['sequence'] for r in records}
                if len(sequences) != 1:
                    report['status'] = attempt['status'] = 'ambiguous_cds' if sequences else 'no_translated_cds'
                    # A genuinely ambiguous primary record needs review, not fallback.
                    if sequences:
                        break
                    continue
                sequence = next(iter(sequences))
                if not valid_protein(sequence):
                    report['status'] = attempt['status'] = 'invalid_protein_sequence'
                    break
                # Different columns can refer to different proteins even when
                # their species agree. Check all unambiguous fetched evidence.
                conflicts = []
                for other_field, other_candidates in groups:
                    if len(other_candidates) != 1:
                        break
                    other_key = other_candidates[0]
                    if other_key == key:
                        continue
                    other = results[other_key]
                    other_records = other.get('records', [])
                    if other.get('error') or not other_records:
                        continue
                    other_sequences = {r['sequence'] for r in other_records}
                    if any(binomial(r['organism']) != expected for r in other_records) or (
                            len(other_sequences) == 1 and sequence not in other_sequences):
                        conflicts.append(dict(field=other_field, provider=other_key[0],
                                              accession=other_key[1],
                                              organisms=sorted({r['organism'] for r in other_records})))
                if conflicts:
                    report.update(status='conflicting_accession_evidence', conflicts=conflicts)
                    attempt['status'] = 'conflicting_accession_evidence'
                    break
                enzyme.fasta_id = enzyme.enzyme_id
                out.write(f'>{enzyme.enzyme_id}\n')
                for start in range(0, len(sequence), 60):
                    out.write(sequence[start:start+60] + '\n')
                chosen = records[0]
                if enzyme.full_name.upper() in MISSING and chosen['name']:
                    enzyme.full_name = chosen['name']
                    report['filled_full_name'] = chosen['name']
                report.update(status='resolved', provider=key[0], requested_accession=key[1],
                              resolved_accessions=sorted({r['accession'] for r in records}),
                              returned_name=chosen['name'], returned_organism=chosen['organism'],
                              taxonomy=chosen.get('taxonomy', []), length=len(sequence),
                              sequence_sha256=hashlib.sha256(sequence.encode()).hexdigest(),
                              retrieved_at=result['retrieved_at'], response_sha256=result['response_sha256'])
                attempt['status'] = 'resolved'
                break
    Path(report_path).write_text(json.dumps(reports, indent=2, sort_keys=True) + '\n')
    return reports
