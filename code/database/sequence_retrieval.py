"""Accession-based protein retrieval with organism checks and auditable caching.

Source IDs are preserved. Never guess accession versions, translate arbitrary
nucleotide frames, choose among different CDSs, or attach wild type to mutants.
"""
from __future__ import annotations

import hashlib
import io
import json
import re
import tempfile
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
                 'genes': sorted({gene for feature in record.features for gene in feature.qualifiers.get('gene', [])}),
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
                 genes=[v['value'] for gene in entry.get('genes', []) for val in gene.values()
                        for v in (val if isinstance(val, list) else [val]) if isinstance(v, dict) and 'value' in v],
                 organism=organism.get('scientificName', ''), taxonomy=organism.get('lineage', []))]


class SequenceClient:
    """Persist successful parsed responses; retry transient failures next run."""
    def __init__(self, cache_dir, email, timeout=30, retries=3):
        self.cache_dir = Path(cache_dir)
        self.cache_dir.mkdir(parents=True, exist_ok=True)
        self.email, self.timeout, self.retries = email, timeout, retries
        self.lock = threading.Lock()
        self.last_request = 0.0

    def fetch(self, key, refresh=False):
        provider, accession = key
        path = self.cache_dir / f'{provider}_{accession}.json'
        if path.exists() and not refresh:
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
                with tempfile.NamedTemporaryFile(mode='w', dir=path.parent, delete=False) as temporary:
                    temporary.write(json.dumps(result, indent=2, sort_keys=True) + '\n')
                Path(temporary.name).replace(path)
                return result
            except Exception as exc:
                error = f'{type(exc).__name__}: {exc}'
                if isinstance(exc, (ValueError, HTTPError)) and (not isinstance(exc, HTTPError) or exc.code in {400, 404, 410}):
                    break
                if attempt + 1 < self.retries:
                    time.sleep(2 ** attempt)
        return dict(provider=provider, requested_accession=accession, records=[], error=error)


def fetch_validated_sequences(enzymes, output_fasta, email, cache_dir, report_path, workers=4,
                              discover=False, species_aliases=""):
    """Retrieve all accession candidates; resolve equivalent sequences or exact names.

    Candidate retrieval is distinct from assigning one protein to an assay.
    Unassigned candidates are retained in a separate FASTA and per-enzyme report.
    """
    from sequence_discovery import DiscoveryClient, symbols, exact_symbol
    client = SequenceClient(cache_dir, email)
    discovery = DiscoveryClient(client, species_aliases)
    plans, keys = {}, set()
    for enzyme in enzymes.values():
        groups, unsupported = accession_candidates(enzyme.sequence_ids)
        # Later source rows can supply equivalent versions or a better identifier.
        # Keep all their evidence rather than blocking on differing strings.
        for conflict in getattr(enzyme, '_sequence_conflicts', []):
            extra, unknown = accession_candidates({conflict['field']: conflict['incoming']})
            groups.extend(extra); unsupported.extend(unknown)
        plans[enzyme.enzyme_id] = (groups, unsupported)
        if enzyme.fasta_id == 'NA':
            keys.update(key for _, candidates in groups for key in candidates)
    print(f'Retrieving {len(keys)} distinct accession records (including cache hits).', flush=True)
    results = {}
    with ThreadPoolExecutor(max_workers=workers) as pool:
        for key, result in zip(sorted(keys), pool.map(client.fetch, sorted(keys))):
            results[key] = result
            if len(results) % 50 == 0:
                print(f'Accession records processed: {len(results)}/{len(keys)}', flush=True)
    gene_search_results, ncbi_search_results = {}, {}
    if discover:
        searches = sorted({(tuple(symbols(e)), e.organism) for e in enzymes.values()
                           if e.fasta_id == 'NA' and not plans[e.enzyme_id][0] and symbols(e)})
        print(f'Searching {len(searches)} distinct gene/locus queries.', flush=True)
        with ThreadPoolExecutor(max_workers=workers) as pool:
            for query, result in zip(searches, pool.map(lambda q: discovery.uniprot(*q), searches)):
                gene_search_results[query] = result
                if len(gene_search_results) % 50 == 0:
                    print(f'Gene queries processed: {len(gene_search_results)}/{len(searches)}', flush=True)
        fallback_queries = [q for q,r in gene_search_results.items() if not r.get('records')]
        with ThreadPoolExecutor(max_workers=workers) as pool:
            for query, result in zip(fallback_queries, pool.map(lambda q: discovery.ncbi_proteins(*q), fallback_queries)):
                ncbi_search_results[query] = result
        extra_keys = {('protein', a) for r in ncbi_search_results.values() for a in r.get('accessions', [])} - set(results)
        with ThreadPoolExecutor(max_workers=workers) as pool:
            for key, result in zip(sorted(extra_keys), pool.map(client.fetch, sorted(extra_keys))):
                results[key] = result
    reports, candidate_sequences = [], {}
    candidate_path = str(Path(report_path).with_name('sequence_candidates.fa'))
    with open(output_fasta, 'a') as out:
        for enzyme_number, enzyme in enumerate(enzymes.values(), 1):
            groups, unsupported = plans[enzyme.enzyme_id]
            report = dict(enzyme_id=enzyme.enzyme_id, source_rows=sorted(enzyme.row_index),
                          source_name=enzyme.common_name, source_organism=enzyme.organism,
                          unsupported_tokens=unsupported, attempts=[], candidates=[], searches=[])
            reports.append(report)
            if enzyme.fasta_id != 'NA':
                report['status'] = 'existing_sequence'
                continue
            names = symbols(enzyme)
            candidates = []
            seen = set()

            def add_records(result, provider, requested, method):
                for record in result.get('records', []):
                    sequence = record['sequence']
                    if not valid_protein(sequence):
                        continue
                    digest = hashlib.sha256(sequence.encode()).hexdigest()
                    marker = (provider, record['accession'], digest)
                    if marker in seen:
                        for previous in candidates:
                            if (previous['provider'], previous['record']['accession'], previous['sequence_sha256']) == marker:
                                previous['matched_symbols'] = sorted(set(previous['matched_symbols']) | set(exact_symbol(record, names)))
                                if record.get('genes'):
                                    previous['record']['genes'] = record['genes']
                        continue
                    seen.add(marker)
                    candidate_id = f"{provider}_{record['accession']}_{digest[:12]}"
                    candidate_sequences[candidate_id] = sequence
                    evidence = discovery.organism_evidence(enzyme.organism, record['organism'])
                    matched = exact_symbol(record, names)
                    candidate = dict(record=record, provider=provider, requested_accession=requested,
                                     method=method, taxonomy_evidence=evidence, matched_symbols=matched,
                                     candidate_fasta_id=candidate_id, sequence_sha256=digest,
                                     retrieved_at=result.get('retrieved_at',''),
                                     response_sha256=result.get('response_sha256',''))
                    candidates.append(candidate)

            for field, group in groups:
                for key in group:
                    result = results[key]
                    report['attempts'].append(dict(field=field,provider=key[0],requested_accession=key[1],
                                                  status='fetch_error' if 'error' in result else 'retrieved',
                                                  **({'error':result['error']} if 'error' in result else {})))
                    add_records(result, key[0], key[1], 'source_accession')

            def eligible():
                return [c for c in candidates if c['taxonomy_evidence']['matches'] and
                        (c['method']=='source_accession' or c['matched_symbols'])]

            def select():
                usable = eligible()
                sequences = {c['record']['sequence'] for c in usable}
                if len(sequences)==1:
                    return usable, 'sequence_agreement'
                named = [c for c in usable if c['matched_symbols']]
                if len({c['record']['sequence'] for c in named})==1:
                    return named, 'exact_name_disambiguation'
                return [], ''

            selected, basis = select()
            is_variant = bool(VARIANT.search(enzyme.common_name))
            # Discovery also runs for variants, yielding reference candidates
            # without misrepresenting them as the experimental mutant protein.
            if discover and (not selected or is_variant) and names:
                query = (tuple(names), enzyme.organism)
                found = gene_search_results.get(query)
                if found is None:
                    found = discovery.uniprot(names, enzyme.organism)
                report['searches'].append({k:v for k,v in found.items() if k!='records'})
                add_records(found, 'uniprot', '', 'exact_gene_search')
                selected, basis = select()
                if not selected:
                    found = ncbi_search_results.get(query)
                    if found is None:
                        found = discovery.ncbi_proteins(names, enzyme.organism)
                    report['searches'].append({k:v for k,v in found.items() if k!='accessions'})
                    for accession in found.get('accessions', []):
                        key = ('protein', accession)
                        if key not in results:
                            results[key] = client.fetch(key)
                        if any('genes' not in r for r in results[key].get('records', [])):
                            results[key] = client.fetch(key, refresh=True)
                        add_records(results[key], 'protein', accession, 'ncbi_name_search')
                    selected, basis = select()
            for c in candidates:
                report['candidates'].append({k:v for k,v in c.items() if k!='record'} | {
                    'accession':c['record']['accession'], 'name':c['record'].get('name',''),
                    'organism':c['record']['organism'], 'length':len(c['record']['sequence'])})
            report['candidate_count'] = len(candidates)
            report['distinct_candidate_sequences'] = len({c['record']['sequence'] for c in candidates})
            report['candidate_fasta'] = candidate_path
            if is_variant:
                report['status'] = 'variant_requires_curated_sequence'
            elif selected and all(c['method'] != 'source_accession' for c in selected) and (
                    any(a['status'] == 'fetch_error' and ('.' in a['requested_accession'] or
                        (a['provider'] == 'uniprot' and re.search(r'-\d+$', a['requested_accession'])))
                        for a in report['attempts']) or
                    any('historical sequence' in item.get('reason', '') for item in unsupported)):
                # Discovery may retrieve the current gene product without
                # establishing a specifically requested historical version.
                report['status'] = 'requested_version_requires_review'
            elif selected:
                # Different taxa in a merged source group must independently
                # support the selected accession, allowing curated synonyms.
                organisms = getattr(enzyme, '_source_organisms', {enzyme.organism})
                if any(not discovery.organism_evidence(s,selected[0]['record']['organism'])['matches']
                       for s in organisms if binomial(s)):
                    report['status'] = 'conflicting_source_organisms'
                    continue
                chosen = selected[0]; record = chosen['record']; sequence = record['sequence']
                enzyme.fasta_id = enzyme.enzyme_id
                out.write(f'>{enzyme.enzyme_id}\n')
                for start in range(0,len(sequence),60):out.write(sequence[start:start+60]+'\n')
                if enzyme.full_name.upper() in MISSING and record.get('name'):
                    enzyme.full_name = record['name']; report['filled_full_name'] = record['name']
                report.update(status='resolved', provider=chosen['provider'],
                              resolution_basis=basis, resolution_method=chosen['method'],
                              requested_accession=chosen['requested_accession'],
                              resolved_accessions=sorted({c['record']['accession'] for c in selected}),
                              returned_name=record.get('name',''), returned_organism=record['organism'],
                              taxonomy=record.get('taxonomy',[]), taxonomy_evidence=chosen['taxonomy_evidence'],
                              length=len(sequence), sequence_sha256=chosen['sequence_sha256'],
                              retrieved_at=chosen['retrieved_at'], response_sha256=chosen['response_sha256'])
            elif candidates:
                report['status'] = ('ambiguous_candidate_sequences' if eligible() else
                                    'no_exact_name_match' if any(c['taxonomy_evidence']['matches'] for c in candidates) else
                                    'missing_source_organism' if not binomial(enzyme.organism) else 'organism_mismatch')
            elif any(a['status']=='fetch_error' for a in report['attempts']):
                report['status'] = 'fetch_error'
            elif any('error' in search for search in report['searches']):
                report['status'] = 'discovery_error'
            elif groups:
                report['status'] = 'no_usable_translation'
            else:
                report['status'] = 'no_candidate_found' if report['searches'] else 'no_searchable_identifier'
            if enzyme_number % 50 == 0:
                print(f'Enzymes evaluated: {enzyme_number}/{len(enzymes)}; '
                      f"resolved: {sum(r.get('status')=='resolved' for r in reports)}", flush=True)
    with open(candidate_path,'w') as handle:
        for identifier, sequence in sorted(candidate_sequences.items()):
            handle.write(f'>{identifier}\n')
            for start in range(0,len(sequence),60):handle.write(sequence[start:start+60]+'\n')
    Path(report_path).write_text(json.dumps(reports, indent=2, sort_keys=True) + '\n')
    return reports
