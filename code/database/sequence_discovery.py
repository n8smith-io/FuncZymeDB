"""Cached exact-name discovery and independent taxonomy synonym evidence.

Legacy extraction taxon/match labels are never consulted. Search hits are
candidates; exact gene/name and independently returned taxon evidence are needed
before a discovered sequence can be assigned.
"""
import csv
import hashlib
import json
import re
import tempfile
import time
from datetime import datetime, timezone
from pathlib import Path
from urllib.parse import urlencode
from urllib.request import Request, urlopen
from xml.etree import ElementTree as ET

from sequence_retrieval import binomial, accession_candidates, parse_uniprot


def symbols(enzyme):
    # Retain publication spellings for retrieval after display-name cleanup.
    values=[re.sub(r'^[A-Z][a-z]{3}_','',name)
            for name in sorted(getattr(enzyme, '_source_names', {enzyme.common_name}))]
    values += [enzyme.sequence_ids.get(k,'') for k in ('ALT_ID','GENBANK_NUC','UNIPROT_ID')]
    found=set()
    for value in values:
        for token in re.split(r'[;,|\s/]+',value):
            if not re.fullmatch(r'[A-Za-z0-9][A-Za-z0-9_.-]{2,70}',token):
                continue
            if token.upper() in {'NA','UGT','GT','UDPGT','UDP-GT'}:
                continue
            if not re.search(r'\d',token) and sum(ch.isupper() for ch in token) < 2:
                continue
            if re.fullmatch(r'[A-Z]\d+[A-Z]', token):
                continue
            if accession_candidates({'ALT_ID':token})[0] or re.search(r'^(?:SALK|SAIL|pET|pGEX)',token,re.I):
                continue
            found.add(token)
            # Standard family symbols such as UGT73C5 or CYP98A3 can be
            # embedded in a species-prefixed name or a construct label.
            match=re.search(r'[A-Z]{2,}\d+[A-Z]+\d+[A-Z]?',token)
            if match:found.add(match.group())
    return sorted(found)


def exact_symbol(record, names):
    words=[record.get('name',''),record.get('gene','')]+record.get('genes',[])
    return sorted({name for name in names if any(re.search(r'(?<![\w])'+re.escape(name)+r'(?![\w])',word,re.I) for word in words)})


class DiscoveryClient:
    def __init__(self, sequence_client, aliases_path=""):
        self.client=sequence_client
        self.aliases=[]
        if aliases_path:
            with open(aliases_path) as handle:
                self.aliases=list(csv.DictReader(handle, delimiter='\t'))

    def request(self, kind, parameters, url, xml=False):
        key=hashlib.sha256(json.dumps(parameters,sort_keys=True).encode()).hexdigest()
        path=self.client.cache_dir/f'{kind}_{key}.json'
        if path.exists():return json.loads(path.read_text())
        error=''
        for attempt in range(self.client.retries):
            try:
                with self.client.lock:
                    interval = .10 if url.startswith('https://rest.uniprot.org/') else .36
                    time.sleep(max(0,interval-(time.monotonic()-self.client.last_request)))
                    self.client.last_request=time.monotonic()
                with urlopen(Request(url,headers={'User-Agent':'FuncZymeDB/1.0'}),timeout=self.client.timeout) as response:
                    raw=response.read().decode()
                data=raw if xml else json.loads(raw)
                result=dict(data=data,parameters=parameters,retrieved_at=datetime.now(timezone.utc).isoformat(),
                            response_sha256=hashlib.sha256(raw.encode()).hexdigest())
                with tempfile.NamedTemporaryFile(mode='w',dir=path.parent,delete=False) as temp:
                    temp.write(json.dumps(result,indent=2)+'\n')
                Path(temp.name).replace(path)
                return result
            except Exception as exc:
                error=f'{type(exc).__name__}: {exc}'
                if attempt+1<self.client.retries:time.sleep(2**attempt)
        return dict(error=error,parameters=parameters)

    def ncbi(self, endpoint, params, xml=False):
        query={**params,'tool':'FuncZymeDB','email':self.client.email}
        url=f'https://eutils.ncbi.nlm.nih.gov/entrez/eutils/{endpoint}.fcgi?'+urlencode(query)
        return self.request('search_'+endpoint,params,url,xml)

    def taxonomy(self, organism):
        query='"'+organism.replace('"','')+'"[All Names]'
        result=self.ncbi('esearch',dict(db='taxonomy',term=query,retmode='json'))
        ids=result.get('data',{}).get('esearchresult',{}).get('idlist',[])
        if len(ids)!=1:return dict(names=[],error=result.get('error','taxonomy name not uniquely resolved'))
        result=self.ncbi('efetch',dict(db='taxonomy',id=ids[0],retmode='xml'),xml=True)
        if 'error' in result:return dict(names=[],error=result['error'])
        taxon=ET.fromstring(result['data']).find('Taxon')
        if taxon is None:return dict(names=[],error='taxonomy response has no taxon')
        names=[taxon.findtext('ScientificName','')]
        # Common names do not establish scientific-name synonymy.
        for tag in ('Synonym','EquivalentName','GenbankSynonym','ScientificName'):
            names += [x.text for x in taxon.findall('OtherNames/'+tag) if x.text]
        return dict(taxid=ids[0],names=sorted(set(names)),retrieved_at=result['retrieved_at'],
                    response_sha256=result['response_sha256'])

    def organism_evidence(self, source, returned):
        if binomial(source) and binomial(source)==binomial(returned):
            return dict(matches=True,method='source_binomial',source=source,returned=returned)
        for row in self.aliases:
            pair={row['SOURCE_NAME'].strip().casefold(),row['ACCEPTED_NAME'].strip().casefold()}
            if {source.strip().casefold(),returned.strip().casefold()} == pair:
                return dict(matches=True,method='curated_species_alias',source=source,
                            returned=returned,evidence=row['EVIDENCE'])
        taxonomy=self.taxonomy(returned)
        match=bool(binomial(source) and any(binomial(source)==binomial(name) for name in taxonomy['names']))
        return dict(matches=match,method='ncbi_taxonomy_synonym',source=source,returned=returned,**taxonomy)

    def uniprot(self, names, organism=''):
        if not names:return dict(records=[],parameters={})
        query=' OR '.join('gene_exact:"'+name+'"' for name in names)
        global_query='('+query+')'
        scoped_query=global_query+' AND organism_name:"'+binomial(organism)+'"' if binomial(organism) else global_query
        params=dict(query=scoped_query,format='json',size=101)
        result=self.request('uniprot_search',params,'https://rest.uniprot.org/uniprotkb/search?'+urlencode(params))
        # SPECIES is a search hint, not deprecated classification evidence.
        # Global fallback permits discovery under a different taxonomic name.
        if scoped_query != global_query and not result.get('data',{}).get('results'):
            params=dict(query=global_query,format='json',size=101)
            result=self.request('uniprot_search',params,'https://rest.uniprot.org/uniprotkb/search?'+urlencode(params))
        if 'error' in result:return {**result,'records':[]}
        entries=result['data'].get('results',[])
        if len(entries)>100:return dict(records=[],error='more than 100 hits; refine gene search',parameters=params)
        records=[]
        for entry in entries:
            record=parse_uniprot(json.dumps(entry),entry['primaryAccession'])[0]
            record['genes']=[v['value'] for gene in entry.get('genes',[]) for k,val in gene.items()
                             for v in (val if isinstance(val,list) else [val]) if isinstance(v,dict) and 'value' in v]
            records.append(record)
        return {k:v for k,v in result.items() if k!='data'}|dict(records=records)

    def ncbi_proteins(self, names, organism):
        if not names or not binomial(organism):return dict(accessions=[],parameters={})
        terms=' OR '.join('"'+name+'"[All Fields]' for name in names)
        query='('+terms+') AND "'+binomial(organism)+'"[Organism]'
        params=dict(db='protein',term=query,retmode='json',idtype='acc',retmax=101)
        result=self.ncbi('esearch',params)
        search=result.get('data',{}).get('esearchresult',{})
        if int(search.get('count',0))>100:return dict(accessions=[],parameters=params,error='more than 100 NCBI hits')
        return {k:v for k,v in result.items() if k!='data'}|dict(accessions=search.get('idlist',[]))
