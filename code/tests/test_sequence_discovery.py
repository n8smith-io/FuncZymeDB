"""Independent taxonomy and candidate discovery; no deprecated FuncFetch labels."""
import json
import sys
import pytest
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'database'))
from sequence_discovery import DiscoveryClient, symbols, exact_symbol
from sequence_retrieval import SequenceClient, fetch_validated_sequences
from build_funczyme_database import Enzyme


def test_pueraria_synonym_matches_independent_ncbi_evidence(tmp_path,monkeypatch):
    client=DiscoveryClient(SequenceClient(tmp_path,'test@example.org'))
    monkeypatch.setattr(client,'taxonomy',lambda organism:dict(taxid='3893',names=['Pueraria montana var. lobata','Pueraria lobata']))
    evidence=client.organism_evidence('Pueraria lobata','Pueraria montana var. lobata')
    assert evidence['matches'] and evidence['method']=='ncbi_taxonomy_synonym'
    assert not client.organism_evidence('Arabidopsis thaliana','Pueraria montana var. lobata')['matches']


def test_user_confirmed_freesia_alias_requires_recorded_evidence(tmp_path):
    aliases=tmp_path/'aliases.tsv'
    aliases.write_text('SOURCE_NAME\tACCEPTED_NAME\tEVIDENCE\nFreesia hybrida\tFreesia hybrid cultivar\tNS confirmation\n')
    client=DiscoveryClient(SequenceClient(tmp_path/'cache','test@example.org'),aliases)
    evidence=client.organism_evidence('Freesia hybrida','Freesia hybrid cultivar')
    assert evidence['matches'] and evidence['evidence']=='NS confirmation'


def test_exact_gene_discovery_adds_an_assignable_sequence(tmp_path,monkeypatch):
    e=Enzyme('UGT88A40',organism='Pueraria lobata')
    monkeypatch.setattr(DiscoveryClient,'uniprot',lambda self,names,organism='':dict(records=[dict(accession='Q12345',sequence='MTEST',name='Transferase',genes=['UGT88A40'],organism='Pueraria montana var. lobata')],retrieved_at='date',response_sha256='hash'))
    monkeypatch.setattr(DiscoveryClient,'organism_evidence',lambda self,s,r:dict(matches=True,method='ncbi_taxonomy_synonym'))
    reports=fetch_validated_sequences({e.enzyme_id:e},str(tmp_path/'seq.fa'),'test@example.org',tmp_path/'cache',tmp_path/'report.json',discover=True)
    assert reports[0]['status']=='resolved'
    assert reports[0]['resolution_method']=='exact_gene_search'
    assert e.fasta_id==e.enzyme_id
    assert (tmp_path/'sequence_candidates.fa').exists()


def test_search_hits_without_exact_name_evidence_stay_candidates(tmp_path,monkeypatch):
    e=Enzyme('UGT88A40',organism='Pueraria lobata')
    monkeypatch.setattr(DiscoveryClient,'uniprot',lambda self,names,organism='':dict(records=[dict(accession='Q12345',sequence='MTEST',name='Other enzyme',genes=['UGT88A41'],organism='Pueraria lobata')]))
    monkeypatch.setattr(DiscoveryClient,'ncbi_proteins',lambda *args:dict(accessions=[]))
    monkeypatch.setattr(DiscoveryClient,'organism_evidence',lambda self,s,r:dict(matches=True))
    reports=fetch_validated_sequences({e.enzyme_id:e},str(tmp_path/'seq.fa'),'test@example.org',tmp_path/'cache',tmp_path/'report.json',discover=True)
    assert reports[0]['status']!='resolved'
    assert reports[0]['candidate_count']==1
    assert (tmp_path/'seq.fa').read_text()==''


def test_symbols_include_locus_and_ugt_alias_without_generic_search():
    e=Enzyme('AtUGT73C5',organism='Arabidopsis thaliana',sequence_ids={'ALT_ID':'At2g36800;SALK_12345'})
    assert {'At2g36800','AtUGT73C5','UGT73C5'}<=set(symbols(e))
    assert 'SALK_12345' not in symbols(e)
    assert exact_symbol({'name':'UGT73C50'},['UGT73C5'])==[]
    assert 'CYP98A3' in symbols(Enzyme('AtCYP98A3',organism='Arabidopsis thaliana'))


def test_real_gene_abbreviations_without_digits_are_searchable():
    assert 'UFGT' in symbols(Enzyme('UFGT',organism='Vitis vinifera'))
    assert symbols(Enzyme('UGT',organism='Vitis vinifera'))==[]
    assert '3GT' in symbols(Enzyme('3GT',organism='Vitis vinifera'))
    assert 'F148V' not in symbols(Enzyme('UGT71G1 F148V',organism='Medicago truncatula'))


@pytest.mark.parametrize('ids', [{'GENBANK_PROT':'ABC12345.2'}, {'UNIPROT_ID':'Q12345-2'}])
def test_gene_discovery_does_not_substitute_an_unavailable_explicit_version(tmp_path,monkeypatch,ids):
    e=Enzyme('UGT88A40',organism='Pueraria lobata',sequence_ids=ids)
    monkeypatch.setattr(SequenceClient,'fetch',lambda self,key,**kwargs:dict(error='not found',records=[]))
    monkeypatch.setattr(DiscoveryClient,'uniprot',lambda self,names,organism='':dict(records=[dict(accession='Q12345',sequence='MTEST',name='UGT88A40',organism='Pueraria lobata')]))
    monkeypatch.setattr(DiscoveryClient,'organism_evidence',lambda self,s,r:dict(matches=True))
    report=fetch_validated_sequences({e.enzyme_id:e},str(tmp_path/'seq.fa'),'test@example.org',tmp_path/'cache',tmp_path/'report.json',discover=True)[0]
    assert report['status']=='requested_version_requires_review'
    assert report['candidate_count']==1 and e.fasta_id=='NA'
