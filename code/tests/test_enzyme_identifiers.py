"""Normalization preserves biological identifiers and original input evidence."""
import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'database'))
from enzyme_identifiers import normalize_identifier_cell
from build_funczyme_database import Enzyme, qualify_enzyme_name, ingest_enzyme_record
from sequence_discovery import symbols


@pytest.mark.parametrize('raw,expected', [
    (' NA;UGT84A74 ', 'UGT84A74'), ('N/A | ABC12345.2; ; NA', 'ABC12345.2'),
    ('NA;null;nan', 'NA'), ('gene1; gene2,gene1|gene3', 'gene1;gene2;gene3'),
    ('pET28a/GGT2', 'pET28a/GGT2'), ('NM_123456.2 (not in)', 'NM_123456.2 (not in)'),
])
def test_identifier_lists(raw, expected):
    assert normalize_identifier_cell(raw) == expected
    assert normalize_identifier_cell(expected) == expected


@pytest.mark.parametrize('raw,organism,expected', [
    ('JrGGT2', 'Juglans regia', 'Jreg_GGT2'),
    ('Jreg_JrGGT2', 'Juglans regia', 'Jreg_GGT2'),
    ('Jr-GGT2', 'Juglans regia', 'Jreg_GGT2'),
    ('At3GT', 'Arabidopsis thaliana', 'Atha_3GT'),
    ('At2g36800', 'Arabidopsis thaliana', 'Atha_At2g36800'),
    ('UGT1', 'Utricularia gibba', 'Ugib_UGT1'),
    ('JrGGT2', 'Other species', 'Ospe_JrGGT2'),
    ('UGT84A74', 'Juglans regia', 'Jreg_UGT84A74'),
    ('Fh3GT1', 'Freesia hybrida', 'Fhyb_3GT1'),
    ('OsUGT1-F148V', 'Oryza sativa', 'Osat_UGT1-F148V'),
])
def test_species_prefix_normalization(raw, organism, expected):
    assert qualify_enzyme_name(raw, organism) == expected
    assert qualify_enzyme_name(expected, organism) == expected


def test_missing_high_priority_identifier_falls_through():
    e = Enzyme('JrGGT2', organism='Juglans regia',
               sequence_ids={'GENBANK_PROT': 'NA; N/A', 'ALT_ID': 'NA;UGT84A74'})
    assert e.enzyme_id == 'Jreg_GGT2_UGT84A74'
    assert e.sequence_ids['ALT_ID'] == 'UGT84A74'
    assert e.source_annotations[0]['sequence_ids']['ALT_ID'] == 'NA;UGT84A74'
    assert 'JrGGT2' in symbols(e)


def test_equivalent_cells_merge_without_losing_rows_or_source_spellings():
    enzymes, compounds, lookup = {}, {}, {}
    logs = {k: set() for k in ('SUBSTRATE', 'DONOR', 'ACCEPTOR', 'PRODUCT')}
    for i, (name, alt) in enumerate([('JrGGT2','NA;UGT84A74'), ('GGT2','UGT84A74')]):
        ingest_enzyme_record(dict(INDEX=str(i), ENZYME_COMMON_NAME=name, SPECIES='Juglans regia',
                                 ALT_ID=alt), enzymes, compounds, lookup, logs)
    assert set(enzymes) == {'Jreg_GGT2_UGT84A74'}
    e = next(iter(enzymes.values()))
    assert e.row_index == {'0', '1'}
    assert e.to_dict()['source_names'] == ['GGT2', 'JrGGT2']
    assert len(e.to_dict()['source_annotations']) == 2
    assert e._sequence_conflicts == []
