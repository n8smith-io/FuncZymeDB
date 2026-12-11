"""Family-neutral normalization of enzyme abbreviations and identifier cells."""
import re
import unicodedata

IDENTIFIER_FIELDS = ('GENBANK_PROT', 'GENBANK_NUC', 'UNIPROT_ID', 'SWISSPROT_ID', 'ALT_ID')
MISSING = {'', 'NA', 'N/A', 'NONE', 'NULL', 'NAN'}


def identifier_tokens(value):
    """Parse list delimiters, remove missing placeholders, retain real aliases.

    Slashes and internal whitespace are not delimiters: both can be part of a
    submitted identifier or its annotation. Order and case remain meaningful.
    """
    tokens = re.split(r'[;,|]', unicodedata.normalize('NFC', str(value or '')))
    return list(dict.fromkeys(t.strip() for t in tokens if t.strip().upper() not in MISSING))


def normalize_identifier_cell(value):
    return ';'.join(identifier_tokens(value)) or 'NA'


def strip_species_abbreviation(name, genus, species):
    """Remove a matching conventional two-letter prefix (JrGGT2 -> GGT2).

    Require a lowercase species initial and an uppercase/digit remainder to
    avoid cutting family symbols (UGT1), words, or locus IDs (At2g36800).
    Taxonomy must already have been checked for a usable genus and species.
    """
    prefix = genus[0].upper() + species[0].lower()
    if len(name) <= 2 or name[:2].lower() != prefix.lower() or not name[1].islower():
        return name
    remainder = name[2:].lstrip('_-')
    if not remainder or not re.match(r'[A-Z0-9]', remainder):
        return name
    if re.match(r'\d+[a-z]', remainder):
        return name
    return remainder
