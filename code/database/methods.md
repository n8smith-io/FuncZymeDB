# Methods — database construction

## Purpose

The database stage converts curated activity and compound tables into a JSON
database of enzymes, publication-specific reactions, compounds, identifiers,
and provenance. It can also build the corresponding sequence FASTA.

The stage is family-neutral. `SUBSTRATE` is the universal reaction input;
`DONOR`, `ACCEPTOR`, and `PRODUCT` are optional, non-exclusive roles used only
when they fit the enzyme family.

## Inputs

Copy the empty tables from `data/templates/` to `data/curated/`. Activity
`INDEX` values are required, unique, stable source-record identifiers. Compound
names may be bare names or semicolon-separated aliases, with the canonical name
first. Chemical structures and identifiers are optional.

If lineage validation is used, provide `data/curated/species_lineages.tsv` with
`BINOMIAL_NAME` and `CLADE1` through `CLADE8` columns. If manually curated
sequences are used, FASTA headers must identify activity-table enzymes as
described by `build_funczyme_database.py --help`.

## Build

Run from the repository root:

```bash
mkdir -p results/database
python code/database/build_funczyme_database.py \
  --compound_file data/curated/compound_data.tsv \
  --activity_file data/curated/activity_data.tsv \
  --species_lineages data/curated/species_lineages.tsv \
  --output_db results/database/funczymedb.json \
  --output_fasta results/database/sequences.fa \
  --person AB
```

In a Code Ocean reproducible run, the working directory is `/code`; use the
same interface with capsule-relative paths:

```bash
mkdir -p ../results/database
python database/build_funczyme_database.py \
  --compound_file ../data/curated/compound_data.tsv \
  --activity_file ../data/curated/activity_data.tsv \
  --species_lineages ../data/curated/species_lineages.tsv \
  --output_db ../results/database/funczymedb.json \
  --output_fasta ../results/database/sequences.fa \
  --person AB
```

Add `--fetch_seqs --ncbi_email <email>` for validated NCBI/UniProt retrieval.
Use `--sequence_record_cache results/database/sequence_records` to reuse remote
records across builds while rerunning validation. Use
`--seq_cache` to reuse previously trusted FASTA sequences, `--manual_fasta` for
curated sequences, and `--merge_seqs` with a tracked merge log when duplicate
sequence names require an irreproducible human choice.

## Established identifiers and compatible ingestion fixes

Enzyme IDs retain `<Gsss>_<enzyme abbreviation>_<priority identifier>`.
`Gsss` is the first letter of the genus and first three letters of the species,
for example `Arac_HPT1` or `Sreb_UGT75L21`. Existing qualified names are used as
supplied. When a table supplies an unqualified name, the builder adds the prefix
from SPECIES while retaining the source abbreviation. It does not infer whether
an abbreviation's existing short prefix (such as `Ak`) should be removed.

The unchanged accession priority is GENBANK_PROT, SWISSPROT_ID, UNIPROT_ID,
ALT_ID, GENBANK_NUC, then `NA`. The `_NA` suffix remains the compact indication
that no linked identifier was supplied. Incomplete species names are logged for
curation and retain their unqualified source name; no taxon code is invented.

Rows continue to group by that ID. Metadata differences and publication changes
do not create new IDs. Missing scalar annotations can be filled from later rows;
conflicting supplied values retain the earlier value and produce a warning with
source rows. Four-character species codes can collide and do not replace taxonomy
validation. Neither these collisions nor generic enzyme names are silently
resolved using hashes or extra records.

Whitespace in the final ID becomes underscores so standard FASTA parsers read
the complete identifier; display names retain the supplied text. A collision
between distinct names after this normalization fails explicitly. No alias is
arbitrarily selected as the biological name. Manual BLAST resolution rekeys the
registry and retains the previous ID in `alt_enzyme_id`. Accession retrieval
preserves source IDs; returned versions are recorded in the resolution report.

### Sequence evidence and unresolved records

Retrieval classifies complete accession tokens by syntax, even when a source
puts a protein accession in a nucleotide or UniProt column. Semicolon/comma cells
with one accession and gene aliases are supported; multiple accessions in the
selected cell require review. Lookup priority is protein, Swiss-Prot, UniProt,
nucleotide, then recognizable ALT_ID accessions. Gene symbols are not searched
as if they were accessions. Missing underscores in reserved RefSeq prefixes
(e.g. `NM121711`) are repaired before validating the returned record. A `.pro`
export suffix is removed. Dotted UniProt version strings are left for historical
sequence review, never reinterpreted as nucleotide accessions. Explicit GenBank
versions are never changed to guessed `.1`
versions. UniProt isoforms require an isoform-specific curated sequence.

NCBI protein GenBank records and UniProt JSON provide sequence and organism
evidence. Nucleotide records contribute annotated CDS translations only. More
than one distinct translated CDS is unresolved. Organism comparison uses the
first two scientific-name words, ignoring the hybrid cross marker and case;
synonyms are deliberately flagged for review. This is a binomial check, not
strain/subspecies identity or enzyme-family validation. Different sequences or
organisms across successfully fetched unambiguous identifiers are withheld.
Merged source-organism conflicts are withheld too. Recognizable named mutants,
variants, truncations, and fusions require manually curated sequences; a reference
accession alone does not establish the assay construct's sequence.

`sequence_resolution.json` records every enzyme's status, source rows, attempted
accessions, remote name/organism, returned accession, sequence checksum, response
checksum, and retrieval time. `failed_seq_fetches.log` includes all unresolved
enzymes, including those with no supported accession. Missing full names can be
filled from a validated remote record and are documented in the report; existing
curated names and source accession fields remain unchanged. These checks do not
prove that an accession is the enzyme assayed in a paper.

The persistent record cache stores successful parsed responses and their hashes,
not failures; failed lookups are retried on subsequent builds. Freeze this cache
for reproducibility. Requests have bounded timeouts/retries and are throttled to
less than three per second within one build; run builds sequentially when sharing
an IP/cache. Curated manual sequences precede fetching. FASTA cache/manual inputs
are trusted evidence and do not undergo remote organism validation; their status
is `existing_sequence`. Inputs and outputs cannot share paths.

The API formats follow [NCBI EFetch documentation](https://www.ncbi.nlm.nih.gov/books/NBK25499/)
and the [UniProt REST API](https://www.uniprot.org/help/api_queries).

Check a built pair against its source table with:

```bash
python code/database/audit_database.py \
  --activity data/curated/activity_data.tsv \
  --database results/database/funczymedb.json \
  --fasta results/database/sequences.fa \
  --sequence_report results/database/sequence_resolution.json \
  --output results/database/audit.json
```

The audit exits nonzero on broken references, changed reaction evidence, lost
citations, source-index loss, duplicate FASTA IDs, or sequence-checksum mismatch.
It separately reports source conflicts, incomplete names, and duplicate candidates.

Citations are retained when any of DOI, title, or PMID is present. Compound alias
collisions are reported with source rows. Unicode names, nonexclusive compound
roles, and offline NPClassifier skipping are supported. JSON field types,
missing-participant `NA` representation, activity INDEX values, and source fields
retain their established format. Sorting JSON keys and set-derived lists removes
hash-order noise without changing the schema.

Run the focused generic checks with:

```bash
python -m pytest -q code/tests/test_database_build.py \
  code/tests/test_database_information_preservation.py \
  code/tests/test_template_database_build.py code/tests/test_sequence_retrieval.py
```

## Maintenance utilities

Use `update_funczyme_database.py` for small, approval-driven curation fixes.
It previews compound-centered change packages before modifying a copy of the
database. Run each utility with `--help` for its complete interface.

`export_compound_classifications.py` exports cached compound classifications
from a built database. `extend_species_lineages.py` appends missing species with
blank lineage fields for manual curation.

## Reproducibility assumptions

- Preserve curated tables and manual merge decisions as tracked inputs.
- Record the responsible person and retain the database `log` block.
- Pin the environment and external reference-data versions.
- Treat fetched databases and web services as changing external dependencies;
  freeze release inputs and reuse caches when reproducing a release.
- Write generated database snapshots and FASTA files under `results/`.
