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
for example `Arac_HPT1` or `Sreb_UGT75L21`. Existing four-letter qualifiers are
retained. A matching two-letter genus/species abbreviation is removed from the
name body: `JrGGT2` with Juglans regia becomes `Jreg_GGT2`. This requires a
lowercase species initial and an uppercase/digit remainder; all-uppercase family
symbols, mismatched prefixes, and locus forms such as `At2g36800` are retained.
Original names remain in `source_names` and are used for sequence discovery.

Identifier cells are parsed on semicolons, commas, and pipes. Blank and missing
tokens (`NA`, `N/A`, `None`, `null`, `nan`, case-insensitive) are removed, real
tokens are deduplicated in source order, and separators become semicolons.
Slashes and internal whitespace are preserved. `NA;UGT84A74` therefore becomes
`UGT84A74`; it stays an alternative ID and does not replace the common name.
`source_annotations` retains each input row's original name and identifier cells.
This normalization is family-neutral and contains no nomenclature registry rules.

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

Retrieval classifies complete accession tokens by syntax, even in mislabeled
columns. All accessions in a cell and later conflicting source rows are attempted.
Source string differences do not block retrieval: versions, nucleotide translations,
and UniProt records may resolve to the same protein. Missing RefSeq underscores
and `.pro` export suffixes are repaired; explicit accession versions are not guessed.
Dotted UniProt version strings still need historical sequence review.

Organism strings are evidence, not a literal equality requirement. A binomial
match is accepted directly; otherwise the resolver consults NCBI Taxonomy's
scientific synonyms/equivalent names for the returned organism. Additional
curator-confirmed equivalences can be supplied with `--species_aliases`, a TSV
containing `SOURCE_NAME`, `ACCEPTED_NAME`, and `EVIDENCE`. Each acceptance records
its method and source. This does not validate a strain, cultivar, assay construct,
or family membership. Deprecated extraction taxonomy and match tags must not be
used to promote accessions or certify identities in an instance's importer.

Use `--discover_sequences` to search gene/locus symbols that are not accessions.
UniProt exact-gene searches use source SPECIES as an initial search hint and
retry globally when that search is empty, allowing discovery under changed
organism names. NCBI Protein name searches provide another route. Search hits
require an exact gene/name token match and independent taxonomic compatibility
before assignment; generic words, insertion-line IDs, and arbitrary first hits
are not accepted. Search queries, empty results, returned records, and taxonomy
responses are cached with timestamps and checksums. These caches freeze an
observed search result, not a permanent assertion that no sequence exists.

A unique sequence shared by eligible candidates can be assigned. If candidates
differ, a unique exact-name-supported sequence can disambiguate them; competing
matches remain unresolved. Explicitly named mutants still require the relevant
assay sequence, but available reference candidates are downloaded for review.
Multiple CDSs or accession lists are therefore reasons to compare candidates,
not reasons to skip the lookup entirely.

`sequences.fa` contains assigned sequences. `sequence_candidates.fa`, beside the
resolution report, retains all usable retrieved candidates, including unresolved
identities, reference sequences for named variants, and taxonomic discrepancies.
Candidate IDs are accession-based with a sequence checksum suffix; they do not
change enzyme IDs. `sequence_resolution.json` links every candidate to source
rows, lookup method, returned name/organism, taxonomy evidence, and checksum.
Unresolved assignment does not imply unavailable sequence. Search/service errors
are distinguished from searches that returned no candidate.

Missing full names may be filled from an assigned record with evidence in the
report. Source accession fields and existing names remain intact. Exact-name and
taxonomy support improve assignment but do not independently establish which
construct a publication assayed. Review contradictions before a training release.

Network failures are retried on subsequent builds. Freeze caches for reproducible
releases. Requests are bounded and throttled below three per second for NCBI and ten
per second for UniProt searches, with at most four concurrent requests;
run builds sequentially when sharing an IP/cache. Manual sequences and trusted
FASTA caches precede retrieval and are marked `existing_sequence`, without fresh
remote validation. Inputs and outputs cannot share paths.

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
  code/tests/test_template_database_build.py code/tests/test_sequence_retrieval.py \
  code/tests/test_sequence_discovery.py code/tests/test_database_audit.py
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

## Human sequence review tables

Run `export_sequence_review.py` with `--database`, `--sequence_report`, and
`--output_dir` after assembly. It exports readable enzyme summaries, distinct
candidate sequences, ambiguous choices, original activity cells, and optional
reference-name evidence. Full nested provenance remains in the JSON report.
Identical amino-acid sequences collapse to one candidate row while retaining
all accessions. Different lengths and equal-length residue differences are
described without selecting a preferred protein. The longest supported sequence
is only a comparison reference.

The exporter retains `review_decision`, `chosen_accession`, `reviewer`, and
`review_notes` from the existing unresolved table and stores them in
`review_decisions.tsv`, including decisions for subsequently resolved records.
These annotations do not themselves modify sequence assignments. Optional
reference evidence is supplied by instance-specific adapters; the exporter
contains no family-specific name recognition or assignment rules.
