# Build a family database

The builder reads the working copies of `activity_data.tsv` and
`compound_data.tsv`. The JSON output links enzymes, reactions and compounds
back to the source records. You can build it as soon as you have curated
observations, even if you are still collecting protein sequences.

## First build

Follow the [table guide](../../data/database/templates/README.md) to prepare
your inputs. Run this command from the repository root, replacing `AB` with
your initials or name. This first build skips lineage validation. To check
lineages, fill in `species_lineages.tsv` and replace `--skip_kingdom_check`
with `--species_lineages data/database/species_lineages.tsv`.

```bash
python code/database/build_funczyme_database.py \
  --compound_file data/database/compound_data.tsv \
  --activity_file data/database/activity_data.tsv \
  --output_db data/database/funczymedb.json \
  --output_fasta data/database/funczymedb.fa \
  --skip_kingdom_check \
  --person AB
```

Open `data/database/funczymedb.json` and trace an enzyme back to the activity
row and publication you entered. The build log identifies the inputs and
person who ran the command. Review any unmatched compound names printed during
the build against the names and aliases in your compound table. With
header-only tables, expect empty enzyme, reaction and compound collections.

## Include protein sequences

The first-build command writes an empty FASTA. To populate it, add the
appropriate options to the same command. The builder rewrites the output
FASTA on each run, so keep source and cache files at separate paths.

| Sequence source | What to add |
| --- | --- |
| NCBI or UniProt accessions | Fill in the relevant accession columns and add `--fetch_seqs --ncbi_email you@example.org` with your own email address. |
| Manually curated proteins | Set `MANUAL_SEQUENCE` to `1` for the corresponding activity records and add `--manual_fasta data/database/manual_sequences.fa`. |
| FASTA from a previous build | Add `--seq_cache path/to/previous.fa` to reuse known sequences. Combine with the retrieval options to fetch missing ones. |

Use the complete enzyme ID from the built JSON as each manual FASTA header.
For example, an `Enz1` from *Genus species* with no accession has the
header `>Gspe_Enz1_NA`. When updating a database built with unqualified IDs,
use each source row's `INDEX` and species to match the old and new records.
Update identifiers in your manual FASTA, orthogroup table, labels and embedding
cache together, preserving the sequence associated with each ID.

To merge identical proteins within the same curated species, add
`--merge_seqs --merge_log data/database/sequence_merge.log`. Keep the log to
reuse header choices on later builds. Records without a species retain
separate FASTA IDs. Use the final `fasta_id` when matching a database record
to a sequence or substrate label.

## Later updates

For a small compound correction, edit the source tables and use
`update_funczyme_database.py` to preview and approve changes to the JSON.
Run the updater with `--help` for its options.

To prepare the lineage table for manual curation, append species from the
activity table using the updater.

```bash
python code/database/update_funczyme_database.py extend-lineages \
  --tsv data/database/species_lineages.tsv \
  --activity_tsv data/database/activity_data.tsv
```

Review `data/database/species_lineages.updated.tsv`, fill in the blank
clades and use it for lineage validation. To supply a list of species
instead, replace `--activity_tsv` with `--unique` and the path to a
text file containing one species per line.

Keep the source tables, sequence versions and merge choices with your
release. Compound structure annotations can come from the NPClassifier web
service. To reuse annotations from an earlier build, pass its JSON with
`--npclassifier_cache_db`.

For a Code Ocean run starting in `/code`, invoke
`database/build_funczyme_database.py`, read the tables from
`../data/database/` and set the output paths under `../results/database/`.

## Enzyme identifiers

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

The accession priority is GENBANK_PROT, SWISSPROT_ID, UNIPROT_ID,
ALT_ID, GENBANK_NUC, then `NA`. The `_NA` suffix remains the compact indication
that no linked identifier was supplied. Incomplete species names are logged for
curation and retain their unqualified source name; no taxon code is invented.

Rows group by that ID. Metadata differences and publication changes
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

## Sequence evidence and unresolved records

Use `--sequence_record_cache results/database/sequence_records` to reuse fetched
records across builds. The builder reruns validation on cached records. Pass
`--sequence_report results/database/sequence_resolution.json` to write the
assignment evidence alongside the candidate FASTA in that directory.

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

The FASTA named by `--output_fasta` contains assigned sequences. `sequence_candidates.fa`, beside the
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

## Audit a build

Compare the database and FASTA to their source rows. For builds that fetched
sequences, include the resolution report from that build. For a manual-only
build, omit the `--sequence_report` option.

```bash
python code/database/audit_database.py \
  --activity data/database/activity_data.tsv \
  --database data/database/funczymedb.json \
  --fasta data/database/funczymedb.fa \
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
