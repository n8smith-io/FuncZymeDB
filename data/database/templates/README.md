# Curation table templates

Copy these empty tab-separated tables into `data/database/` and populate them
for the instance. Do not edit the templates in place.

## Activity records

Each row in `activity_data.tsv` represents one publication-specific source
record. Use a whitespace-free short `ENZYME_COMMON_NAME` and accession for
sequence identifiers. Put the descriptive protein name in `ENZYME_FULL_NAME`.
`INDEX` must be unique and stable. `SUBSTRATE` is the universal input;
`ACCEPTOR`, `DONOR`, and `PRODUCT` are optional, non-exclusive roles. Multiple
values are separated with semicolons. Record accession, evidence, acquisition,
review, and curator provenance wherever available.

`FAMILY_MEMBERSHIP_REFERENCE` and `FAMILY_MEMBERSHIP_CALL` record the evidence
used to include a sequence in this instance. They do not prescribe a particular
database or boundary method.

## Compound records

`compound_data.tsv` standardizes canonical names and aliases. Chemical
identifiers and structures are optional because not every substrate is a
discrete small molecule. State how structures and aliases were verified.

## Species lineages

For lineage validation, enter one `BINOMIAL_NAME` per species with its clades
in the supplied `species_lineages.tsv`. The build checks that the activity
record's `KINGDOM` occurs among the species' clades.

## Substrate labels

`substrate_labels.tsv` is the explicit contract between curation and both
FuncPred methods. Each row records a binary substrate observation for one
sequence, task, and family-defined substrate label. Tasks may represent
different substrate roles, ontology levels, or prediction endpoints. Both
positive (`1`) and experimentally meaningful negative (`0`) observations must
be explicit; do not silently convert missing or untested activities to zero.
`evaluation_group` defines the unit kept together during cross-validation
and can be combined with orthogroups and sequence clusters by the trainer.
Use canonical FASTA IDs in this table, including after deduplication.
