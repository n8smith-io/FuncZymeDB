# Fill in the starter tables

Copy the four tab-separated files into `data/database/` once when you start
your project. Keep the headers and edit the working copies. Start with the
activity and compound tables.

## Record an observation

In `activity_data.tsv`, give each source record its own row and a unique,
stable `INDEX`. If two publications report on the same enzyme, keep both
records. Enter the publication, the experimental evidence and the curator
so a reader can trace each observation.

Use a short `ENZYME_COMMON_NAME` without spaces and give the sequence
accession when available. Put the descriptive name in `ENZYME_FULL_NAME`.
List reaction inputs in `SUBSTRATE`. Use `DONOR`, `ACCEPTOR` and `PRODUCT`
when those roles apply. Separate multiple compounds in a cell with semicolons.
Use `FAMILY_MEMBERSHIP_REFERENCE` and `FAMILY_MEMBERSHIP_CALL` to record
curated evidence about whether the protein belongs to the family.

## Match compound names

In `compound_data.tsv`, put the preferred name first in `COMPOUND_NAME`,
followed by any aliases separated by semicolons. Use one of these names in
the activity table so the builder can match observations across papers.
Add chemical identifiers and verified structures when available. A name is
enough for a substrate such as a polymer that has no small-molecule identifier.

## Check species names

For lineage validation, enter one `BINOMIAL_NAME` per species in
`species_lineages.tsv` and fill in the relevant `CLADE1` through `CLADE8`
columns. The builder checks that each activity record's `KINGDOM` appears
among that species' clades. The [database guide](../../../code/database/methods.md)
also covers building without this check.

## Label sequences for prediction

Fill in `substrate_labels.tsv` only if you plan to use FuncPred-OG or
FuncPred-AI. Define what counts as a positive or negative observation for
your family. Use one row per sequence, task and label.

| Column | What to enter |
| --- | --- |
| `sequence_id` | The protein's ID in the accepted FASTA. If several records share a sequence after merging, reconcile their observations under its final `fasta_id`. |
| `task` | The question the assay addresses, such as substrate use or product formation. |
| `label` | The compound or class you are scoring within that task. |
| `value` | `1` for a positive observation or `0` for an experimentally supported negative. Omit the row when the pair was untested. |
| `evaluation_group` | A shared name for sequences that should stay together when evaluating FuncPred-AI. A blank cell uses the sequence ID as its group. |
