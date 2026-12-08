# Build the orthogroup index and run FuncPred-OG

FuncPred-OG assigns a query to an orthogroup, a group of genes descended
from a common ancestral gene. It then looks up substrate observations for
characterized proteins in that group.

## Prepare the reference

You need an OrthoFinder `Orthogroups.tsv` (one species per column) and the
corresponding reference protein FASTA. Use unique protein IDs. The ID in the
table must match the FASTA header up to the first whitespace.

If you need to generate the table, put one proteome FASTA per species in
`data/orthology/proteomes/` and run `orthofinder -f data/orthology/proteomes`.
Copy the resulting `Orthogroups/Orthogroups.tsv` to `data/orthology/` and
combine the matching reference sequences in `data/orthology/family_reference.fa`.
Record the OrthoFinder version, proteome releases and commands you used.

## Place the characterized sequences

Run from the repository root. This example uses the accepted FASTA and
annotated JSON from the [family screen](../family_membership/methods.md).
Replace `AB` with your name or initials.

```bash
python code/orthology/build_orthology_database.py \
  --orthogroups data/orthology/Orthogroups.tsv \
  --reference-fasta data/orthology/family_reference.fa \
  --characterized-fasta data/database/funczymedb.pfam.fa \
  --database data/database/funczymedb.pfam.json \
  --output data/orthology/orthology.json \
  --annotated-database data/database/funczymedb.pfam.og.json --person AB
```

Exact reference members retain their OrthoFinder assignment. MMseqs2 places
other characterized proteins by best bit score, then E-value and target ID.
The index records per-sequence evidence and distinguishes a missing hit from
a best reference hit without an assigned group. In either case the protein
receives no assignment. Records sharing a FASTA ID receive the same
assignment and count as one sequence for label transfer.

If OrthoFinder already included the characterized proteins, omit both FASTA
arguments to use direct identifier matches. An instance with its own membership
rule can supply the original database and its accepted characterized FASTA.

## Predict for queries

Prepare the query FASTA and the [substrate label table](../../data/database/templates/README.md).
If you screened the queries, you can include the calls with
`--query-membership results/query_family/membership.tsv`. Its IDs must match
the query FASTA exactly. This adds a column to the results and retains all
queries, including those below the family cutoff.

```bash
python code/orthology/predict_with_funcpred_og.py \
  --query-fasta data/prediction/query.fa \
  --reference-fasta data/orthology/family_reference.fa \
  --orthology data/orthology/orthology.json \
  --labels data/database/substrate_labels.tsv \
  --characterized-fasta data/database/funczymedb.pfam.fa \
  --output results/prediction/funcpred_og.tsv
```

Read `score` together with `n_evidence`. For example, if two of three
characterized sequences tested for a label were positive, the score is 2/3
and the evidence count is 3. Untested group members do not enter the count.
When no score is available, `status` gives the reason. A query's own identifier is
excluded from label evidence. For a held-out evaluation, supply only labels
from the training groups.

With `--characterized-fasta`, the adjacent `.neighbors.tsv` reports same-group
characterized hits and any higher-identity alternatives. A query without
same-group hits receives its highest-identity labeled neighbor when available.
The status distinguishes unrestricted neighbors from same-group evidence.
Join `characterized_hit` to the labels table to inspect the observations.

Both stages use the same MMseqs2 search settings, including 80% bidirectional
coverage by default. Set `--coverage` consistently when changing that cutoff.
To replay saved searches, supply `--search-results` for reference placement or
`--characterized-search-results` for query neighbors. The headerless TSV
columns are query ID, target ID, percent identity (0–100), alignment length,
E-value and bit score. Retain the search settings with any reused results.
