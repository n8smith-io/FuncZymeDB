# Build the orthogroup index and run FuncPred-OG

Start with an OrthoFinder wide `Orthogroups.tsv` and the corresponding
reference protein FASTA. IDs in the table and FASTA must use the same unique
first header tokens. To generate the table, put one proteome FASTA per species
in a directory and run `orthofinder -f data/orthology/proteomes`. Copy the
resulting `Orthogroups/Orthogroups.tsv` to the input path below and concatenate
the matching reference sequences into `family_reference.fa`. Record the
OrthoFinder version, proteome releases and commands for the instance.

## Place the characterized sequences

Run from the repository root. This example uses outputs from the family screen.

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
a best reference hit without an assigned group. Both abstain. Multiple enzyme
records sharing a FASTA ID receive the same assignment and count as one
sequence for transfer. Use canonical FASTA IDs for the substrate label table.

If OrthoFinder already included the characterized proteins, omit both FASTA
arguments to use direct identifier matches. An instance with its own membership
rule can supply the original database and its accepted characterized FASTA.

## Predict for queries

```bash
python code/orthology/predict_with_funcpred_og.py \
  --query-fasta data/prediction/query.fa \
  --reference-fasta data/orthology/family_reference.fa \
  --orthology data/orthology/orthology.json \
  --labels data/database/substrate_labels.tsv \
  --query-membership results/query_family/membership.tsv \
  --characterized-fasta data/database/funczymedb.pfam.fa \
  --output results/prediction/funcpred_og.tsv
```

The main table reports the placed group, label support fraction, number of
observed sequences and the best reference hit. A query's own identifier is
excluded from label evidence. For a held-out evaluation, supply only labels
from the training groups. The optional query membership table adds the family
call to each result, including queries below the profile threshold.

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
