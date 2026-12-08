# Screen proteins for family membership

If you define the family with a profile hidden Markov model (HMM), supply one
protein profile and record its source, version and cutoff in
[environment/instance.yaml](../../environment/instance.yaml). If you use a
different rule, document it there and supply a FASTA of accepted proteins
with the same IDs as the database.

## Screen characterized proteins

After the [database build](../database/methods.md), run the following from the
repository root with your profile and a populated protein FASTA. Replace
`AB` with your name or initials. HMMER uses the gathering threshold stored in
the profile. If the profile lacks that threshold or your family uses a
different cutoff, pass the full-sequence bit score with `--min-score`.

```bash
python code/family_membership/screen_family.py \
  --profile data/database/family.hmm \
  --fasta data/database/funczymedb.fa \
  --database data/database/funczymedb.json \
  --output-database data/database/funczymedb.pfam.json \
  --output-fasta data/database/funczymedb.pfam.fa \
  --output-dir results/family --person AB
```

Use `funczymedb.pfam.fa` for downstream steps. It contains the proteins that
passed. The annotated JSON retains every database record. Records sharing a
FASTA ID share a call, and a record without a screened sequence is marked
`unscreened`. In `results/family/`, `membership.tsv` gives the call for each
input protein, `hits.tbl` contains the HMMER hits and `manifest.json` records
the profile checksum and cutoff.

## Screen new queries

Use the same profile and cutoff for new sequences. For a profile with a
gathering threshold, run the following from the repository root.

```bash
python code/family_membership/screen_family.py \
  --profile data/database/family.hmm \
  --fasta data/prediction/query.fa \
  --output-dir results/query_family --person AB
```

Use `results/query_family/members.fa` to score accepted queries with
[FuncPred-AI](../machine_learning/methods.md). To view the family call beside
[FuncPred-OG](../orthology/methods.md) results for every query, pass the
original query FASTA and the matching `results/query_family/membership.tsv`.
