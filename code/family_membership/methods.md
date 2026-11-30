# Screen proteins with a family profile

Supply a single versioned protein HMM for the new family. Document the profile
source and the rationale for its acceptance threshold in
`environment/instance.yaml`. Run from the repository root after the database
build.

```bash
python code/family_membership/screen_family.py \
  --profile data/database/family.hmm \
  --fasta data/database/funczymedb.fa \
  --database data/database/funczymedb.json \
  --output-database data/database/funczymedb.pfam.json \
  --output-fasta data/database/funczymedb.pfam.fa \
  --output-dir results/family --person AB
```

HMMER uses the profile gathering threshold by default. For a custom profile
supply a family-validated full-sequence bit-score threshold with `--min-score`.
The output includes the original HMMER target table, a call for every screened
FASTA ID in `membership.tsv`, the accepted-only `funczymedb.pfam.fa`, and a manifest
with the profile checksum and cutoff. The annotated database retains all
curation records. Records sharing a FASTA ID share a call. Records without a
sequence in the input FASTA receive `unscreened`.

To screen queries, use the same profile and threshold, pass the query FASTA,
omit `--database`, `--output-database`, and `--output-fasta`, and choose a separate output directory such as
`results/query_family`. Use the accepted FASTA for in-family AI predictions,
or supply the full call table to FuncPred-OG to keep search results for every
query. Instances using another family boundary can supply their own member
FASTA and document its identifiers and provenance.
