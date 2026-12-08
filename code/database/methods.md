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
| GenBank protein accessions | Fill in `GENBANK_PROT` and add `--fetch_seqs --ncbi_email you@example.org` with your own email address. |
| Manually curated proteins | Set `MANUAL_SEQUENCE` to `1` for the corresponding activity records and add `--manual_fasta data/database/manual_sequences.fa`. |
| FASTA from a previous build | Add `--seq_cache path/to/previous.fa` to reuse known sequences. Combine with the GenBank options to fetch missing ones. |

For a manual FASTA, use the complete enzyme ID as the header, without a
description. The builder joins `ENZYME_COMMON_NAME` and the first available
accession with an underscore. It checks `GENBANK_PROT`, `SWISSPROT_ID`,
`UNIPROT_ID`, `ALT_ID` and `GENBANK_NUC` in that order, and uses `NA` if
all are blank. For example, a record with common name `Enz1` and no
accession needs the header `>Enz1_NA`.

To merge identical proteins within the same curated species, add
`--merge_seqs --merge_log data/database/sequence_merge.log`. Keep the log to
reuse header choices on later builds. Records without a species retain
separate FASTA IDs. Use the final `fasta_id` when matching a database record
to a sequence or substrate label.

## Later updates

For a small compound correction, edit the source tables and use
`update_funczyme_database.py` to preview and approve changes to the JSON.
Use `export_compound_classifications.py` to export compound classifications
from a build. Both utilities accept `--help`.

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
