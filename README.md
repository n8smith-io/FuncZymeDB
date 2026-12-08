# FuncZymeDB

Use this template to build a database for a new enzyme family. Start with published
activity measurements and a table of compound names. The database links each
observation to its source and, when available, to a protein sequence. Once you
have characterized sequences and substrate labels, you can also use them to
predict activity for other family members.

[FuncZymeDB-BAHD](https://github.com/n8smith-io/FuncZymeDB-BAHD) is an end-to-end
example for BAHD acyltransferases, with the curated records, analyses and figures
that support the manuscript.

## Start a family database

1. Create a repository with **Use this template** and clone your new repository.
   In [environment/instance.yaml](environment/instance.yaml), name the family
   and maintainers, and describe how you decide which proteins belong. This
   file records your choices. The scripts take their paths on the command line.
2. From the root of your new checkout, create the environment and copy the
   blank tables into your working directory. Copy them once, before you begin
   entering data.

   ```bash
   conda env create -f environment/environment.yml
   conda activate funczymedb
   cp data/database/templates/*.tsv data/database/
   ```

3. Fill in `data/database/activity_data.tsv` with one row per source record.
   Give each row a stable `INDEX` so you can trace it back to its publication.
   Enter the compound names and their aliases in `data/database/compound_data.tsv`.
   The [table guide](data/database/templates/README.md) explains the fields
   and when to fill in the lineage and substrate label tables.
4. [Build and check the database](code/database/methods.md). The build writes
   `data/database/funczymedb.json`. Supply sequences if you also want a
   populated protein FASTA. If your goal is a curated database, you can stop here.

## Predict activity for new sequences

Decide which characterized proteins meet your family's membership rule. You
can [screen them with a family profile](code/family_membership/methods.md)
or supply your own accepted FASTA. In `data/database/substrate_labels.tsv`,
use the accepted FASTA IDs to record positive and negative observations for
each substrate label. Leave untested combinations out.

| Method | What you supply | What you get for a query protein |
| --- | --- | --- |
| [FuncPred-OG](code/orthology/methods.md) | OrthoFinder groups and their reference sequences, plus labeled family members | For each label, the fraction of tested group members with a positive observation, or a reason no score is available. |
| [FuncPred-AI](code/machine_learning/methods.md) | Characterized sequences with positive and negative labels, and a way to group related proteins for evaluation | A score for each label with a trained model, based on the query sequence. |

You can use either method on its own. Each guide covers preparing the inputs,
running the commands and interpreting the output.

## Share your family database

Update your README with the family definition, data sources and commands you
used. The [data guide](data/README.md) explains which files to keep, and the
[release checklist](docs/instance-checklist.md) covers what a reader needs to
rebuild your database. To check the workflow code in the activated environment,
run `python -m pytest -q code/tests`.

The template code and documentation use the [MIT License](LICENSE).
[CITATION.cff](CITATION.cff) gives the citation for the framework. In your
repository, credit the framework, your release and the sources of your curated
records.
