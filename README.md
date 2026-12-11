# FuncZymeDB

Use this template to build a database for a new enzyme family. Start with published
activity measurements and a table of compound names. The database links each
observation to its source and, when available, to a protein sequence. Once you
have characterized sequences and substrate labels, you can also use them to
predict activity for other family members.

[FuncZymeDB-BAHD](https://github.com/n8smith-io/FuncZymeDB-BAHD) is an end-to-end
example for BAHD acyltransferases, with the curated records, analyses and figures
that support the manuscript.

## Run the tiny offline example

With the [project environment](environment/environment.yml) active, run this
command from the repository root.

```bash
bash examples/tiny/run.sh
```

The script builds a database from six synthetic 32-residue proteins and scores
three queries for labels A, B and C. Open `results/tiny/funcpred_og.tsv` and
`results/tiny/funcpred_ai.tsv` to compare the nine scores from each method.
Pass a directory as the first argument to write the results elsewhere.

The [example inputs](examples/tiny/inputs) include the local sequences,
activity and compound records, labels and a hand-written OrthoFinder-format
table. The compound table supplies SMILES for ethanol (A), glycerol (B) and
trans-cinnamic acid (C). The builder imports saved NPClassifier annotations
for these structures. The substrate observations are synthetic.

All six proteins are accepted members of the example family.
FuncPred-OG searches the FASTA produced by the build with MMseqs2.
FuncPred-AI trains on [precomputed ESMC-600M embeddings](examples/tiny/precomputed)
and holds out one orthogroup at a time. The two NPZ files were generated
with `esm==3.2.0` on CPU. Each protein has 1,152 features averaged over its
residues. To regenerate them from the FASTAs, run
`REGENERATE_EMBEDDINGS=1 bash examples/tiny/run.sh`. That run requires the
ESMC-600M weights, which the model loader downloads if needed.

For `query_1`, one of the two members of OG1 is positive for A, giving
an OG score of 0.5. The AI model ranks A highest for that query.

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
   populated protein FASTA. For records with several possible sequences, the
   [sequence review tables](code/database/methods.md#human-sequence-review-tables)
   show the candidates and preserve curator decisions across builds. If your
   goal is a curated database, you can stop here.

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
