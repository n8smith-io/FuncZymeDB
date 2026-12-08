# Predict substrate activity with FuncPred-AI

FuncPred-AI turns each protein sequence into a vector of numbers, called an
embedding, and trains a separate logistic regression model for each substrate
label. Start with the FASTA of characterized family members and their
[substrate labels](../../data/database/templates/README.md). Every labeled
sequence needs a matching FASTA ID, including after duplicate sequences have
been merged.

## Embed the characterized proteins

Run from the repository root. The example uses the accepted FASTA from the
[family screen](../family_membership/methods.md). Supply your own accepted
FASTA if you use another membership rule.

```bash
python code/machine_learning/generate_protein_embeddings.py \
  --fasta data/database/funczymedb.pfam.fa --model esmc_600m --device cpu \
  --output results/machine_learning/characterized_embeddings.npz
```

The archive contains one vector per sequence, averaged over its amino acids.
By default the script uses the ESMC model's output embeddings. To use a
specific model layer, add `--layer` with its zero-based index. Use the same
model and layer for characterized proteins and queries. If your installation
supports CUDA, you can use `--device cuda`.

## Fit and evaluate the models

Use `evaluation_group` in the label table to keep related proteins together
when testing how well a model predicts activity for unseen groups. A blank
group uses the sequence ID. Define the groups and choose the model settings
before evaluating performance. Once the table is ready, run the trainer from the repository root.

```bash
python code/machine_learning/train_funcpred_ai_models.py \
  --embeddings results/machine_learning/characterized_embeddings.npz \
  --labels data/database/substrate_labels.tsv \
  --folds 5 --output-dir results/machine_learning/trained_models
```

This holds out each group once across up to five folds, using the same fold
assignments for every label. Training needs at least two groups with observed
labels. For each label, each training split must include both positive and
negative observations. Within each split, the trainer scales the features
and fits an unweighted logistic regression. Set `--C` to choose its inverse
regularization strength (default `0.1`).

You can also group proteins by sequence similarity. For example, this command
clusters proteins at 70% identity and 80% coverage of both sequences. Choose
cutoffs appropriate to your family.

```bash
mkdir -p results/machine_learning scratch
mmseqs easy-cluster data/database/funczymedb.pfam.fa results/machine_learning/sequences \
  scratch/mmseqs_cluster --cluster-mode 1 --min-seq-id 0.7 -c 0.8 \
  --cov-mode 0 -s 7.5 --alignment-mode 3
```

Add `--clusters results/machine_learning/sequences_cluster.tsv` to the
training command to use these groups. If you built an [orthogroup index](../orthology/methods.md),
you can also add `--orthology data/orthology/orthology.json`. The trainer
keeps sequences linked by any of the supplied groupings together, including
indirect links. The cluster table must cover every embedded sequence.
To evaluate one group at a time, replace `--folds 5` with `--leave-one-group-out`.

## Read the training results

In `results/machine_learning/trained_models/`, inspect these files before
scoring queries.

| File | What to look for |
| --- | --- |
| `evaluation.json` | Counts of positive and total observations per label. Average precision and ROC AUC summarize how well held-out sequences are ranked. The Brier score measures the accuracy of calibrated probabilities. |
| `out_of_fold_predictions.tsv` | Each scored observation with its group, held-out fold, decision value and probabilities before and after calibration. |
| `funcpred_ai_models.json` | Models refitted on all observations for each eligible label, including the parameters used to convert decision values into probabilities. |
| `manifest.json` | Input and model checksums, embedding choice, software versions and training settings. |

Calibration fits a sigmoid to held-out decision values for each label.
Evaluation also holds out groups when fitting that sigmoid. A label with
insufficient training classes or a nonpositive calibration slope is excluded
from the saved models. If no label qualifies, the command exits and lists
the reasons. For uncertainty intervals on the ranking metrics, add
`--bootstrap-replicates 1000`. The trainer resamples whole groups and reports
how many draws contained both classes.

## Score new sequences

Use the accepted query FASTA from your family screen and match the training
model, layer and feature count.

```bash
python code/machine_learning/generate_protein_embeddings.py \
  --fasta results/query_family/members.fa --model esmc_600m --device cpu \
  --output results/prediction/query_embeddings.npz
python code/machine_learning/predict_with_funcpred_ai.py \
  --embeddings results/prediction/query_embeddings.npz \
  --models results/machine_learning/trained_models/funcpred_ai_models.json \
  --output results/prediction/funcpred_ai.tsv
```

Sort `score` from highest to lowest within each task and label to rank
candidates. The `raw_score` column gives the probability before calibration.
If you have validated a cutoff for your family, pass it with `--threshold`
to fill the `predicted` column. The predictor also accepts trusted joblib
bundles from earlier versions and retains the version 1 threshold by default.
