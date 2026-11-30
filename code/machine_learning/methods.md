# Train and deploy FuncPred-AI

Each observed substrate label is a binary task. Use the FASTA identifier
(`fasta_id` after database deduplication) as `sequence_id` in
`data/database/substrate_labels.tsv`. Enter observed positives and meaningful
negatives. Omit untested pairs. Reconcile observations for merged sequences
before training. Every labeled sequence needs a matching embedding.

## Embed characterized proteins

Run from the repository root. This example assumes the family screen has
produced `data/database/funczymedb.pfam.fa`. Use your own accepted FASTA if the
instance uses another membership rule.

```bash
python code/machine_learning/generate_protein_embeddings.py \
  --fasta data/database/funczymedb.pfam.fa --model esmc_600m --layer 33 --device cpu \
  --output results/machine_learning/characterized_embeddings.npz
```

The archive contains one mean vector over real residues per sequence. Layer
indices are zero-based. Omitting `--layer` uses ESMC output embeddings and is
compatible with archives from the original template. Layer 33 is an example
from the BAHD deployment. Choose the representation and regularization for
the new family before evaluating its held-out groups. Use `--device cuda`
for a CUDA-enabled installation.

## Define evaluation groups and fit logistic regression

The `evaluation_group` column holds related examples together. A blank group
uses the sequence ID as a singleton. To reproduce the grouping strategy used
for BAHDs, generate connected-component sequence clusters and combine them
with the orthogroup index. Set identity and coverage for your family.

```bash
mkdir -p results/machine_learning scratch
mmseqs easy-cluster data/database/funczymedb.pfam.fa results/machine_learning/sequences \
  scratch/mmseqs_cluster --cluster-mode 1 --min-seq-id 0.7 -c 0.8 \
  --cov-mode 0 -s 7.5 --alignment-mode 3

python code/machine_learning/train_funcpred_ai_models.py \
  --embeddings results/machine_learning/characterized_embeddings.npz \
  --labels data/database/substrate_labels.tsv \
  --clusters results/machine_learning/sequences_cluster.tsv \
  --orthology data/orthology/orthology.json --leave-one-group-out --C 0.1 \
  --bootstrap-replicates 1000 --output-dir results/machine_learning/trained_models
```

`--clusters` and `--orthology` are independently optional. A cluster TSV must
cover every embedded sequence. The trainer joins curated groups, clusters and
orthogroups transitively over the embedded sequences before assigning folds.
The same sequence has the same fold for every label. For grouped K-fold use
`--folds 5` in place of `--leave-one-group-out`.

The trainer fits a standard scaler and an unweighted L2 logistic regression
inside each training fold. `--C` sets inverse regularization strength.
`evaluation.json` reports label support, average precision and ROC AUC from
held-out decisions, and Brier score from group-cross-fitted calibration.
Optional bootstrap intervals resample whole evaluation groups with replacement
and report the number of draws that contained both classes. They describe
uncertainty in the pooled held-out ranking metrics for the fixed model.
`out_of_fold_predictions.tsv` includes the group, fold, decision value,
uncalibrated probability and cross-fitted probability for each scorable pair.

Deployment refits each eligible LR on all observed examples of that label.
A per-label Platt sigmoid uses count-smoothed targets and the matching
out-of-fold LR decision values. Only positive-slope maps qualify for
deployment. The evaluation records labels lacking two training classes in
a fold or having a nonpositive calibration slope. If none qualify, training
exits with the reasons. The numeric JSON bundle folds scaling into the
weights and bias. Export checks decision-score parity with the fitted
pipeline. The manifest pins the input hashes, feature representation, split
scheme, LR settings and numeric bundle hash.

## Score queries

```bash
python code/machine_learning/generate_protein_embeddings.py \
  --fasta results/query_family/members.fa --model esmc_600m --layer 33 --device cpu \
  --output results/prediction/query_embeddings.npz
python code/machine_learning/predict_with_funcpred_ai.py \
  --embeddings results/prediction/query_embeddings.npz \
  --models results/machine_learning/trained_models/funcpred_ai_models.json \
  --output results/prediction/funcpred_ai.tsv
```

Training and query archives must match in model, layer and feature count.
Sort `score` descending within a task and label to rank candidates.
`raw_score` gives the LR probability before calibration. New models leave
`threshold` and `predicted` blank unless you supply an instance-validated
`--threshold`. The predictor also reads trusted template joblib bundles.
Version 1 retains its original scores and threshold by default.
