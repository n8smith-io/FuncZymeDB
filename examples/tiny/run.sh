#!/usr/bin/env bash
set -euo pipefail

example_dir=$(cd -- "$(dirname -- "$0")" && pwd)
root=$(cd -- "$example_dir/../.." && pwd)
inputs="$example_dir/inputs"
cache="$example_dir/precomputed"
out=${1:-"$root/results/tiny"}
python=${PYTHON:-python}
mkdir -p -- "$out"

# Ingest SMILES from the compound table. The saved NPClassifier responses cover
# these three structures. A build with new structures can query the service.
"$python" "$root/code/database/build_funczyme_database.py" \
    --activity_file "$inputs/activity_data.tsv" --compound_file "$inputs/compound_data.tsv" \
    --species_lineages "$inputs/species_lineages.tsv" --manual_fasta "$inputs/manual_sequences.fa" \
    --npclassifier_cache_db "$cache/npclassifier.json" \
    --output_db "$out/funczymedb.json" --output_fasta "$out/funczymedb.fa" --person example

# All six proteins are accepted family members and have direct orthogroup assignments.
"$python" "$root/code/orthology/build_orthology_database.py" \
    --orthogroups "$inputs/Orthogroups.tsv" --database "$out/funczymedb.json" \
    --output "$out/orthology.json" --person example

"$python" "$root/code/orthology/predict_with_funcpred_og.py" \
    --query-fasta "$inputs/queries.fa" --reference-fasta "$out/funczymedb.fa" \
    --orthology "$out/orthology.json" --labels "$inputs/substrate_labels.tsv" \
    --threads 1 --output "$out/funcpred_og.tsv"

# A full run on new sequences requires the ESMC-600M weights. Set
# REGENERATE_EMBEDDINGS=1 to run inference on both FASTAs using those weights.
# The default copies the same mean-pooled ESMC outputs generated for this example.
if [[ ${REGENERATE_EMBEDDINGS:-0} == 1 ]]; then
    embed="$root/code/machine_learning/generate_protein_embeddings.py"
    "$python" "$embed" --model esmc_600m --device cpu \
        --fasta "$out/funczymedb.fa" --output "$out/characterized.npz"
    "$python" "$embed" --model esmc_600m --device cpu \
        --fasta "$inputs/queries.fa" --output "$out/queries.npz"
else
    if ! (cd "$example_dir" && shasum -a 256 -c precomputed/embeddings.sha256) ||
        ! cmp "$out/funczymedb.fa" "$inputs/manual_sequences.fa"; then
        echo "Bundled embeddings require the original FASTAs. Use REGENERATE_EMBEDDINGS=1 for new sequences." >&2
        exit 1
    fi
    cp "$cache/characterized.npz" "$cache/queries.npz" "$out/"
fi

# Fit and evaluate one model per label, then score the query embeddings.
"$python" "$root/code/machine_learning/train_funcpred_ai_models.py" \
    --embeddings "$out/characterized.npz" --labels "$inputs/substrate_labels.tsv" \
    --orthology "$out/orthology.json" --leave-one-group-out --output-dir "$out/models"

"$python" "$root/code/machine_learning/predict_with_funcpred_ai.py" \
    --embeddings "$out/queries.npz" --models "$out/models/funcpred_ai_models.json" \
    --output "$out/funcpred_ai.tsv"

printf 'Predictions written to %s/funcpred_og.tsv and %s/funcpred_ai.tsv\n' "$out" "$out"
