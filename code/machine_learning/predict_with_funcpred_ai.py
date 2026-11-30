#!/usr/bin/env python3
"""Apply a trained FuncPred-AI model bundle to a compatible embedding archive."""

from __future__ import annotations

import argparse
import csv
import json
from pathlib import Path
from tempfile import TemporaryDirectory

import joblib
import numpy as np
from scipy.special import expit

from workflow_utils import load_embeddings


def prediction_rows(bundle: dict, ids: list[str], matrix, threshold: float | None = None):
    """Yield one label at a time when scoring a large query FASTA."""
    if matrix.shape[1] != bundle["feature_count"]:
        raise ValueError("Embedding feature count does not match the model bundle.")
    if bundle.get("schema_version", 1) == 2:
        for node in bundle["nodes"]:
            decision = matrix @ np.asarray(node["weights"]) + node["bias"]
            scores = expit(node["platt_slope"] * decision + node["platt_intercept"])
            for sid, raw, score in zip(ids, expit(decision), scores):
                yield {
                    "sequence_id": sid, "task": node["task"], "label": node["label"],
                    "raw_score": f"{raw:.10g}", "score": f"{score:.10g}",
                    "threshold": "" if threshold is None else threshold,
                    "predicted": "" if threshold is None else int(score >= threshold),
                }
        return
    if bundle.get("schema_version", 1) != 1:
        raise ValueError("Unsupported model bundle version.")
    if threshold is None:
        threshold = float(bundle.get("threshold", 0.5))
    for (task, label), model in sorted(bundle["models"].items()):
        scores = model.predict_proba(matrix)[:, 1]
        yield from (
            {"sequence_id": sequence_id, "task": task, "label": label,
             "score": f"{score:.10g}", "threshold": threshold,
             "predicted": int(score >= threshold)}
            for sequence_id, score in zip(ids, scores)
        )


def predict(bundle: dict, ids: list[str], matrix, threshold: float | None = None) -> list[dict]:
    return list(prediction_rows(bundle, ids, matrix, threshold))


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description="Run FuncPred-AI predictions.")
    parser.add_argument("--embeddings", type=Path, required=True)
    parser.add_argument("--models", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--threshold", type=float, help="Optional calibrated score cutoff for calls.")
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    ids, matrix, embedding_model = load_embeddings(args.embeddings)
    if args.threshold is not None and not 0 <= args.threshold <= 1:
        raise SystemExit("--threshold must be between 0 and 1.")
    bundle = (json.loads(args.models.read_text()) if args.models.suffix == ".json"
              else joblib.load(args.models))
    if embedding_model != bundle["embedding_model"]:
        raise SystemExit(
            f"Embedding model {embedding_model!r} does not match bundle "
            f"{bundle['embedding_model']!r}."
        )
    args.output.parent.mkdir(parents=True, exist_ok=True)
    fields = ["sequence_id", "task", "label", "score", "threshold", "predicted"]
    if bundle.get("schema_version") == 2:
        fields.append("raw_score")
    with TemporaryDirectory(dir=args.output.parent) as tmp:
        output = Path(tmp) / "predictions.tsv"
        with output.open("w", newline="", encoding="utf-8") as handle:
            writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t")
            writer.writeheader()
            writer.writerows(prediction_rows(bundle, ids, matrix, args.threshold))
        output.replace(args.output)


if __name__ == "__main__":
    main()
