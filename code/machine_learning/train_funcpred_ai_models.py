#!/usr/bin/env python3
"""Train one reproducible binary classifier per family-defined substrate label."""

from __future__ import annotations

import argparse
import csv
import json
import platform
from datetime import datetime, timezone
from pathlib import Path

import joblib
import numpy as np
import sklearn
from scipy.special import expit
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import average_precision_score, roc_auc_score
from sklearn.model_selection import GroupKFold, LeaveOneGroupOut
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler

from evaluation_groups import union_groups
from workflow_utils import load_embeddings, load_labels, sha256


def platt_map(scores, values):
    """Fit the unpenalized sigmoid on Platt's count-smoothed binary targets."""
    positive = int(values.sum())
    negative = len(values) - positive
    targets = np.where(values == 1, (positive + 1) / (positive + 2), 1 / (negative + 2))
    weights = np.column_stack((1 - targets, targets)).ravel()
    fit = LogisticRegression(penalty=None, solver="lbfgs", tol=1e-10, max_iter=1000)
    fit.fit(np.repeat(scores, 2)[:, None], np.tile([0, 1], len(scores)), sample_weight=weights)
    return float(fit.coef_[0, 0]), float(fit.intercept_[0])


def group_intervals(decisions, y, groups, replicates, seed):
    """Percentile intervals for pooled ranking metrics, resampling whole groups."""
    unique, group_index = np.unique(groups, return_inverse=True)
    rng = np.random.default_rng(seed)
    samples = []
    for _ in range(replicates):
        draws = rng.integers(len(unique), size=len(unique))
        weights = np.bincount(draws, minlength=len(unique))[group_index]
        if not weights[y == 1].any() or not weights[y == 0].any():
            continue
        samples.append((average_precision_score(y, decisions, sample_weight=weights),
                        roc_auc_score(y, decisions, sample_weight=weights)))
    result = {"replicates": replicates, "valid_two_class_draws": len(samples)}
    if samples:
        intervals = np.quantile(samples, [0.025, 0.975], axis=0)
        result.update(average_precision=intervals[:, 0].tolist(), roc_auc=intervals[:, 1].tolist())
    return result


def fit_models(
    sequence_ids: list[str], matrix: np.ndarray, tasks: dict, groups: dict[str, str],
    folds: int, seed: int, c: float = 0.1, leave_one_group_out: bool = False,
    bootstrap_replicates: int = 0,
) -> tuple[dict, list[dict], list[dict]]:
    index = {sid: i for i, sid in enumerate(sequence_ids)}
    observed_ids = {sid for observed in tasks.values() for sid in observed}
    if missing := observed_ids - index.keys():
        raise ValueError(f"Labels lack matching embeddings: {sorted(missing)[:5]}")
    ids = [sid for sid in sequence_ids if sid in observed_ids]
    group_values = [groups[sid] for sid in ids]
    n_groups = len(set(group_values))
    if n_groups < 2:
        raise ValueError("Training needs observed labels in at least two evaluation groups.")
    splitter = LeaveOneGroupOut() if leave_one_group_out else GroupKFold(min(folds, n_groups))
    fold_of = {}
    for fold, (_, test) in enumerate(splitter.split(ids, groups=group_values)):
        fold_of.update((ids[i], fold) for i in test)

    def estimator():
        return make_pipeline(StandardScaler(), LogisticRegression(
            C=c, solver="lbfgs", max_iter=2000, random_state=seed))

    models, metrics, predictions = {}, [], []
    for key, observed in sorted(tasks.items()):
        ids = [sid for sid in sequence_ids if sid in observed]
        x = np.asarray(matrix[[index[sid] for sid in ids]], dtype=np.float64)
        y = np.asarray([observed[sid] for sid in ids])
        held = np.asarray([fold_of[sid] for sid in ids])
        splits = [(held != i, held == i) for i in np.unique(held)]
        metric = {"task": key[0], "label": key[1], "n_observations": len(y),
                  "n_positive": int(y.sum()), "n_groups": len({groups[sid] for sid in ids}),
                  "n_splits": len(splits)}
        metrics.append(metric)
        if any(len(np.unique(y[train])) < 2 for train, _ in splits):
            metric["status"] = "insufficient_training_classes"
            continue
        decision = np.empty(len(ids))
        for train, test in splits:
            model = estimator().fit(x[train], y[train])
            decision[test] = model.decision_function(x[test])
        calibrated = np.empty(len(ids))
        for train, test in splits:
            slope, intercept = platt_map(decision[train], y[train])
            calibrated[test] = expit(slope * decision[test] + intercept)
        slope, intercept = platt_map(decision, y)
        metric.update(average_precision=float(average_precision_score(y, decision)),
                      roc_auc=float(roc_auc_score(y, decision)),
                      cross_fitted_brier=float(np.mean((calibrated - y)**2)),
                      platt_slope=slope, platt_intercept=intercept)
        if bootstrap_replicates:
            metric["group_bootstrap_95pct"] = group_intervals(
                decision, y, [groups[sid] for sid in ids], bootstrap_replicates, seed)
        if slope > 0:
            models[key] = estimator().fit(x, y)
            metric["status"] = "deployed"
        else:
            metric["status"] = "nonpositive_calibration_slope"
        for i, sid in enumerate(ids):
            predictions.append({"sequence_id": sid, "task": key[0], "label": key[1],
                                "value": int(y[i]), "evaluation_group": groups[sid],
                                "fold": fold_of[sid], "decision_score": decision[i],
                                "out_of_fold_score": expit(decision[i]),
                                "cross_fitted_score": calibrated[i]})
    return models, metrics, predictions


def numeric_models(models, metrics, matrix):
    """Fold each fitted scaler into the LR coefficients and verify score parity."""
    nodes = []
    for metric in metrics:
        key = (metric["task"], metric["label"])
        if key not in models:
            continue
        scaler = models[key].named_steps["standardscaler"]
        clf = models[key].named_steps["logisticregression"]
        weights = clf.coef_[0] / scaler.scale_
        bias = float(clf.intercept_[0] - weights @ scaler.mean_)
        np.testing.assert_allclose(matrix @ weights + bias, models[key].decision_function(matrix),
                                   rtol=1e-5, atol=1e-5)
        nodes.append({"task": key[0], "label": key[1], "weights": weights.tolist(), "bias": bias,
                      "platt_slope": metric["platt_slope"], "platt_intercept": metric["platt_intercept"]})
    return nodes


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description="Train group-aware FuncPred-AI models.")
    parser.add_argument("--embeddings", type=Path, required=True)
    parser.add_argument("--labels", type=Path, required=True)
    parser.add_argument("--output-dir", type=Path, required=True)
    parser.add_argument("--folds", type=int, default=5)
    parser.add_argument("--seed", type=int, default=42)
    parser.add_argument("--leave-one-group-out", action="store_true", help="Hold out each group in turn.")
    parser.add_argument("--clusters", type=Path, help="MMseqs2 representative/member cluster TSV.")
    parser.add_argument("--orthology", type=Path, help="FuncZymeDB orthology index.")
    parser.add_argument("--C", dest="c", type=float, default=0.1, help="LR inverse regularization strength.")
    parser.add_argument("--bootstrap-replicates", type=int, default=0,
                        help="Number of group bootstrap draws for 95%% ranking metric intervals.")
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    if args.folds < 2:
        raise SystemExit("--folds must be at least 2.")
    if args.bootstrap_replicates < 0:
        raise SystemExit("--bootstrap-replicates must be nonnegative.")
    if not np.isfinite(args.c) or args.c <= 0:
        raise SystemExit("--C must be finite and positive.")
    sequence_ids, matrix, embedding_model = load_embeddings(args.embeddings)
    tasks, groups = load_labels(args.labels)
    if args.clusters or args.orthology:
        groups = union_groups(sequence_ids, groups, args.clusters, args.orthology)
    models, metrics, predictions = fit_models(
        sequence_ids, matrix, tasks, groups, args.folds, args.seed, args.c,
        args.leave_one_group_out, args.bootstrap_replicates,
    )
    if not models:
        reasons = ", ".join(f"{m['task']}/{m['label']}: {m['status']}" for m in metrics)
        raise SystemExit(f"No deployable labels ({reasons}).")
    args.output_dir.mkdir(parents=True, exist_ok=True)
    bundle = {
        "schema_version": 2,
        "model_type": "funcpred_ai_binary_logistic",
        "embedding_model": embedding_model,
        "feature_count": matrix.shape[1],
        "nodes": numeric_models(models, metrics, matrix),
    }
    (args.output_dir / "funcpred_ai_models.json").write_text(json.dumps(bundle, allow_nan=False))
    joblib.dump(bundle, args.output_dir / "funcpred_ai_models.joblib")
    with (args.output_dir / "evaluation.json").open("w", encoding="utf-8") as handle:
        json.dump({"metrics": metrics}, handle, indent=2)
    with (args.output_dir / "out_of_fold_predictions.tsv").open(
        "w", newline="", encoding="utf-8"
    ) as handle:
        fields = ["sequence_id", "task", "label", "value", "out_of_fold_score", "evaluation_group",
                  "fold", "decision_score", "cross_fitted_score"]
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t")
        writer.writeheader()
        writer.writerows(predictions)
    manifest = {
        "created_utc": datetime.now(timezone.utc).isoformat(),
        "python": platform.python_version(), "scikit_learn": sklearn.__version__,
        "embedding_model": embedding_model, "folds": args.folds, "seed": args.seed,
        "bootstrap_replicates": args.bootstrap_replicates,
        "C": args.c, "scaling": "StandardScaler", "class_weight": None,
        "split_scheme": "leave_one_group_out" if args.leave_one_group_out else "group_kfold",
        "clusters_sha256": sha256(args.clusters) if args.clusters else None,
        "orthology_sha256": sha256(args.orthology) if args.orthology else None,
        "deployment_sha256": sha256(args.output_dir / "funcpred_ai_models.json"),
        "embedding_sha256": sha256(args.embeddings), "labels_sha256": sha256(args.labels),
    }
    with (args.output_dir / "manifest.json").open("w", encoding="utf-8") as handle:
        json.dump(manifest, handle, indent=2)



if __name__ == "__main__":
    main()
