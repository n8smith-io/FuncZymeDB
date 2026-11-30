#!/usr/bin/env python3
"""Contract tests for FuncPred-AI training and prediction."""

from __future__ import annotations

import sys
from pathlib import Path

import numpy as np


REPO_ROOT = Path(__file__).resolve().parents[2]
ML_DIR = REPO_ROOT / "code" / "machine_learning"
if str(ML_DIR) not in sys.path:
    sys.path.insert(0, str(ML_DIR))

from predict_with_funcpred_ai import predict  # noqa: E402
from train_funcpred_ai_models import fit_models  # noqa: E402
from workflow_utils import load_embeddings, save_embeddings  # noqa: E402


def test_embedding_archive_round_trip(tmp_path):
    path = tmp_path / "embeddings.npz"
    expected = np.arange(12, dtype=np.float32).reshape(3, 4)
    save_embeddings(path, ["a", "b", "c"], expected, "test_model")

    ids, observed, model = load_embeddings(path)

    assert ids == ["a", "b", "c"]
    np.testing.assert_array_equal(observed, expected)
    assert model == "test_model"


def test_group_aware_training_produces_deployable_predictions():
    ids = [f"seq_{index}" for index in range(12)]
    values = np.asarray([index % 2 for index in range(12)], dtype=int)
    matrix = np.column_stack((values, 1 - values, np.arange(12), np.ones(12))).astype(float)
    tasks = {("activity", "label_a"): dict(zip(ids, values))}
    groups = {sequence_id: f"group_{index}" for index, sequence_id in enumerate(ids)}

    models, metrics, out_of_fold = fit_models(ids, matrix, tasks, groups, folds=3, seed=7)
    bundle = {
        "models": models,
        "feature_count": matrix.shape[1],
        "embedding_model": "test_model",
        "threshold": 0.5,
    }
    rows = predict(bundle, ids, matrix)

    assert len(metrics) == 1
    assert metrics[0]["n_splits"] == 3
    assert len(out_of_fold) == len(ids)
    assert len(rows) == len(ids)
    assert {row["task"] for row in rows} == {"activity"}


def test_union_uses_unlabeled_bridges_and_preserves_curated_groups(tmp_path):
    from evaluation_groups import union_groups
    import json
    import pytest

    ids = ["a", "bridge", "b", "c", "other"]
    clusters = tmp_path / "clusters.tsv"
    clusters.write_text("a\ta\na\tbridge\nb\tb\nc\tc\nother\tother\n")
    orthology = tmp_path / "og.json"
    orthology.write_text(json.dumps({"member_to_orthogroup": {"bridge": "OG", "b": "OG"}}))
    groups = union_groups(ids, {"b": "curated", "c": "curated"}, clusters, orthology)
    assert groups["a"] == groups["b"] == groups["c"] == groups["bridge"]
    assert groups["other"] != groups["a"]
    with pytest.raises(ValueError, match="absent from clusters"):
        union_groups(ids + ["unknown"], {}, clusters, orthology)


def test_deployment_uses_matched_oof_decisions_and_reports_sparse_labels():
    from scipy.special import expit
    from train_funcpred_ai_models import numeric_models, platt_map

    ids = [f"s{i}" for i in range(12)]
    y = np.arange(12) % 2
    x = np.column_stack((y * 500, np.arange(12), np.ones(12)))
    groups = {sid: str(i // 2) for i, sid in enumerate(ids)}
    tasks = {("substrate", "observed"): dict(zip(ids, y)),
             ("substrate", "rare"): {ids[0]: 1, ids[3]: 0, ids[6]: 0}}
    models, metrics, oof = fit_models(ids, x, tasks, groups, folds=2, seed=42,
                                      leave_one_group_out=True)
    assert [m["status"] for m in metrics] == ["deployed", "insufficient_training_classes"]
    decisions = np.asarray([r["decision_score"] for r in oof])
    node, = numeric_models(models, metrics, x)
    np.testing.assert_allclose([node["platt_slope"], node["platt_intercept"]], platt_map(decisions, y))
    fold = np.array([r["fold"] for r in oof])
    assert len(set(fold)) == 6
    for group in set(fold):
        test = fold == group
        slope, intercept = platt_map(decisions[~test], y[~test])
        actual = np.array([r["cross_fitted_score"] for r in oof])
        np.testing.assert_allclose(actual[test], expit(slope * decisions[test] + intercept))
    bundle = {"schema_version": 2, "feature_count": 3, "nodes": [node]}
    rows = predict(bundle, ids, x)
    expected = models["substrate", "observed"].decision_function(x)
    np.testing.assert_allclose([float(row["score"]) for row in rows],
                               expit(node["platt_slope"] * expected + node["platt_intercept"]))
    assert all(row["predicted"] == "" for row in rows)
    assert [row["predicted"] for row in predict(bundle, ids, x, threshold=0.5)] == y.tolist()


def test_predictor_rejects_same_width_different_layer(tmp_path):
    import json
    import subprocess

    path = tmp_path / "query.npz"
    save_embeddings(path, ["s"], np.ones((1, 4)), "esmc_600m:layer=31")
    bundle = tmp_path / "weights.json"
    bundle.write_text(json.dumps({"schema_version": 2, "feature_count": 4, "nodes": [],
                                  "embedding_model": "esmc_600m:layer=33"}))
    result = subprocess.run([sys.executable, str(ML_DIR / "predict_with_funcpred_ai.py"),
                             "--embeddings", str(path), "--models", str(bundle),
                             "--output", str(tmp_path / "out.tsv")], capture_output=True, text=True)
    assert result.returncode and "does not match" in result.stderr


def test_group_bootstrap_draws_whole_groups():
    from train_funcpred_ai_models import group_intervals

    # Each group contains just one class. Every two-class draw from two groups
    # contains both groups exactly once and therefore has the same ranking.
    result = group_intervals(np.array([0, 2, 1, 3]), np.array([0, 0, 1, 1]),
                             ["a", "a", "b", "b"], 40, 42)
    assert 0 < result["valid_two_class_draws"] < 40
    assert result["roc_auc"] == [0.75, 0.75]
