"""Run the documented offline example and check both prediction tables."""

import csv
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys

import pytest


EXAMPLE = Path(__file__).resolve().parents[2] / "examples" / "tiny"


def read_predictions(path):
    with path.open(newline="") as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))
    expected = {(f"query_{i}", label) for i in range(1, 4) for label in "ABC"}
    by_key = {(row["sequence_id"], row["label"]): row for row in rows}
    assert len(rows) == len(expected)
    assert set(by_key) == expected
    assert all(row["task"] == "substrate" for row in rows)
    return by_key


@pytest.mark.skipif(not shutil.which("mmseqs"), reason="MMseqs2 executable required")
def test_tiny_pipeline(tmp_path):
    out = tmp_path / "example output"
    subprocess.run(["bash", str(EXAMPLE / "run.sh"), str(out)], cwd=tmp_path,
                   env={**os.environ, "PYTHON": sys.executable, "HF_HUB_OFFLINE": "1",
                        "REGENERATE_EMBEDDINGS": "0"}, check=True)

    database = json.loads((out / "funczymedb.json").read_text())
    assert set(database["enzymes"]) == {
        "Eone_Toy1_NA", "Etwo_Toy2_NA", "Eone_Toy3_NA",
        "Etwo_Toy4_NA", "Eone_Toy5_NA", "Etwo_Toy6_NA",
    }
    cache = json.loads((EXAMPLE / "precomputed" / "npclassifier.json").read_text())
    for label, smiles in zip("ABC", ("CCO", "OCC(O)CO", "O=C(O)/C=C/c1ccccc1")):
        compound = database["compounds"][label]
        assert f"compound-{label}" in compound["row_index"]
        assert compound["smiles"] == cache["compounds"][label]["smiles"] == smiles
        assert compound["npclassifier"] == cache["compounds"][label]["npclassifier"]
        assert "class_results" in compound["npclassifier"]
    assert [database["reactions"][f"example-{i}"]["substrates"] for i in range(1, 7)] == [
        ["A"], ["B"], ["B"], ["C"], ["C"], ["A"],
    ]

    bundle = json.loads((out / "models" / "funcpred_ai_models.json").read_text())
    assert (bundle["embedding_model"], bundle["feature_count"]) == ("esmc_600m", 1152)

    og = read_predictions(out / "funcpred_og.tsv")
    ai = read_predictions(out / "funcpred_ai.tsv")
    for i, group_positives in enumerate(("AB", "BC", "CA"), start=1):
        query = f"query_{i}"
        for label in "ABC":
            row = og[query, label]
            assert (row["status"], row["orthogroup"], row["n_evidence"]) == ("ok", f"OG{i}", "2")
            assert float(row["score"]) == (0.5 if label in group_positives else 0.0)
        scores = {label: float(ai[query, label]["score"]) for label in "ABC"}
        assert all(0 <= score <= 1 for score in scores.values())
        expected_score = scores.pop(group_positives[0])
        assert expected_score > max(scores.values())
