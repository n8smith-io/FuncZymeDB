#!/usr/bin/env python3
"""Small contract tests for the family-neutral FuncPred-OG workflow."""

from __future__ import annotations

import sys
from pathlib import Path


REPO_ROOT = Path(__file__).resolve().parents[2]
ORTHOLOGY_DIR = REPO_ROOT / "code" / "orthology"
if str(ORTHOLOGY_DIR) not in sys.path:
    sys.path.insert(0, str(ORTHOLOGY_DIR))

from build_orthology_database import build_index, load_orthogroups  # noqa: E402
from predict_with_funcpred_og import transfer_predictions  # noqa: E402


def test_orthofinder_table_is_indexed_and_characterized_members_are_marked(tmp_path):
    table = tmp_path / "Orthogroups.tsv"
    table.write_text(
        "Orthogroup\tspecies_a\tspecies_b\n"
        "OG0001\tseq_a1, seq_a2\tseq_b1\n"
        "OG0002\tseq_a3\tseq_b2\n",
        encoding="utf-8",
    )

    groups = load_orthogroups(table)
    index = build_index(groups, {"seq_a1", "seq_b2", "absent"})

    assert index["member_to_orthogroup"]["seq_b1"] == "OG0001"
    assert index["orthogroups"]["OG0001"]["characterized_members"] == ["seq_a1"]
    assert index["orthogroups"]["OG0002"]["characterized_members"] == ["seq_b2"]


def test_funcpred_og_reports_support_and_abstention():
    orthology = {
        "member_to_orthogroup": {"ref_a": "OG1", "ref_b": "OG1", "ref_c": "OG2"},
        "orthogroups": {
            "OG1": {"characterized_members": ["ref_a", "ref_b"]},
            "OG2": {"characterized_members": []},
        },
    }
    labels = {
        "ref_a": {("substrate", "class_x"): 1},
        "ref_b": {("substrate", "class_x"): 0},
    }
    hits = {
        "query_1": {"target": "ref_a", "percent_identity": "72", "bits": "100"},
        "query_2": {"target": "ref_c", "percent_identity": "51", "bits": "90"},
    }

    rows = transfer_predictions(hits, orthology, labels, min_support=0.5)

    assert rows[0]["score"] == "0.5"
    assert rows[0]["predicted"] == 1
    assert rows[0]["n_evidence"] == 2
    assert rows[1]["status"] == "no_characterized_labels_in_orthogroup"


def test_reference_placement_preserves_aliases_and_abstains_on_unassigned_best(tmp_path):
    import json
    import subprocess

    database = tmp_path / "db.json"
    database.write_text(json.dumps({"enzymes": {"e1": {"fasta_id": "s"}, "e2": {"fasta_id": "s"},
                                                "u": {}, "v": {}, "ref": {}}}))
    table = tmp_path / "og.tsv"
    table.write_text("Orthogroup\tA\nG\tref\n")
    fasta = tmp_path / "seq.fa"
    fasta.write_text(">s\nM\n>u\nM\n>v\nM\n>ref\nM\n")
    search = tmp_path / "hits"
    search.write_text("s\tref\t90\t10\t0.01\t20\nu\tref\t80\t10\t0.01\t15\n"
                      "u\tunassigned\t90\t10\t0.001\t15\n")
    index = tmp_path / "index.json"
    annotated = tmp_path / "annotated.json"
    subprocess.run([sys.executable, str(ORTHOLOGY_DIR / "build_orthology_database.py"),
                    "--database", str(database), "--orthogroups", str(table), "--person", "test",
                    "--characterized-fasta", str(fasta), "--search-results", str(search),
                    "--output", str(index), "--annotated-database", str(annotated)], check=True)
    result = json.loads(index.read_text())
    assert result["orthogroups"]["G"]["characterized_members"] == ["ref", "s"]
    assert result["placements"]["u"]["status"] == "best_hit_unassigned"
    assert result["placements"]["v"]["status"] == "no_reference_hit"
    records = json.loads(annotated.read_text())["enzymes"]
    assert records["e1"]["orthology_data"] == records["e2"]["orthology_data"] == {"orthogroup": "G"}
    rows = transfer_predictions({"s": {"target": "ref", "percent_identity": "99"}}, result,
                                {"s": {("test", "x"): 1}}, min_support=0.5)
    assert rows[0]["status"] == "no_characterized_labels_in_orthogroup"


def test_characterized_neighbors_distinguish_shared_group_and_exclude_self(tmp_path):
    import csv
    from predict_with_funcpred_og import write_neighbors

    search = tmp_path / "hits"
    search.write_text("q\tq\t100\t10\t0\t100\nq\toutside\t90\t10\t0\t40\n"
                      "q\tinside\t80\t10\t0\t30\nq\tweak\t50\t10\t0\t25\n"
                      "u\toutside\t60\t10\t0\t20\n")
    out = tmp_path / "out"
    write_neighbors(out, search, ["q", "u", "missing"], {"q": {"target": "ref"}},
                    {"ref": "G", "inside": "G"}, {k: {} for k in ("q", "inside", "outside", "weak")})
    with out.open() as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))
    assert [(row["characterized_hit"], row["status"]) for row in rows] == [
        ("outside", "unrestricted_neighbor"), ("inside", "same_orthogroup"),
        ("outside", "unrestricted_neighbor"), ("", "no_characterized_hit")]
