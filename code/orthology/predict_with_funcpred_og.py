#!/usr/bin/env python3
"""Transfer substrate labels from characterized members of an orthogroup."""

from __future__ import annotations

import argparse
import csv
import json
from collections import defaultdict
from pathlib import Path


from placement import best_hits, fasta_ids, placement_status, read_hits, run_mmseqs


def load_labels(path: Path) -> dict[str, dict[tuple[str, str], int]]:
    labels: dict[str, dict[tuple[str, str], int]] = defaultdict(dict)
    with path.open(newline="", encoding="utf-8") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        required = {"sequence_id", "task", "label", "value"}
        if not reader.fieldnames or not required.issubset(reader.fieldnames):
            raise ValueError(f"Labels must contain columns: {sorted(required)}")
        for row in reader:
            value = int(row["value"])
            if value not in (0, 1):
                raise ValueError("Label values must be 0 or 1.")
            sid = row["sequence_id"].strip()
            key = (row["task"].strip(), row["label"].strip())
            if not sid or not all(key) or key in labels[sid]:
                raise ValueError(f"Missing identifier or duplicate label observation: {sid!r}, {key!r}")
            labels[sid][key] = value
    return labels


def transfer_predictions(
    hits: dict[str, dict[str, str]], orthology: dict, labels: dict, min_support: float,
    query_ids: list[str] | None = None,
) -> list[dict]:
    mapping = orthology["member_to_orthogroup"]
    groups = orthology["orthogroups"]
    rows: list[dict] = []
    for query in sorted(query_ids if query_ids is not None else hits):
        hit = hits.get(query)
        if hit is None:
            rows.append({
                "sequence_id": query, "orthogroup": "", "task": "", "label": "",
                "score": "", "predicted": "", "n_evidence": 0,
                "best_reference": "", "percent_identity": "", "status": "no_reference_hit",
            })
            continue
        group_id = mapping.get(hit["target"])
        members = groups.get(group_id, {}).get("characterized_members", [])
        observations: dict[tuple[str, str], list[int]] = defaultdict(list)
        for member in members:
            if member == query:
                continue
            for key, value in labels.get(member, {}).items():
                observations[key].append(value)
        if not observations:
            rows.append({
                "sequence_id": query, "orthogroup": group_id or "", "task": "",
                "label": "", "score": "", "predicted": "", "n_evidence": 0,
                "best_reference": hit["target"], "percent_identity": hit["percent_identity"],
                "status": ("no_characterized_labels_in_orthogroup" if group_id
                           else placement_status(hit, mapping)),
            })
            continue
        for (task, label), values in sorted(observations.items()):
            score = sum(values) / len(values)
            rows.append({
                "sequence_id": query, "orthogroup": group_id, "task": task,
                "label": label, "score": f"{score:.8g}",
                "predicted": int(score >= min_support), "n_evidence": len(values),
                "best_reference": hit["target"], "percent_identity": hit["percent_identity"],
                "status": "ok",
            })
    return rows


def write_neighbors(path, search_results, queries, best_reference, mapping, labels):
    """Report same-group hits and higher-identity alternatives to characterized proteins."""
    by_query = defaultdict(list)
    for hit in read_hits(search_results):
        if hit["target"] != hit["query"] and hit["target"] in labels:
            by_query[hit["query"]].append(hit)
    with path.open("w", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t")
        writer.writerow(["sequence_id", "orthogroup", "characterized_hit", "hit_orthogroup",
                         "percent_identity", "evalue", "bits", "status"])
        for sid in queries:
            group = mapping.get(best_reference.get(sid, {}).get("target"))
            hits = sorted(by_query[sid], key=lambda h: (-float(h["percent_identity"]),
                          -float(h["bits"]), float(h["evalue"]), h["target"]))
            within = [float(h["percent_identity"]) for h in hits
                      if group and mapping.get(h["target"]) == group]
            if within:
                cutoff = min(within)
                selected = [h for h in hits if mapping.get(h["target"]) == group
                            or float(h["percent_identity"]) > cutoff]
            else:
                selected = hits[:1]
            if not selected:
                writer.writerow([sid, group, "", "", "", "", "", "no_characterized_hit"])
            for hit in selected:
                hit_group = mapping.get(hit["target"])
                status = "same_orthogroup" if group and group == hit_group else "unrestricted_neighbor"
                writer.writerow([sid, group, hit["target"], hit_group, hit["percent_identity"],
                                 hit["evalue"], hit["bits"], status])


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Run FuncPred-OG by orthogroup placement and label transfer."
    )
    parser.add_argument("--query-fasta", type=Path, required=True)
    parser.add_argument("--reference-fasta", type=Path,
                        help="Family reference FASTA using IDs indexed in the orthology JSON.")
    parser.add_argument("--orthology", type=Path, required=True)
    parser.add_argument("--labels", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--search-results", type=Path,
                        help="Reuse an MMseqs result TSV instead of running a search.")
    parser.add_argument("--query-membership", type=Path, help="membership.tsv for the full query FASTA.")
    neighbors = parser.add_mutually_exclusive_group()
    neighbors.add_argument("--characterized-fasta", type=Path, help="Also report characterized neighbors.")
    neighbors.add_argument("--characterized-search-results", type=Path, help="Reuse characterized hits TSV.")
    parser.add_argument("--min-support", type=float, default=0.5)
    parser.add_argument("--coverage", type=float, default=0.8, help="Minimum bidirectional coverage for live search.")
    parser.add_argument("--threads", type=int, default=8)
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    if not 0 <= args.min_support <= 1:
        raise SystemExit("--min-support must be between 0 and 1.")
    search_path = args.search_results
    if search_path is None:
        if args.reference_fasta is None:
            raise SystemExit("Supply --reference-fasta or --search-results for reference placement.")
        args.output.parent.mkdir(parents=True, exist_ok=True)
        search_path = args.output.with_suffix(".mmseqs.tsv")
        run_mmseqs(args.query_fasta, args.reference_fasta, search_path, args.threads, args.coverage)
    with args.orthology.open(encoding="utf-8") as handle:
        orthology = json.load(handle)
    hits = best_hits(search_path)
    query_ids = fasta_ids(args.query_fasta)
    labels = load_labels(args.labels)
    rows = transfer_predictions(hits, orthology, labels, args.min_support, query_ids=query_ids)
    args.output.parent.mkdir(parents=True, exist_ok=True)
    fields = [
        "sequence_id", "orthogroup", "task", "label", "score", "predicted",
        "n_evidence", "best_reference", "percent_identity", "status",
    ]
    if args.query_membership:
        with args.query_membership.open(newline="") as handle:
            calls = {row["sequence_id"]: row["call"] for row in csv.DictReader(handle, delimiter="\t")}
        if set(calls) != set(query_ids):
            raise ValueError("Membership table must cover the same IDs as the query FASTA.")
        for row in rows:
            row["family_membership"] = calls[row["sequence_id"]]
        fields.append("family_membership")
    neighbor_hits = args.characterized_search_results
    if args.characterized_fasta:
        neighbor_hits = args.output.with_suffix(".characterized.mmseqs.tsv")
        run_mmseqs(args.query_fasta, args.characterized_fasta, neighbor_hits, args.threads, args.coverage)
    if neighbor_hits is not None:
        write_neighbors(args.output.with_suffix(".neighbors.tsv"), neighbor_hits, query_ids, hits,
                        orthology["member_to_orthogroup"], labels)
    with args.output.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)


if __name__ == "__main__":
    main()
