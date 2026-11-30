#!/usr/bin/env python3
"""Build a family-neutral orthogroup index from an OrthoFinder table."""

from __future__ import annotations

import argparse
import csv
import json
from datetime import datetime, timezone
from pathlib import Path

from placement import best_hits, fasta_ids, placement_status, run_mmseqs


def load_orthogroups(path: Path) -> dict[str, list[str]]:
    """Return ``orthogroup -> members`` from OrthoFinder's Orthogroups.tsv."""
    groups: dict[str, list[str]] = {}
    with path.open(newline="", encoding="utf-8") as handle:
        reader = csv.reader(handle, delimiter="\t")
        header = next(reader, None)
        if not header or header[0] != "Orthogroup":
            raise ValueError("The first Orthogroups.tsv column must be 'Orthogroup'.")
        for row_number, row in enumerate(reader, start=2):
            if not row or not row[0].strip():
                continue
            group = row[0].strip()
            if group in groups:
                raise ValueError(f"Duplicate orthogroup {group!r} on row {row_number}.")
            members: list[str] = []
            for cell in row[1:]:
                members.extend(item.strip() for item in cell.split(",") if item.strip())
            groups[group] = sorted(set(members))
    return groups


def sequence_id(enzyme_id: str, record: dict) -> str:
    fasta_id = record.get("fasta_id")
    return fasta_id if fasta_id and fasta_id != "NA" else enzyme_id


def eligible(record: dict) -> bool:
    return record.get("family_membership", {}).get("call", "accepted") == "accepted"


def load_characterized_ids(database_path: Path) -> set[str]:
    database = json.loads(database_path.read_text())
    return {sequence_id(eid, record) for eid, record in database["enzymes"].items()
            if eligible(record)}


def build_index(groups: dict[str, list[str]], characterized: set[str]) -> dict:
    member_to_group: dict[str, str] = {}
    records: dict[str, dict] = {}
    for group, members in sorted(groups.items()):
        for member in members:
            previous = member_to_group.setdefault(member, group)
            if previous != group:
                raise ValueError(
                    f"Sequence {member!r} occurs in both {previous!r} and {group!r}."
                )
        records[group] = {
            "members": list(members),
            "characterized_members": sorted(characterized.intersection(members)),
        }
    return {"orthogroups": records, "member_to_orthogroup": member_to_group}


def annotate_database(database_path: Path, output_path: Path, mapping: dict[str, str]) -> None:
    with database_path.open(encoding="utf-8") as handle:
        database = json.load(handle)
    for enzyme_id, record in database.get("enzymes", {}).items():
        record.setdefault("orthology_data", {})["orthogroup"] = (
            mapping.get(sequence_id(enzyme_id, record)) if eligible(record) else None
        )
    output_path.parent.mkdir(parents=True, exist_ok=True)
    with output_path.open("w", encoding="utf-8") as handle:
        json.dump(database, handle, indent=2)


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Index OrthoFinder orthogroups and mark characterized members."
    )
    parser.add_argument("--orthogroups", type=Path, required=True,
                        help="OrthoFinder Orthogroups.tsv file.")
    parser.add_argument("--database", type=Path, required=True,
                        help="FuncZymeDB JSON containing characterized enzymes.")
    parser.add_argument("--output", type=Path, required=True,
                        help="Output orthology JSON.")
    parser.add_argument("--annotated-database", type=Path,
                        help="Optional copy of the database annotated with orthogroups.")
    parser.add_argument("--characterized-fasta", type=Path,
                        help="Place these characterized proteins into the reference groups.")
    search = parser.add_mutually_exclusive_group()
    search.add_argument("--reference-fasta", type=Path)
    search.add_argument("--search-results", type=Path, help="Reuse a six-column MMseqs2 TSV.")
    parser.add_argument("--threads", type=int, default=8)
    parser.add_argument("--coverage", type=float, default=0.8)
    parser.add_argument("--person", required=True,
                        help="Name or initials of the person running the build.")
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    groups = load_orthogroups(args.orthogroups)
    characterized = load_characterized_ids(args.database)
    if bool(args.characterized_fasta) != bool(args.reference_fasta or args.search_results):
        raise SystemExit("Placement requires --characterized-fasta and --reference-fasta or --search-results.")
    if args.characterized_fasta:
        queries = set(fasta_ids(args.characterized_fasta))
        unknown = queries - characterized
        if unknown:
            raise ValueError(f"Characterized FASTA IDs missing from eligible database: {sorted(unknown)[:5]}")
        characterized = queries
    result = build_index(groups, characterized)
    if args.characterized_fasta:
        search_path = args.search_results
        if search_path is None:
            args.output.parent.mkdir(parents=True, exist_ok=True)
            search_path = args.output.with_suffix(".mmseqs.tsv")
            run_mmseqs(args.characterized_fasta, args.reference_fasta, search_path, args.threads,
                       args.coverage)
        hits = best_hits(search_path)
        reference = result["member_to_orthogroup"].copy()
        placements = {}
        for query in sorted(characterized):
            if query in reference:
                placements[query] = {"status": "reference_member", "orthogroup": reference[query]}
                continue
            hit = hits.get(query)
            group = reference.get(hit["target"]) if hit else None
            placements[query] = {**(hit or {}), "status": placement_status(hit, reference),
                                 "orthogroup": group}
            if group is not None:
                result["member_to_orthogroup"][query] = group
                record = result["orthogroups"][group]
                record["members"].append(query)
                record["characterized_members"].append(query)
        result["placements"] = placements
    result["log"] = {
        "build_orthology_database": {
            "time": datetime.now(timezone.utc).isoformat(),
            "person": args.person,
            "orthogroups": str(args.orthogroups),
            "database": str(args.database),
            "characterized_fasta": str(args.characterized_fasta) if args.characterized_fasta else None,
            "reference_fasta": str(args.reference_fasta) if args.reference_fasta else None,
            "search_results": str(search_path) if args.characterized_fasta else None,
            "search_coverage": args.coverage if args.reference_fasta else None,
            "n_orthogroups": len(groups),
            "n_members": len(result["member_to_orthogroup"]),
            "n_characterized_members": sum(
                len(group["characterized_members"])
                for group in result["orthogroups"].values()
            ),
        }
    }
    args.output.parent.mkdir(parents=True, exist_ok=True)
    with args.output.open("w", encoding="utf-8") as handle:
        json.dump(result, handle, indent=2)
    if args.annotated_database:
        annotate_database(
            args.database,
            args.annotated_database,
            {sid: group for sid, group in result["member_to_orthogroup"].items()
             if sid in characterized},
        )


if __name__ == "__main__":
    main()
