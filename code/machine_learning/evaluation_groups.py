"""Combine curated evaluation groups with MMseqs clusters and reference orthogroups."""

import csv
import json
from pathlib import Path


def union_groups(ids: list[str], curated: dict[str, str], clusters: Path | None,
                 orthology: Path | None) -> dict[str, str]:
    parent = {sid: sid for sid in ids}

    def root(sid):
        while sid != parent[sid]:
            parent[sid] = parent[parent[sid]]
            sid = parent[sid]
        return sid

    def join_partition(partition):
        first = {}
        for sid in ids:
            if sid in partition:
                other = first.setdefault(partition[sid], sid)
                parent[root(sid)] = root(other)

    join_partition(curated)
    if clusters:
        assignments = {}
        with clusters.open(newline="") as handle:
            for rep, member in csv.reader(handle, delimiter="\t"):
                if assignments.setdefault(member, rep) != rep:
                    raise ValueError(f"Conflicting clusters for {member!r}.")
        if missing := parent.keys() - assignments.keys():
            raise ValueError(f"Sequences absent from clusters: {sorted(missing)[:5]}")
        join_partition(assignments)
    if orthology:
        join_partition(json.loads(orthology.read_text())["member_to_orthogroup"])
    return {sid: root(sid) for sid in ids}
