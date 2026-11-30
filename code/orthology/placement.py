"""MMseqs2 reference placement shared by the index builder and query predictor."""

import csv
import subprocess
import tempfile
from pathlib import Path

from Bio import SeqIO


SEARCH_COLUMNS = ("query", "target", "percent_identity", "alignment_length", "evalue", "bits")


def fasta_ids(path: Path) -> list[str]:
    ids = [record.id for record in SeqIO.parse(path, "fasta")]
    if len(ids) != len(set(ids)):
        raise ValueError(f"Duplicate FASTA identifiers in {path}")
    return ids


def run_mmseqs(query: Path, reference: Path, output: Path, threads: int,
               coverage: float = 0.8) -> None:
    if not 0 <= coverage <= 1:
        raise ValueError("Coverage must be between 0 and 1.")
    with tempfile.TemporaryDirectory(prefix="funczyme-mmseqs-") as temp_dir:
        subprocess.run([
            "mmseqs", "easy-search", str(query), str(reference), str(output), temp_dir,
            "--threads", str(threads), "--format-output", "query,target,pident,alnlen,evalue,bits",
            "-s", "7.5", "--alignment-mode", "3", "--cov-mode", "0", "-c", str(coverage),
            "-e", "0.001", "--max-seqs", "300",
        ], check=True)


def read_hits(path: Path):
    with path.open(newline="", encoding="utf-8") as handle:
        yield from csv.DictReader(handle, fieldnames=SEARCH_COLUMNS, delimiter="\t")


def best_hits(path: Path) -> dict[str, dict[str, str]]:
    hits = {}
    ranks = {}
    for row in read_hits(path):
        rank = (-float(row["bits"]), float(row["evalue"]), row["target"])
        query = row["query"]
        if query not in ranks or rank < ranks[query]:
            hits[query] = row
            ranks[query] = rank
    return hits


def placement_status(hit, mapping):
    if hit is None:
        return "no_reference_hit"
    return "ok" if hit["target"] in mapping else "best_hit_unassigned"
