#!/usr/bin/env python3
"""Screen a protein FASTA with a single family profile and annotate a database."""

import argparse
import csv
import hashlib
import json
import math
from pathlib import Path
import subprocess
import tempfile

from Bio import SeqIO


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--profile", type=Path, required=True, help="Single HMMER protein profile.")
    parser.add_argument("--fasta", type=Path, required=True)
    parser.add_argument("--output-dir", type=Path, required=True)
    parser.add_argument("--database", type=Path, help="Optionally annotate this FuncZymeDB JSON.")
    parser.add_argument("--output-database", type=Path, help="Path for the annotated database.")
    parser.add_argument("--output-fasta", type=Path, help="Path for the accepted sequences.")
    parser.add_argument("--person", required=True)
    parser.add_argument("--min-score", type=float, help="Sequence bit-score cutoff. Default: profile GA.")
    args = parser.parse_args()

    if args.output_database and not args.database:
        parser.error("--output-database requires --database")
    accepted_fasta = args.output_fasta or args.output_dir / "members.fa"
    annotated_db = args.output_database or args.output_dir / "funczymedb.family.json"
    if args.min_score is not None and not math.isfinite(args.min_score):
        parser.error("--min-score must be finite")
    database = json.loads(args.database.read_text()) if args.database else None
    profile = args.profile.read_bytes()
    if profile.splitlines().count(b"//") != 1:
        parser.error("--profile must contain exactly one HMM")
    records = SeqIO.to_dict(SeqIO.parse(args.fasta, "fasta"))
    if not records:
        parser.error("--fasta contains no proteins")
    threshold = ["--cut_ga"] if args.min_score is None else ["-T", str(args.min_score)]
    with tempfile.TemporaryDirectory() as tmp:
        table = Path(tmp) / "hits.tbl"
        subprocess.run(["hmmsearch", "--noali", *threshold, "--tblout", table,
                        args.profile, args.fasta], stdout=subprocess.DEVNULL, check=True)
        hits = {}
        evidence = table.read_bytes()
        for line in evidence.decode().splitlines():
            if line and not line.startswith("#"):
                fields = line.split()
                hits[fields[0]] = float(fields[5])

    calls = {sid: "accepted" if sid in hits else "rejected" for sid in records}
    out = args.output_dir
    out.mkdir(parents=True, exist_ok=True)
    (out / "hits.tbl").write_bytes(evidence)
    accepted_fasta.parent.mkdir(parents=True, exist_ok=True)
    SeqIO.write((rec for sid, rec in records.items() if sid in hits), accepted_fasta, "fasta")
    with (out / "membership.tsv").open("w", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t")
        writer.writerow(["sequence_id", "call", "bits"])
        writer.writerows((sid, call, hits.get(sid, "")) for sid, call in calls.items())
    with args.fasta.open("rb") as handle:
        fasta_hash = hashlib.file_digest(handle, "sha256").hexdigest()
    manifest = {"profile": str(args.profile), "profile_sha256": hashlib.sha256(profile).hexdigest(),
                "threshold": threshold, "fasta": str(args.fasta), "fasta_sha256": fasta_hash,
                "person": args.person,
                "screened": len(records), "accepted": len(hits)}
    if database is not None:
        manifest["database"] = str(args.database)
        with args.database.open("rb") as handle:
            manifest["database_sha256"] = hashlib.file_digest(handle, "sha256").hexdigest()
        for enzyme_id, record in database["enzymes"].items():
            sequence_id = record.get("fasta_id") or enzyme_id
            if sequence_id == "NA":
                sequence_id = enzyme_id
            record["family_membership"] = {"call": calls.get(sequence_id, "unscreened"),
                                           "sequence_id": sequence_id}
        database.setdefault("log", {})["family_membership"] = manifest
        annotated_db.parent.mkdir(parents=True, exist_ok=True)
        annotated_db.write_text(json.dumps(database, indent=2))
    (out / "manifest.json").write_text(json.dumps(manifest, indent=2))


if __name__ == "__main__":
    main()
