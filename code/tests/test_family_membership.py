"""Exercise HMMER with a temporary profile and a deduplicated database."""

import csv
import json
from pathlib import Path
import shutil
import subprocess
import sys

import pytest
from Bio import SeqIO


@pytest.mark.skipif(not (shutil.which("hmmsearch") and shutil.which("hmmbuild")),
                    reason="HMMER executables required")
def test_profile_screen_covers_missing_sequences_and_zero_hits(tmp_path):
    profile = tmp_path / "family.hmm"
    source = tmp_path / "profile.sto"
    seq = "YMGITPNEQCFDVHRLKSAWTNIFWMQDEGLRSVHAPCKY"
    source.write_text(f"# STOCKHOLM 1.0\n#=GF ID test\n#=GF GA 5 5\nconsensus {seq}\n//\n")
    subprocess.run(["hmmbuild", "--amino", str(profile), str(source)], check=True, capture_output=True)
    fasta = tmp_path / "test.fa"
    fasta.write_text(f">canonical\n{seq}\n>other\n{'P' * len(seq)}\n")
    database = tmp_path / "database.json"
    database.write_text(json.dumps({"enzymes": {"alias1": {"fasta_id": "canonical"},
                                                "alias2": {"fasta_id": "canonical"},
                                                "other": {}, "unsequenced": {}}}))
    script = Path(__file__).resolve().parents[1] / "family_membership" / "screen_family.py"
    for cutoff, expected in [(None, ["canonical"]), (1000, [])]:
        out = tmp_path / str(cutoff)
        options = [] if cutoff is None else ["--min-score", str(cutoff)]
        accepted = out / "members.fa"
        annotated = out / "funczymedb.family.json"
        if cutoff is None:
            accepted = tmp_path / "data/database/example.pfam.fa"
            annotated = tmp_path / "data/database/example.pfam.json"
            options.extend(["--output-fasta", str(accepted), "--output-database", str(annotated)])
        subprocess.run([sys.executable, str(script), "--profile", str(profile), "--fasta", str(fasta),
                        *options, "--database", str(database), "--output-dir",
                        str(out), "--person", "test"], check=True)
        assert [r.id for r in SeqIO.parse(accepted, "fasta")] == expected
        with (out / "membership.tsv").open() as handle:
            calls = {r["sequence_id"]: r["call"] for r in csv.DictReader(handle, delimiter="\t")}
        enzymes = json.loads(annotated.read_text())["enzymes"]
        assert enzymes["alias1"]["family_membership"] == enzymes["alias2"]["family_membership"]
        assert enzymes["alias1"]["family_membership"]["call"] == calls["canonical"]
        assert calls["other"] == "rejected"
        assert enzymes["unsequenced"]["family_membership"]["call"] == "unscreened"
