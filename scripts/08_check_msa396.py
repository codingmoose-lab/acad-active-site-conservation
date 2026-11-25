import json
from collections import Counter
from pathlib import Path

from Bio import AlignIO

alignment = AlignIO.read("results/alignment/primary_aligned.fasta", "fasta")
meta = json.loads(Path("data/processed/primary_sequences.json").read_text(encoding="utf-8"))
meta_by_id = {row["sequence_id"]: row for row in meta["records"]}
expected = {"SCAD": {"Y": 6}, "MCAD": {"Y": 11}, "LCAD": {"Y": 5}, "IVD": {"G": 8}}
observed = {}
for group in expected:
    residues = [
        str(record.seq[395]).upper()
        for record in alignment
        if meta_by_id[record.id]["group_id"] == group
    ]
    observed[group] = dict(Counter(residues))
print("===== INDEPENDENT MSA-396 CHECK =====")
for group in expected:
    print(f"{group}: {observed[group]}")
if observed != expected:
    raise SystemExit(f"MSA 396 mismatch: expected={expected} observed={observed}")
print("valid=true")
