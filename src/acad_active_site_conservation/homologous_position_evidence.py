from __future__ import annotations

import csv
import json
from pathlib import Path
from typing import Any

GROUPS = ("SCAD", "MCAD", "LCAD", "IVD")
FOCUS = (118, 123, 396)
THRESHOLDS = (3.5, 4.0, 4.5, 5.0)


def _read_csv(path: Path) -> list[dict[str, str]]:
    with path.open(encoding="utf-8", newline="") as handle:
        return list(csv.DictReader(handle))


def _truth(value: str) -> bool:
    return value.strip().lower() == "true"


def prepare_homologous_position_evidence(
    *, pocket_path: Path, group_summary_path: Path, output_dir: Path
) -> dict[str, Any]:
    rows = {int(r["alignment_column"]): r for r in _read_csv(pocket_path)}
    missing = set(FOCUS) - rows.keys()
    if missing:
        raise ValueError(f"Missing focused MSA positions: {sorted(missing)}")
    counts = {r["group_id"]: int(r["sequence_count"]) for r in _read_csv(group_summary_path)}
    if set(GROUPS) - counts.keys():
        raise ValueError("Group summary is incomplete")

    output_dir.mkdir(parents=True, exist_ok=True)
    evidence_rows: list[dict[str, Any]] = []
    sensitivity_rows: list[dict[str, Any]] = []
    for column in FOCUS:
        source = rows[column]
        threshold_counts = {threshold: 0 for threshold in THRESHOLDS}
        for group in GROUPS:
            prefix = group.lower()
            frequency = float(source[f"{prefix}_dominant_frequency"])
            record: dict[str, Any] = {
                "alignment_column": column,
                "group": group,
                "sequence_count": counts[group],
                "dominant_residue": source[f"{prefix}_dominant_residue"],
                "dominant_frequency": frequency,
                "dominant_count": round(frequency * counts[group]),
                "representative_uniprot_position": int(
                    source[f"{prefix}_representative_uniprot_position"]
                ),
                "min_acyl_distance_angstrom": float(source[f"{prefix}_min_acyl_distance_angstrom"]),
            }
            for threshold, suffix in ((3.5, "3p5A"), (4.0, "4p0A"), (4.5, "4p5A"), (5.0, "5p0A")):
                value = _truth(source[f"{prefix}_acyl_contact_{suffix}"])
                record[f"contact_{threshold:.1f}A"] = value
                threshold_counts[threshold] += int(value)
            evidence_rows.append(record)
        sensitivity_rows.append(
            {
                "alignment_column": column,
                **{f"support_{t:.1f}A": threshold_counts[t] for t in THRESHOLDS},
            }
        )

    evidence_path = output_dir / "position_evidence.csv"
    with evidence_path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(evidence_rows[0]))
        writer.writeheader()
        writer.writerows(evidence_rows)
    sensitivity_path = output_dir / "threshold_sensitivity.csv"
    with sensitivity_path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(sensitivity_rows[0]))
        writer.writeheader()
        writer.writerows(sensitivity_rows)

    msa396 = [r for r in evidence_rows if r["alignment_column"] == 396]
    claim = {
        "schema_version": 1,
        "source": str(pocket_path),
        "focus_positions": list(FOCUS),
        "primary_contact_threshold_angstrom": 4.0,
        "sensitivity_thresholds_angstrom": list(THRESHOLDS),
        "msa396_residues": {r["group"]: r["dominant_residue"] for r in msa396},
        "msa396_distances_angstrom": {r["group"]: r["min_acyl_distance_angstrom"] for r in msa396},
        "msa396_primary_contacts": {r["group"]: r["contact_4.0A"] for r in msa396},
        "msa396_4p5A_contacts": {r["group"]: r["contact_4.5A"] for r in msa396},
        "interpretation": "Descriptive sequence/geometry synthesis; not a causal substitution test.",
    }
    claim_path = output_dir / "claim_evidence.json"
    claim_path.write_text(json.dumps(claim, indent=2) + "\n", encoding="utf-8")
    return {
        "position_evidence": evidence_path,
        "threshold_sensitivity": sensitivity_path,
        "claim_evidence": claim_path,
    }
