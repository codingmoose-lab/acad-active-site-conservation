from __future__ import annotations

import json
from pathlib import Path

EXPECTED = {
    "sequence_count": 30,
    "alignment_length": 423,
    "primary_column_count": 383,
    "focus_pocket_columns": [118, 123, 396],
    "known_catalytic_correspondence_columns": [275, 397],
}

EXPECTED_GROUP_COUNTS = {
    "SCAD": 6,
    "MCAD": 11,
    "LCAD": 5,
    "IVD": 8,
}

EXPECTED_CLASS_COUNTS = {
    "acyl": 10,
    "coa": 24,
    "fad": 24,
    "other": 325,
}

EXPECTED_MSA396_RESIDUES = {
    "SCAD": "Y",
    "MCAD": "Y",
    "LCAD": "Y",
    "IVD": "G",
}

EXPECTED_MSA396_DISTANCES = {
    "SCAD": 3.052,
    "MCAD": 3.084,
    "LCAD": 3.495,
    "IVD": 4.307,
}

EXPECTED_FIGURES = (
    Path("results/figures/sequence_structure_summary.pdf"),
    Path(
        "results/figures/acyl_coa_comparison/manuscript/homologous_substrate_contact_comparison.pdf"
    ),
)

EXPECTED_EVIDENCE_FILES = (
    Path("results/sequence_structure_evidence/position_evidence.csv"),
    Path("results/sequence_structure_evidence/threshold_sensitivity.csv"),
    Path("results/sequence_structure_evidence/claim_evidence.json"),
)


def main() -> None:
    key_path = Path("results/summary/key_results.json")
    claim_path = Path("results/sequence_structure_evidence/claim_evidence.json")

    assert key_path.is_file(), key_path
    assert claim_path.is_file(), claim_path

    key = json.loads(key_path.read_text(encoding="utf-8"))

    for field, expected_value in EXPECTED.items():
        observed_value = key[field]
        assert observed_value == expected_value, (
            field,
            observed_value,
            expected_value,
        )

    assert key["group_sequence_counts"] == EXPECTED_GROUP_COUNTS
    assert key["residue_class_counts"] == EXPECTED_CLASS_COUNTS

    claim = json.loads(claim_path.read_text(encoding="utf-8"))

    assert claim["focus_positions"] == [118, 123, 396]
    assert claim["primary_contact_threshold_angstrom"] == 4.0
    assert claim["sensitivity_thresholds_angstrom"] == [
        3.5,
        4.0,
        4.5,
        5.0,
    ]
    assert claim["msa396_residues"] == EXPECTED_MSA396_RESIDUES
    assert claim["msa396_distances_angstrom"] == EXPECTED_MSA396_DISTANCES
    assert claim["msa396_primary_contacts"] == {
        "SCAD": True,
        "MCAD": True,
        "LCAD": True,
        "IVD": False,
    }
    assert claim["msa396_4p5A_contacts"] == {
        "SCAD": True,
        "MCAD": True,
        "LCAD": True,
        "IVD": True,
    }

    for evidence_path in EXPECTED_EVIDENCE_FILES:
        assert evidence_path.is_file(), evidence_path
        assert evidence_path.stat().st_size > 0, evidence_path

    for figure_path in EXPECTED_FIGURES:
        assert figure_path.is_file(), figure_path
        assert figure_path.stat().st_size > 10_000, figure_path

    print("sequence_count=30")
    print("alignment_length=423")
    print("primary_column_count=383")
    print("group_counts=SCAD:6,MCAD:11,LCAD:5,IVD:8")
    print("residue_class_counts=acyl:10,coa:24,fad:24,other:325")
    print("focus_positions=118,123,396")
    print("known_catalytic_correspondence_columns=275,397")
    print("msa396_residues=SCAD:Y,MCAD:Y,LCAD:Y,IVD:G")
    print("msa396_distances_angstrom=SCAD:3.052,MCAD:3.084,LCAD:3.495,IVD:4.307")
    print("msa396_primary_4A_support=3/4")
    print("msa396_4p5A_support=4/4")
    print("evidence_file_count=3")
    print("figure_count=2")
    print("SOURCE_EVIDENCE_AUDIT=PASS")


if __name__ == "__main__":
    main()
