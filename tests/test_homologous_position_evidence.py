import csv
import json
from pathlib import Path

from acad_active_site_conservation.homologous_position_evidence import (
    prepare_homologous_position_evidence,
)


def test_live_evidence_matches_prespecified_results(tmp_path):
    out = prepare_homologous_position_evidence(
        pocket_path=Path("results/summary/acyl_pocket_positions.csv"),
        group_summary_path=Path("results/summary/group_summary.csv"),
        output_dir=tmp_path,
    )
    claim = json.loads(out["claim_evidence"].read_text())
    assert claim["focus_positions"] == [118, 123, 396]
    assert claim["msa396_residues"] == {"SCAD": "Y", "MCAD": "Y", "LCAD": "Y", "IVD": "G"}
    assert claim["msa396_distances_angstrom"] == {
        "SCAD": 3.052,
        "MCAD": 3.084,
        "LCAD": 3.495,
        "IVD": 4.307,
    }
    assert claim["msa396_primary_contacts"] == {
        "SCAD": True,
        "MCAD": True,
        "LCAD": True,
        "IVD": False,
    }
    assert all(claim["msa396_4p5A_contacts"].values())
    with out["threshold_sensitivity"].open() as h:
        rows = {int(r["alignment_column"]): r for r in csv.DictReader(h)}
    assert (
        rows[118]["support_4.0A"] == "3"
        and rows[123]["support_4.0A"] == "3"
        and rows[396]["support_4.0A"] == "3"
    )
    assert rows[396]["support_4.5A"] == "4"
