import json
from pathlib import Path

import pytest

from acad_active_site_conservation.availability_audit import (
    compact_lines,
    load_candidates,
    summarize_entry,
)


def test_repository_candidate_config_loads():
    root = Path(__file__).resolve().parents[1]
    config = load_candidates(root / "config" / "candidates.json")
    assert config["protein_family"] == "acyl-CoA dehydrogenase"
    assert [group["id"] for group in config["candidate_groups"]] == [
        "SCAD",
        "MCAD",
        "LCAD",
        "VLCAD",
        "IVD",
        "SBCAD",
    ]


def test_load_candidates_rejects_other_protein_family(tmp_path):
    path = tmp_path / "candidates.json"
    path.write_text(
        json.dumps(
            {
                "schema_version": 1,
                "protein_family": "other family",
                "candidate_groups": [{"id": "X"}],
            }
        ),
        encoding="utf-8",
    )
    with pytest.raises(ValueError, match="Unexpected protein family"):
        load_candidates(path)


def test_summarize_entry_counts_annotations_and_pdb():
    payload = {
        "primaryAccession": "P00001",
        "entryType": "UniProtKB reviewed (Swiss-Prot)",
        "sequence": {"length": 400},
        "comments": [
            {"commentType": "CATALYTIC ACTIVITY"},
            {"commentType": "COFACTOR"},
            {"commentType": "BIOPHYSICOCHEMICAL PROPERTIES"},
        ],
        "features": [{"type": "Binding site"}, {"type": "Active site"}, {"type": "Helix"}],
        "references": [{}, {}],
        "uniProtKBCrossReferences": [
            {"database": "PDB", "id": "1ABC"},
            {"database": "PDB", "id": "2XYZ"},
            {"database": "PDB", "id": "1ABC"},
            {"database": "InterPro", "id": "IPR000000"},
        ],
    }
    out = summarize_entry(payload)
    assert out["accession"] == "P00001"
    assert out["pdb_ids"] == ["1ABC", "2XYZ"]
    assert out["pdb_count"] == 2
    assert out["reference_count"] == 2
    assert out["binding_or_active_feature_count"] == 2


def test_compact_lines_is_small():
    result = {
        "candidate_groups": [
            {
                "group_id": "SCAD",
                "reviewed_query_count": 4,
                "seed_entries": [{"pdb_count": 3, "reference_count": 2}],
            }
        ]
    }
    assert compact_lines(result) == [
        "SCAD: reviewed_query_count=4 seed_entries=1 seed_pdb_links=3 seed_references=2"
    ]
