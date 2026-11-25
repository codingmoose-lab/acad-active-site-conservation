import json
from pathlib import Path

import pytest

from acad_active_site_conservation.group_validation import validate_groups
from acad_active_site_conservation.source_consistency import sha256_file


def _write_sources(tmp_path: Path) -> tuple[Path, Path, Path, Path]:
    functions = tmp_path / "functions.json"
    structures = tmp_path / "structures.json"
    ligands = tmp_path / "ligands.json"
    components = tmp_path / "components.json"
    functions.write_text(
        json.dumps(
            {
                "cross_group_accessions": {},
                "candidate_groups": [
                    {
                        "group_id": "SCAD",
                        "excluded_entry_count": 1,
                        "entries": [
                            {"catalytic_activity": [{"name": "x"}], "pdb_ids": ["1AAA"]},
                            {"catalytic_activity": [{"name": "x"}], "pdb_ids": []},
                        ],
                    }
                ],
            }
        ),
        encoding="utf-8",
    )
    structures.write_text(
        json.dumps(
            {
                "source_function_sha256": sha256_file(functions),
                "candidate_groups": [
                    {
                        "group_id": "SCAD",
                        "pdb_ids": ["1AAA"],
                        "unavailable_reported_structures": [],
                    }
                ],
            }
        ),
        encoding="utf-8",
    )
    components.write_text(json.dumps({"schema_version": 1}), encoding="utf-8")
    ligands.write_text(
        json.dumps(
            {
                "source_structure_sha256": sha256_file(structures),
                "source_component_roles_sha256": sha256_file(components),
                "structures": [
                    {
                        "pdb_id": "1AAA",
                        "ligands": [{"component_id": "CAA"}],
                        "pocket_geometry_groups": ["SCAD"],
                        "preferred_ligand_groups": [],
                    }
                ],
            }
        ),
        encoding="utf-8",
    )
    return functions, structures, ligands, components


def test_validate_groups_separates_geometry_and_preferred_ligand(tmp_path: Path) -> None:
    functions, structures, ligands, components = _write_sources(tmp_path)
    result = validate_groups(functions, structures, ligands, components)
    item = result["candidate_groups"][0]
    assert item["sequence_screen"] == "passes_sequence_source_check"
    assert item["structure_screen"] == "passes_pocket_geometry_check"
    assert item["preferred_structure_screen"] == "no_public_preferred_ligand_structure"
    assert item["excluded_query_entries"] == 1
    assert item["pocket_geometry_pdb_ids"] == ["1AAA"]
    assert item["preferred_ligand_pdb_ids"] == []


def test_validate_groups_rejects_stale_structure_file(tmp_path: Path) -> None:
    functions, structures, ligands, components = _write_sources(tmp_path)
    functions.write_text("{}", encoding="utf-8")
    with pytest.raises(ValueError, match="Function file does not match"):
        validate_groups(functions, structures, ligands, components)


def test_validate_groups_rejects_changed_ligand_role_file(tmp_path: Path) -> None:
    functions, structures, ligands, components = _write_sources(tmp_path)
    components.write_text(json.dumps({"schema_version": 2}), encoding="utf-8")
    with pytest.raises(ValueError, match="Ligand-role file does not match"):
        validate_groups(functions, structures, ligands, components)
