import json
from pathlib import Path

from acad_active_site_conservation.ligand_inspection import inspect_ligands
from acad_active_site_conservation.source_consistency import sha256_file


def test_ligand_roles_are_group_specific(tmp_path: Path) -> None:
    structures = tmp_path / "structures.json"
    components = tmp_path / "components.json"
    additions = tmp_path / "additions.json"
    additions.write_text(json.dumps({"groups": {}}), encoding="utf-8")
    structures.write_text(
        json.dumps(
            {
                "source_function_sha256": "abc",
                "source_structure_additions_sha256": sha256_file(additions),
                "candidate_groups": [
                    {"group_id": "SCAD", "pdb_ids": ["1ABC"]},
                    {"group_id": "IVD", "pdb_ids": ["1ABC"]},
                ],
                "structures": {
                    "1ABC": {
                        "resolution_angstrom": 2.0,
                        "experimental_method": ["X-RAY DIFFRACTION"],
                        "ligands": [
                            {"entity_id": "2", "component_id": "FAD", "name": "FAD"},
                            {"entity_id": "3", "component_id": "BCO", "name": "butyryl-CoA"},
                        ],
                    }
                },
            }
        ),
        encoding="utf-8",
    )
    components.write_text(
        json.dumps(
            {
                "default_component_roles": {"FAD": "cofactor"},
                "group_component_roles": {
                    "SCAD": {"BCO": "physiological_substrate"},
                    "IVD": {"BCO": "secondary_substrate"},
                },
                "pocket_geometry_roles": [
                    "physiological_substrate",
                    "secondary_substrate",
                ],
                "preferred_ligand_roles": ["physiological_substrate"],
            }
        ),
        encoding="utf-8",
    )
    result = inspect_ligands(structures, components, additions)
    item = result["structures"][0]
    bco = next(x for x in item["ligands"] if x["component_id"] == "BCO")
    assert bco["roles_by_group"] == {
        "IVD": "secondary_substrate",
        "SCAD": "physiological_substrate",
    }
    assert item["pocket_geometry_groups"] == ["IVD", "SCAD"]
    assert item["preferred_ligand_groups"] == ["SCAD"]
    assert item["pocket_geometry_component_ids_by_group"] == {
        "IVD": ["BCO"],
        "SCAD": ["BCO"],
    }
    assert result["source_structure_sha256"] == sha256_file(structures)
    assert result["source_component_roles_sha256"] == sha256_file(components)


def test_ligand_inspection_rejects_changed_structure_additions(tmp_path: Path) -> None:
    structures = tmp_path / "structures.json"
    components = tmp_path / "components.json"
    additions = tmp_path / "additions.json"
    additions.write_text(json.dumps({"groups": {}}), encoding="utf-8")
    structures.write_text(
        json.dumps(
            {
                "source_structure_additions_sha256": sha256_file(additions),
                "candidate_groups": [],
                "structures": {},
            }
        ),
        encoding="utf-8",
    )
    components.write_text(
        json.dumps(
            {
                "default_component_roles": {},
                "group_component_roles": {},
                "pocket_geometry_roles": [],
                "preferred_ligand_roles": [],
            }
        ),
        encoding="utf-8",
    )
    additions.write_text(json.dumps({"groups": {"SCAD": []}}), encoding="utf-8")
    try:
        inspect_ligands(structures, components, additions)
    except ValueError as exc:
        assert "Structure-addition file does not match" in str(exc)
    else:
        raise AssertionError("changed structure-addition file should be rejected")
