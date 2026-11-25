from __future__ import annotations

import json
from pathlib import Path
from typing import Any

from .source_consistency import require_sha256, sha256_file


def validate_groups(
    function_path: Path,
    structure_path: Path,
    ligand_path: Path,
    component_path: Path,
) -> dict[str, Any]:
    functions = json.loads(function_path.read_text(encoding="utf-8"))
    structures = json.loads(structure_path.read_text(encoding="utf-8"))
    ligands = json.loads(ligand_path.read_text(encoding="utf-8"))

    source_function_sha256 = structures.get("source_function_sha256")
    if not source_function_sha256:
        raise ValueError("Structure file does not record its function source hash")
    require_sha256(function_path, source_function_sha256, "Function file")

    source_structure_sha256 = ligands.get("source_structure_sha256")
    if not source_structure_sha256:
        raise ValueError("Ligand file does not record its structure source hash")
    require_sha256(structure_path, source_structure_sha256, "Structure file")

    source_component_sha256 = ligands.get("source_component_roles_sha256")
    if not source_component_sha256:
        raise ValueError("Ligand file does not record its component-role source hash")
    require_sha256(component_path, source_component_sha256, "Ligand-role file")

    function_map = {x["group_id"]: x for x in functions["candidate_groups"]}
    structure_map = {x["group_id"]: x for x in structures["candidate_groups"]}
    ligand_by_pdb = {x["pdb_id"]: x for x in ligands["structures"]}

    groups = []
    for group_id in sorted(function_map):
        function_group = function_map[group_id]
        structure_group = structure_map.get(group_id, {"pdb_ids": []})
        entries = function_group["entries"]
        entries_with_catalytic_activity = sum(
            bool(entry.get("catalytic_activity")) for entry in entries
        )
        entries_with_pdb = sum(bool(entry.get("pdb_ids")) for entry in entries)
        pdb_ids = structure_group.get("pdb_ids", [])
        pdbs_with_nonpolymer = sum(
            bool(ligand_by_pdb.get(pdb_id, {}).get("ligands")) for pdb_id in pdb_ids
        )
        geometry_pdbs = sorted(
            pdb_id
            for pdb_id in pdb_ids
            if group_id in ligand_by_pdb.get(pdb_id, {}).get("pocket_geometry_groups", [])
        )
        preferred_pdbs = sorted(
            pdb_id
            for pdb_id in pdb_ids
            if group_id in ligand_by_pdb.get(pdb_id, {}).get("preferred_ligand_groups", [])
        )
        groups.append(
            {
                "group_id": group_id,
                "reviewed_entry_count": len(entries),
                "excluded_query_entries": function_group.get("excluded_entry_count", 0),
                "entries_with_catalytic_activity": entries_with_catalytic_activity,
                "entries_with_pdb": entries_with_pdb,
                "pdb_count": len(pdb_ids),
                "pdbs_with_nonpolymer": pdbs_with_nonpolymer,
                "pdbs_with_pocket_geometry": len(geometry_pdbs),
                "pocket_geometry_pdb_ids": geometry_pdbs,
                "pdbs_with_preferred_ligand": len(preferred_pdbs),
                "preferred_ligand_pdb_ids": preferred_pdbs,
                "unavailable_reported_structures": structure_group.get(
                    "unavailable_reported_structures", []
                ),
                "sequence_screen": (
                    "passes_sequence_source_check"
                    if len(entries) >= 2 and entries_with_catalytic_activity >= 2
                    else "insufficient_sequence_source_check"
                ),
                "structure_screen": (
                    "passes_pocket_geometry_check"
                    if geometry_pdbs
                    else "no_public_pocket_geometry_structure"
                ),
                "preferred_structure_screen": (
                    "has_preferred_ligand_structure"
                    if preferred_pdbs
                    else "no_public_preferred_ligand_structure"
                ),
                "manual_function_check_required": True,
                "manual_ligand_check_required": True,
            }
        )

    return {
        "schema_version": 4,
        "source_function_sha256": sha256_file(function_path),
        "source_structure_sha256": sha256_file(structure_path),
        "source_ligand_sha256": sha256_file(ligand_path),
        "source_component_roles_sha256": sha256_file(component_path),
        "cross_group_accessions": functions.get("cross_group_accessions", {}),
        "candidate_groups": groups,
        "warning": (
            "Pocket geometry and preferred-substrate complexes are reported separately. "
            "A pocket-geometry structure does not imply a preferred physiological ligand."
        ),
    }
