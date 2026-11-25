from __future__ import annotations

import json
from collections import Counter
from pathlib import Path
from typing import Any

from .source_consistency import require_sha256, sha256_file

FAD_COMPONENT_IDS = {"FAD", "FDA"}


def _load_component_roles(
    path: Path,
) -> tuple[dict[str, str], dict[str, dict[str, str]], set[str], set[str]]:
    data = json.loads(path.read_text(encoding="utf-8"))
    defaults = {str(k).upper(): str(v) for k, v in data.get("default_component_roles", {}).items()}
    group_roles = {
        str(group_id): {str(k).upper(): str(v) for k, v in roles.items()}
        for group_id, roles in data.get("group_component_roles", {}).items()
    }
    geometry_roles = {str(x) for x in data.get("pocket_geometry_roles", [])}
    preferred_roles = {str(x) for x in data.get("preferred_ligand_roles", [])}
    return defaults, group_roles, geometry_roles, preferred_roles


def inspect_ligands(
    structure_path: Path,
    component_path: Path,
    additions_path: Path,
) -> dict[str, Any]:
    structure_sha256 = sha256_file(structure_path)
    data = json.loads(structure_path.read_text(encoding="utf-8"))
    additions_sha256 = data.get("source_structure_additions_sha256")
    if not additions_sha256:
        raise ValueError("Structure file does not record its structure-addition source hash")
    require_sha256(additions_path, additions_sha256, "Structure-addition file")

    component_sha256 = sha256_file(component_path)
    defaults, group_roles, geometry_roles, preferred_roles = _load_component_roles(component_path)
    pdb_to_groups: dict[str, list[str]] = {}
    for group in data["candidate_groups"]:
        for pdb_id in group["pdb_ids"]:
            pdb_to_groups.setdefault(pdb_id, []).append(group["group_id"])

    component_counts: Counter[str] = Counter()
    role_counts: Counter[str] = Counter()
    entries = []
    for pdb_id, structure in sorted(data["structures"].items()):
        groups = sorted(pdb_to_groups.get(pdb_id, []))
        ligands = []
        geometry_by_group: dict[str, list[str]] = {group_id: [] for group_id in groups}
        preferred_by_group: dict[str, list[str]] = {group_id: [] for group_id in groups}
        unassigned_components = []
        for ligand in structure.get("ligands", []):
            component_id = (ligand.get("component_id") or "").upper() or None
            if component_id:
                component_counts[component_id] += 1
            roles_by_group: dict[str, str] = {}
            for group_id in groups:
                role = group_roles.get(group_id, {}).get(
                    component_id or "", defaults.get(component_id or "", "unassigned")
                )
                roles_by_group[group_id] = role
                role_counts[f"{group_id}:{role}"] += 1
                if role in geometry_roles and component_id:
                    geometry_by_group[group_id].append(component_id)
                if role in preferred_roles and component_id:
                    preferred_by_group[group_id].append(component_id)
            if (
                component_id
                and roles_by_group
                and all(role == "unassigned" for role in roles_by_group.values())
            ):
                unassigned_components.append(component_id)
            ligands.append(
                {
                    **ligand,
                    "component_id": component_id,
                    "roles_by_group": roles_by_group,
                    "is_fad_component": component_id in FAD_COMPONENT_IDS,
                }
            )
        entries.append(
            {
                "pdb_id": pdb_id,
                "groups": groups,
                "resolution_angstrom": structure.get("resolution_angstrom"),
                "experimental_method": structure.get("experimental_method", []),
                "ligands": ligands,
                "pocket_geometry_component_ids_by_group": {
                    group_id: sorted(set(values)) for group_id, values in geometry_by_group.items()
                },
                "preferred_component_ids_by_group": {
                    group_id: sorted(set(values)) for group_id, values in preferred_by_group.items()
                },
                "pocket_geometry_groups": sorted(
                    group_id for group_id, values in geometry_by_group.items() if values
                ),
                "preferred_ligand_groups": sorted(
                    group_id for group_id, values in preferred_by_group.items() if values
                ),
                "unassigned_component_ids": sorted(set(unassigned_components)),
            }
        )

    return {
        "schema_version": 5,
        "source_structure_sha256": structure_sha256,
        "source_structure_additions_sha256": additions_sha256,
        "source_component_roles_sha256": component_sha256,
        "source_function_sha256": data.get("source_function_sha256"),
        "structure_count": len(entries),
        "component_counts": dict(sorted(component_counts.items())),
        "role_counts": dict(sorted(role_counts.items())),
        "structures": entries,
        "manual_ligand_check_required": True,
        "note": (
            "Pocket geometry and preferred-substrate evidence are recorded separately. "
            "Unassigned components remain unassigned until their role is checked."
        ),
    }


def write_ligand_summary(
    structure_path: Path,
    component_path: Path,
    additions_path: Path,
    output_path: Path,
) -> dict[str, Any]:
    result = inspect_ligands(structure_path, component_path, additions_path)
    output_path.parent.mkdir(parents=True, exist_ok=True)
    temporary = output_path.with_suffix(output_path.suffix + ".tmp")
    temporary.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    temporary.replace(output_path)
    return result
