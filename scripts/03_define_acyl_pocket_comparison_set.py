import hashlib
import json
from pathlib import Path

from acad_active_site_conservation.group_validation import validate_groups
from acad_active_site_conservation.ligand_inspection import write_ligand_summary
from acad_active_site_conservation.source_consistency import require_sha256, sha256_file

ligand_path = Path("results/acyl_pocket_comparison/ligand_inventory.json")
ligands = write_ligand_summary(
    Path("data/acquired/structures.json"),
    Path("config/ligand_components.json"),
    Path("config/structure_additions.json"),
    ligand_path,
)
print("===== ACAD LIGAND INVENTORY =====")
print(
    f"structures={ligands['structure_count']} unique_components={len(ligands['component_counts'])}"
)

group_path = Path("results/acyl_pocket_comparison/group_checks.json")
groups = validate_groups(
    Path("data/acquired/functions.json"),
    Path("data/acquired/structures.json"),
    ligand_path,
    Path("config/ligand_components.json"),
)
group_path.parent.mkdir(parents=True, exist_ok=True)
group_path.write_text(json.dumps(groups, indent=2, sort_keys=True) + "\n", encoding="utf-8")
print("===== ACAD GROUP CHECKS =====")
for item in groups["candidate_groups"]:
    print(
        f"{item['group_id']} sequence={item['sequence_screen']} structure={item['structure_screen']} preferred={item['preferred_structure_screen']}"
    )

require_sha256(ligand_path, groups["source_ligand_sha256"], "Ligand file")
ligand_by_pdb = {x["pdb_id"]: x for x in ligands["structures"]}
records = []
for group in groups["candidate_groups"]:
    preferred_ids = set(group["preferred_ligand_pdb_ids"])
    candidates = []
    for pdb_id in group["pocket_geometry_pdb_ids"]:
        item = ligand_by_pdb[pdb_id]
        candidates.append(
            {
                "pdb_id": pdb_id,
                "resolution_angstrom": item.get("resolution_angstrom"),
                "experimental_method": item.get("experimental_method", []),
                "pocket_geometry_component_ids": item.get(
                    "pocket_geometry_component_ids_by_group", {}
                ).get(group["group_id"], []),
                "preferred_component_ids": item.get("preferred_component_ids_by_group", {}).get(
                    group["group_id"], []
                ),
                "evidence_level": "preferred_ligand"
                if pdb_id in preferred_ids
                else "pocket_geometry_only",
            }
        )
    records.append(
        {
            "group_id": group["group_id"],
            "candidate_structure_count": len(candidates),
            "preferred_structure_count": sum(
                x["evidence_level"] == "preferred_ligand" for x in candidates
            ),
            "candidate_structures": candidates,
            "unavailable_reported_structures": group.get("unavailable_reported_structures", []),
            "source_check": "has_pocket_geometry_structure"
            if candidates
            else "no_public_pocket_geometry_structure",
        }
    )
structure_set = {
    "schema_version": 3,
    "source_group_sha256": sha256_file(group_path),
    "candidate_groups": records,
    "manual_structure_choice_required": True,
    "note": "Candidate structures define acyl-pocket geometry. Preferred-ligand complexes are marked separately when public coordinates are available.",
}
structure_path = Path("results/acyl_pocket_comparison/structure_set.json")
structure_path.write_text(
    json.dumps(structure_set, indent=2, sort_keys=True) + "\n", encoding="utf-8"
)

config = json.loads(Path("config/comparison_groups.json").read_text(encoding="utf-8"))
require_sha256(group_path, structure_set["source_group_sha256"], "Group-check file")
check_map = {x["group_id"]: x for x in groups["candidate_groups"]}
structure_map = {x["group_id"]: x for x in structure_set["candidate_groups"]}
errors = []
if config["requirements"]["cross_group_accessions_must_be_zero"] and groups.get(
    "cross_group_accessions"
):
    errors.append("Cross-group accessions are present")
for group_id in config["primary_groups"]:
    if check_map[group_id]["sequence_screen"] != "passes_sequence_source_check":
        errors.append(f"{group_id}: sequence source check failed")
    if (
        config["requirements"]["primary_group_requires_pocket_geometry_structure"]
        and structure_map[group_id]["candidate_structure_count"] < 1
    ):
        errors.append(f"{group_id}: no public pocket-geometry structure")

paths = {
    "functions": Path("data/acquired/functions.json"),
    "structures": Path("data/acquired/structures.json"),
    "ligands": ligand_path,
    "groups": group_path,
    "structure_set": structure_path,
}


def digest(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


structure_data = json.loads(paths["structures"].read_text(encoding="utf-8"))
checks = {
    "function_to_structure": structure_data.get("source_function_sha256")
    == digest(paths["functions"]),
    "structure_to_ligand": ligands.get("source_structure_sha256") == digest(paths["structures"]),
    "ligand_to_groups": groups.get("source_ligand_sha256") == digest(ligand_path),
    "groups_to_structure_set": structure_set.get("source_group_sha256") == digest(group_path),
}
print("===== ACYL-POCKET COMPARISON SET =====")
print("primary_groups=" + ",".join(config["primary_groups"]))
for name, passed in checks.items():
    print(f"{name}={str(passed).lower()}")
print(f"validation_errors={len(errors)}")
for error in errors:
    print(f"ERROR {error}")
raise SystemExit(1 if errors or not all(checks.values()) else 0)
