from pathlib import Path

from acad_active_site_conservation.pdb_acquisition import acquire_structures
from acad_active_site_conservation.uniprot_acquisition import acquire_functions

functions = acquire_functions(Path("config/candidates.json"), Path("data/acquired/functions.json"))
print("===== ACAD FUNCTION RECORDS =====")
for group in functions["candidate_groups"]:
    pdb_links = sum(len(entry["pdb_ids"]) for entry in group["entries"])
    catalytic = sum(bool(entry["catalytic_activity"]) for entry in group["entries"])
    print(
        f"{group['group_id']}: query_results={group['query_result_count']} retained_entries={group['entry_count']} excluded_entries={group['excluded_entry_count']} entries_with_catalytic_activity={catalytic} pdb_links={pdb_links}"
    )

structures = acquire_structures(
    Path("data/acquired/functions.json"),
    Path("data/acquired/structures.json"),
    Path("config/structure_additions.json"),
)
print("===== ACAD STRUCTURE RECORDS =====")
print(f"unique_structures={len(structures['structures'])}")
for group in structures["candidate_groups"]:
    added = ",".join(group.get("added_pdb_ids", []))
    unavailable = ",".join(
        item["pdb_id"] for item in group.get("unavailable_reported_structures", [])
    )
    print(
        f"{group['group_id']}: pdb_count={group['pdb_count']} added_pdb_ids={added or '-'} unavailable_reported={unavailable or '-'}"
    )
print("functions=data/acquired/functions.json")
print("structures=data/acquired/structures.json")
