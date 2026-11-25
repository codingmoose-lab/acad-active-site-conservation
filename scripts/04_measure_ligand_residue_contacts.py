from pathlib import Path

from acad_active_site_conservation.coordinate_contacts import (
    acquire_coordinate_sources,
    measure_contacts,
    validate_contacts,
)

coordinates = acquire_coordinate_sources(
    Path("config/structure_representatives.json"),
    Path("data/structures"),
    Path("data/structures/coordinate_sources.json"),
)
print("===== ACAD COORDINATE SOURCES =====")
print(
    f"structures={len(coordinates['coordinate_files'])} components={len(coordinates['component_files'])}"
)

contacts = measure_contacts(
    Path("config/structure_representatives.json"),
    Path("data/acquired/functions.json"),
    Path("data/structures/coordinate_sources.json"),
    Path("results/ligand_residue_contacts/ligand_residue_contacts.json"),
    Path("results/ligand_residue_contacts/ligand_residue_contacts_4A.csv"),
)
print("===== LIGAND-RESIDUE CONTACTS =====")
for group in contacts["groups"]:
    print(
        f"{group['group_id']} pdb={group['pdb_id']} identity={group['structure_sequence_identity']:.3f} FAD={len(group['fad_contact_positions_4A'])} CoA={len(group['coa_contact_positions_4A'])} acyl={len(group['acyl_contact_positions_4A'])} acyl_atoms={group['acyl_heavy_atom_count']}"
    )

check = validate_contacts(
    Path("config/structure_representatives.json"),
    Path("data/acquired/functions.json"),
    Path("data/structures/coordinate_sources.json"),
    Path("results/ligand_residue_contacts/ligand_residue_contacts.json"),
)
print("===== CONTACT CHECK =====")
print(
    f"groups={check['group_count']} errors={len(check['errors'])} valid={str(check['valid']).lower()}"
)
for error in check["errors"]:
    print(f"ERROR {error}")
raise SystemExit(0 if check["valid"] else 1)
