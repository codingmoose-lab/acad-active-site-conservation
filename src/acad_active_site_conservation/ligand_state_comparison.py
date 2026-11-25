"""Per-ligand acyl-group contacts in selected ACAD crystal and cryo-EM structures."""
from __future__ import annotations

import csv
import json
from statistics import median
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

import requests
from Bio.PDB.MMCIF2Dict import MMCIF2Dict

from .coordinate_contacts import (
    _atom_table, _entity_sequences, _find_uniprot_entry, _minimum_distances,
    _protein_atoms, identify_acyl_atoms, map_sequence_positions,
)
from .file_tables import read_json, checksum, write_csv
from .sequence_sampling import GROUPS, POSITIONS, alignment_positions, reviewed_sequence_selection, search_reviewed_uniprot
from .sequence_structure_visualization import make_scad_ligand_contact_figure

SCAD_COMPLEXES = {"9X3I": ("BCO", "butyryl-CoA"), "9X4S": ("HXC", "hexanoyl-CoA")}


def ligand_instances(atoms: list[dict[str, str]], component: str) -> list[tuple[tuple[str, ...], list[dict[str, str]]]]:
    by_instance: dict[tuple[str, ...], list[dict[str, str]]] = {}
    for atom in atoms:
        if atom["group"] != "HETATM" or atom["component"] != component or atom["element"].upper() == "H":
            continue
        key = (atom["auth_chain"], atom["label_chain"], atom["auth_seq"], atom["ins"])
        by_instance.setdefault(key, []).append(atom)
    return sorted(by_instance.items())


def evaluate_structure(pdb_path: Path, component_path: Path, accession: str, functions: dict,
                       positions: dict[int, int], pdb_id: str, component: str,
                       accepted_chains: set[str] | None = None) -> tuple[list[dict], list[dict]]:
    cif = MMCIF2Dict(str(pdb_path))
    atoms = _atom_table(cif)
    uniprot = _find_uniprot_entry(functions, accession)["sequence"]
    entity_maps = {}
    for entity_id, sequence in _entity_sequences(cif).items():
        residue_positions, identity = map_sequence_positions(sequence, uniprot)
        if identity >= 0.85:
            entity_maps[entity_id] = residue_positions
    if not entity_maps:
        raise ValueError(f"{pdb_id}: no protein sequence matches UniProt {accession} at >=85% identity")
    protein = _protein_atoms(atoms, entity_maps)
    acyl_ids = identify_acyl_atoms(component_path)
    instances = ligand_instances(atoms, component)
    if accepted_chains is not None:
        instances = [(key, atoms) for key, atoms in instances if key[0] in accepted_chains]
    if not instances:
        raise ValueError(f"{pdb_id}: {component} not found on the selected protein chains")
    inventory, rows = [], []
    for key, ligand in instances:
        auth_chain, label_chain, auth_seq, insertion = key
        absent = acyl_ids - {atom["atom"] for atom in ligand}
        if absent:
            raise ValueError(f"{pdb_id} {key}: ligand instance lacks acyl atoms {sorted(absent)}")
        acyl = [atom for atom in ligand if atom["atom"] in acyl_ids]
        if not acyl:
            raise ValueError(f"{pdb_id} {key}: acyl group has no nonhydrogen atoms")
        distances = _minimum_distances(protein, acyl)
        instance_id = f"{auth_chain}:{label_chain}:{auth_seq}:{insertion}"
        inventory.append({"pdb_id": pdb_id, "uniprot_accession": accession,
                          "ligand_component": component, "ligand_instance": instance_id,
                          "author_chain": auth_chain, "label_chain": label_chain,
                          "author_residue_number": auth_seq, "insertion_code": insertion,
                          "ligand_heavy_atoms": len(ligand), "acyl_heavy_atoms": len(acyl),
                          "protein_chains": ";".join(sorted({atom["auth_chain"] for atom in protein}))})
        for column in POSITIONS:
            number = positions[column]
            if uniprot[number - 1] not in "ACDEFGHIKLMNPQRSTVWY":
                raise ValueError(f"Nonstandard UniProt residue {accession}:{number}")
            nearest = distances.get(number)
            distance = round(nearest["distance"], 3) if nearest else None
            rows.append({"pdb_id": pdb_id, "uniprot_accession": accession,
                         "ligand_component": component, "ligand_instance": instance_id,
                         "author_chain": auth_chain, "alignment_position": column,
                         "uniprot_position": number, "residue": uniprot[number - 1],
                         "minimum_acyl_distance_angstrom": distance,
                         "contact_4A": distance is not None and distance <= 4.0,
                         "contact_4p5A": distance is not None and distance <= 4.5,
                         "contact_5A": distance is not None and distance <= 5.0,
                         "nearest_protein_chain": nearest["auth_chain"] if nearest else "",
                         "nearest_protein_residue": nearest["auth_seq_id"] if nearest else ""})
    return inventory, rows


def download_structure(url: str, target: Path, session: requests.Session) -> dict:
    target.parent.mkdir(parents=True, exist_ok=True)
    if not target.is_file():
        response = session.get(url, timeout=90)
        response.raise_for_status()
        if len(response.content) < 1000:
            raise ValueError(f"Coordinate or component response has fewer than 1000 bytes: {url}")
        temporary = target.with_suffix(target.suffix + ".part")
        temporary.write_bytes(response.content)
        temporary.replace(target)
    return {"url": url, "path": str(target), "sha256": checksum(target), "bytes": target.stat().st_size}


def summarize_scad_ligand_contacts(rows: list[dict], output: Path) -> dict:
    values = [row for row in rows if row["pdb_id"] in SCAD_COMPLEXES]
    summary_rows = []
    contact_counts = {}
    for pdb_id in SCAD_COMPLEXES:
        selection = [row for row in values if row["pdb_id"] == pdb_id]
        counts = {}
        instances = {row["ligand_instance"] for row in selection}
        chains = {row["author_chain"] for row in selection}
        if len(instances) != 4 or chains != {"A", "B", "C", "D"}:
            raise ValueError(f"{pdb_id}: expected four ligand-bound protein chains A-D")
        if len(selection) != len(instances) * len(POSITIONS):
            raise ValueError(f"{pdb_id}: missing residue distances for one or more ligand instances")
        for column in POSITIONS:
            group = [row for row in selection if row["alignment_position"] == column]
            if len({row["ligand_instance"] for row in group}) != len(instances):
                raise ValueError(f"{pdb_id}: incomplete ligand instances at MSA {column}")
            distances = [row["minimum_acyl_distance_angstrom"] for row in group]
            if any(distance is None for distance in distances):
                raise ValueError(f"{pdb_id}: missing acyl distance at MSA {column}")
            n_contact = sum(row["contact_4A"] for row in group)
            counts[str(column)] = n_contact
            summary_rows.append({
                "pdb_id": pdb_id,
                "ligand_component": SCAD_COMPLEXES[pdb_id][0],
                "alignment_position": column,
                "uniprot_position": group[0]["uniprot_position"],
                "residue": group[0]["residue"],
                "ligand_instance_count": len(instances),
                "contact_4A_count": n_contact,
                "minimum_distance_angstrom": round(min(distances), 3),
                "median_distance_angstrom": round(median(distances), 3),
                "maximum_distance_angstrom": round(max(distances), 3),
            })
        contact_counts[pdb_id] = counts
    write_csv(output, summary_rows, [
        "pdb_id", "ligand_component", "alignment_position", "uniprot_position", "residue",
        "ligand_instance_count", "contact_4A_count", "minimum_distance_angstrom",
        "median_distance_angstrom", "maximum_distance_angstrom",
    ])
    return {"ligand_instance_count": len({(row["pdb_id"], row["ligand_instance"]) for row in values}),
            "contact_4A_counts": contact_counts}


def structural_ligand_contacts(root: Path, output: Path, *, fetch: bool) -> dict:
    functions = read_json(root / "data/acquired/functions.json")
    reps = read_json(root / "config/structure_representatives.json")["groups"]
    with (root / "results/alignment/msa_to_uniprot_positions.csv").open(newline="", encoding="utf-8") as handle:
        representative_positions = {int(row["msa_position"]): row for row in csv.DictReader(handle)}
    with (root / "results/alignment/msa_sequence_positions.csv").open(newline="", encoding="utf-8") as handle:
        human_positions = {int(row["msa_position"]): int(row["uniprot_position"])
                           for row in csv.DictReader(handle)
                           if row["accession"] == "P16219" and row["uniprot_position"]}
    inventory, rows, sources = [], [], []
    for group in GROUPS:
        item = reps[group]
        pdb_id, component = item["pdb_id"], item["substrate_component"]
        positions = {col: int(representative_positions[col][f"{group.lower()}_uniprot_position"]) for col in POSITIONS}
        pdb_file = root / f"data/structures/pdb/{pdb_id}.cif"
        comp_file = root / f"data/structures/components/{component}.cif"
        items, observations = evaluate_structure(pdb_file, comp_file,
                                                  item["uniprot_accession"], functions, positions,
                                                  pdb_id, component, {item["substrate_auth_chain"]})
        inventory.extend(items)
        rows.extend(observations)
        sources.append({"url": f"https://files.rcsb.org/download/{pdb_id}.cif",
                        "path": str(pdb_file.relative_to(root)), "sha256": checksum(pdb_file)})
    requested = {item["pdb_id"] for item in read_json(root / "config/structure_additions.json")["groups"]["SCAD"]}
    if requested != set(SCAD_COMPLEXES):
        raise ValueError("SCAD structure accessions differ from configured structure additions")
    session = requests.Session()
    session.headers["User-Agent"] = "acad-active-site-conservation/0.1 (PDB structure contacts)"
    missing = []
    positions = {col: human_positions[col] for col in POSITIONS}
    for pdb_id, (component, name) in SCAD_COMPLEXES.items():
        pdb_file = root / f"data/structures/pdb/{pdb_id}.cif"
        comp_file = root / f"data/structures/components/{component}.cif"
        if fetch or (pdb_file.is_file() and comp_file.is_file()):
            pdb_source = download_structure(f"https://files.rcsb.org/download/{pdb_id}.cif", pdb_file, session)
            component_source = download_structure(f"https://files.rcsb.org/ligands/download/{component}.cif", comp_file, session)
            pdb_source["path"] = str(pdb_file.relative_to(root))
            component_source["path"] = str(comp_file.relative_to(root))
            sources.extend([pdb_source, component_source])
            items, observations = evaluate_structure(pdb_file, comp_file, "P16219", functions,
                                                      positions, pdb_id, component)
            inventory.extend(items)
            rows.extend(observations)
        else:
            missing.append(pdb_id)
    write_csv(output / "ligand_instances.csv", inventory,
              ["pdb_id", "uniprot_accession", "ligand_component", "ligand_instance", "author_chain",
               "label_chain", "author_residue_number", "insertion_code", "ligand_heavy_atoms",
               "acyl_heavy_atoms", "protein_chains"])
    write_csv(output / "ligand_state_distances.csv", rows,
              ["pdb_id", "uniprot_accession", "ligand_component", "ligand_instance", "author_chain",
               "alignment_position", "uniprot_position", "residue", "minimum_acyl_distance_angstrom",
               "contact_4A", "contact_4p5A", "contact_5A", "nearest_protein_chain",
               "nearest_protein_residue"])
    human_scad = None
    if not missing:
        human_scad = summarize_scad_ligand_contacts(rows, output / "human_scad_contact_summary.csv")
        make_scad_ligand_contact_figure(rows, root / "results/figures")
    return {"ligand_instance_count": len(inventory), "distance_row_count": len(rows),
            "structures_with_coordinates": sorted({row["pdb_id"] for row in inventory}),
            "structures_missing_coordinates": missing, "coordinate_sources": sources,
            "human_scad": human_scad}


def run(root: Path, *, fetch: bool = True, survey: bool = True) -> dict:
    root = root.resolve()
    summary = read_json(root / "results/summary/key_results.json")
    if summary["sequence_count"] < 1 or summary["alignment_length"] < 1:
        raise ValueError("Sequence count or alignment length is nonpositive")
    if summary["focus_pocket_columns"] != [118, 123, 396]:
        raise ValueError("Contact positions differ from saved sequence analysis")
    alignment = alignment_positions(root, root / "results/alignment")
    selection = reviewed_sequence_selection(root, root / "results/availability")
    structure = structural_ligand_contacts(root, root / "results/ligand_residue_contacts", fetch=fetch)
    report = {"sequence_alignment": alignment, "reviewed_sequence_selection": selection,
              "ligand_contacts": structure, "recorded_utc": datetime.now(timezone.utc).isoformat()}
    if survey:
        report["reviewed_uniprot_search"] = search_reviewed_uniprot(root, root / "results/availability")
    output = root / "results/sequence_structure_evidence/ligand_state_comparison.json"
    output.parent.mkdir(parents=True, exist_ok=True)
    output.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    return report
