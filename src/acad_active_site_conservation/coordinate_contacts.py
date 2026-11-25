from __future__ import annotations

import csv
import json
import math
import time
from collections import defaultdict, deque
from pathlib import Path
from typing import Any

import requests
from Bio.Align import PairwiseAligner
from Bio.PDB.MMCIF2Dict import MMCIF2Dict

from .source_consistency import sha256_file

RCSB_COORDINATE = "https://files.rcsb.org/download/{pdb_id}.cif"
RCSB_COMPONENT = "https://files.rcsb.org/ligands/download/{component_id}.cif"


def _as_list(value: Any) -> list[str]:
    if value is None:
        return []
    if isinstance(value, list):
        return [str(x) for x in value]
    return [str(value)]


def _download(session: requests.Session, url: str, destination: Path, attempts: int = 4) -> None:
    last_error: Exception | None = None
    for attempt in range(attempts):
        try:
            response = session.get(url, timeout=60)
            response.raise_for_status()
            tmp = destination.with_suffix(destination.suffix + ".tmp")
            tmp.parent.mkdir(parents=True, exist_ok=True)
            tmp.write_bytes(response.content)
            tmp.replace(destination)
            return
        except (requests.RequestException, OSError) as error:
            last_error = error
            if attempt + 1 < attempts:
                time.sleep(1.0 + attempt)
    assert last_error is not None
    raise last_error


def acquire_coordinate_sources(
    config_path: Path, output_dir: Path, manifest_path: Path
) -> dict[str, Any]:
    config = json.loads(config_path.read_text(encoding="utf-8"))
    session = requests.Session()
    session.headers["User-Agent"] = "acad-active-site-conservation/0.1"

    pdb_ids = sorted({item["pdb_id"] for item in config["groups"].values()})
    components = sorted(
        {item["substrate_component"] for item in config["groups"].values()}
        | {item["cofactor_component"] for item in config["groups"].values()}
    )

    coordinate_dir = output_dir / "pdb"
    component_dir = output_dir / "components"
    coordinate_dir.mkdir(parents=True, exist_ok=True)
    component_dir.mkdir(parents=True, exist_ok=True)

    coordinate_files = {}
    for pdb_id in pdb_ids:
        path = coordinate_dir / f"{pdb_id}.cif"
        _download(session, RCSB_COORDINATE.format(pdb_id=pdb_id), path)
        coordinate_files[pdb_id] = {"path": str(path), "sha256": sha256_file(path)}

    component_files = {}
    for component_id in components:
        path = component_dir / f"{component_id}.cif"
        _download(session, RCSB_COMPONENT.format(component_id=component_id), path)
        component_files[component_id] = {"path": str(path), "sha256": sha256_file(path)}

    result = {
        "schema_version": 1,
        "source_config_sha256": sha256_file(config_path),
        "coordinate_files": coordinate_files,
        "component_files": component_files,
    }
    manifest_path.parent.mkdir(parents=True, exist_ok=True)
    manifest_path.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    return result


def _component_graph(
    component_path: Path,
) -> tuple[dict[str, str], dict[str, list[tuple[str, str]]]]:
    data = MMCIF2Dict(str(component_path))
    atom_ids = _as_list(data.get("_chem_comp_atom.atom_id"))
    elements = _as_list(data.get("_chem_comp_atom.type_symbol"))
    if len(atom_ids) != len(elements) or not atom_ids:
        raise ValueError(f"Missing chemical-component atoms in {component_path}")

    element_by_atom = dict(zip(atom_ids, elements, strict=True))
    atom_1 = _as_list(data.get("_chem_comp_bond.atom_id_1"))
    atom_2 = _as_list(data.get("_chem_comp_bond.atom_id_2"))
    orders = _as_list(data.get("_chem_comp_bond.value_order"))
    if not (len(atom_1) == len(atom_2) == len(orders)):
        raise ValueError(f"Incomplete chemical-component bonds in {component_path}")

    graph: dict[str, list[tuple[str, str]]] = defaultdict(list)
    for left, right, order in zip(atom_1, atom_2, orders, strict=True):
        graph[left].append((right, order.upper()))
        graph[right].append((left, order.upper()))
    return element_by_atom, dict(graph)


def identify_acyl_atoms(component_path: Path) -> set[str]:
    elements, graph = _component_graph(component_path)
    sulfur_atoms = [atom for atom, element in elements.items() if element.upper() == "S"]
    if len(sulfur_atoms) != 1:
        raise ValueError(f"Expected one sulfur atom in {component_path.name}, found {sulfur_atoms}")
    sulfur = sulfur_atoms[0]

    candidates = []
    for neighbor, _ in graph.get(sulfur, []):
        if elements.get(neighbor, "").upper() != "C":
            continue
        has_double_oxygen = any(
            elements.get(other, "").upper() == "O" and order in {"DOUB", "DOUBLE"}
            for other, order in graph.get(neighbor, [])
        )
        if has_double_oxygen:
            candidates.append(neighbor)
    if len(candidates) != 1:
        raise ValueError(
            f"Could not identify one thioester carbonyl carbon in {component_path.name}: {candidates}"
        )

    carbonyl = candidates[0]
    visited = {sulfur}
    queue = deque([carbonyl])
    acyl = set()
    while queue:
        atom = queue.popleft()
        if atom in visited:
            continue
        visited.add(atom)
        if elements.get(atom, "").upper() != "H":
            acyl.add(atom)
        for neighbor, _ in graph.get(atom, []):
            if neighbor not in visited:
                queue.append(neighbor)
    return acyl


def _find_uniprot_entry(functions: dict[str, Any], accession: str) -> dict[str, Any]:
    for group in functions["candidate_groups"]:
        for entry in group["entries"]:
            if entry["accession"] == accession:
                return entry
    raise ValueError(f"UniProt accession {accession} is absent from the function file")


def _entity_sequences(cif: dict[str, Any]) -> dict[str, str]:
    ids = _as_list(cif.get("_entity_poly.entity_id"))
    seqs = _as_list(cif.get("_entity_poly.pdbx_seq_one_letter_code_can"))
    if len(ids) != len(seqs):
        raise ValueError("Could not pair polymer entity IDs and sequences")
    return {entity_id: "".join(seq.split()) for entity_id, seq in zip(ids, seqs, strict=True)}


def map_sequence_positions(
    structure_sequence: str, uniprot_sequence: str
) -> tuple[dict[int, int], float]:
    aligner = PairwiseAligner()
    aligner.mode = "global"
    aligner.match_score = 2.0
    aligner.mismatch_score = -1.0
    aligner.open_gap_score = -6.0
    aligner.extend_gap_score = -1.0
    alignment = aligner.align(structure_sequence, uniprot_sequence)[0]

    mapping: dict[int, int] = {}
    identical = 0
    compared = 0
    for (s_start, s_end), (u_start, u_end) in zip(
        alignment.aligned[0], alignment.aligned[1], strict=True
    ):
        if (s_end - s_start) != (u_end - u_start):
            raise ValueError("Unexpected unequal aligned block lengths")
        for s_idx, u_idx in zip(range(s_start, s_end), range(u_start, u_end), strict=True):
            mapping[s_idx + 1] = u_idx + 1
            compared += 1
            if structure_sequence[s_idx] == uniprot_sequence[u_idx]:
                identical += 1
    identity = identical / compared if compared else 0.0
    return mapping, identity


def _atom_table(cif: dict[str, Any]) -> list[dict[str, str]]:
    keys = {
        "group": "_atom_site.group_PDB",
        "atom": "_atom_site.label_atom_id",
        "element": "_atom_site.type_symbol",
        "component": "_atom_site.label_comp_id",
        "label_chain": "_atom_site.label_asym_id",
        "auth_chain": "_atom_site.auth_asym_id",
        "entity": "_atom_site.label_entity_id",
        "label_seq": "_atom_site.label_seq_id",
        "auth_seq": "_atom_site.auth_seq_id",
        "ins": "_atom_site.pdbx_PDB_ins_code",
        "x": "_atom_site.Cartn_x",
        "y": "_atom_site.Cartn_y",
        "z": "_atom_site.Cartn_z",
    }
    columns = {name: _as_list(cif.get(key)) for name, key in keys.items()}
    lengths = {len(values) for values in columns.values()}
    if len(lengths) != 1 or not lengths or next(iter(lengths)) == 0:
        raise ValueError("Incomplete atom_site table")
    count = next(iter(lengths))
    return [{name: values[i] for name, values in columns.items()} for i in range(count)]


def _distance(left: tuple[float, float, float], right: tuple[float, float, float]) -> float:
    return math.sqrt(sum((a - b) ** 2 for a, b in zip(left, right, strict=True)))


def _ligand_atoms(
    atoms: list[dict[str, str]], component: str, auth_chain: str
) -> list[dict[str, str]]:
    selected = [
        atom
        for atom in atoms
        if atom["group"] == "HETATM"
        and atom["component"] == component
        and atom["auth_chain"] == auth_chain
        and atom["element"].upper() != "H"
    ]
    if not selected:
        raise ValueError(f"No {component} heavy atoms found on author chain {auth_chain}")
    return selected


def _protein_atoms(
    atoms: list[dict[str, str]], entity_maps: dict[str, dict[int, int]]
) -> list[dict[str, Any]]:
    selected = []
    for atom in atoms:
        if atom["group"] != "ATOM" or atom["element"].upper() == "H":
            continue
        if atom["label_seq"] in {".", "?"}:
            continue
        entity = atom["entity"]
        if entity not in entity_maps:
            continue
        label_seq = int(atom["label_seq"])
        uniprot_position = entity_maps[entity].get(label_seq)
        if uniprot_position is None:
            continue
        selected.append(
            {
                **atom,
                "uniprot_position": uniprot_position,
                "coord": (float(atom["x"]), float(atom["y"]), float(atom["z"])),
            }
        )
    return selected


def _minimum_distances(
    protein_atoms: list[dict[str, Any]], ligand_atoms: list[dict[str, str]]
) -> dict[int, dict[str, Any]]:
    ligand_coords = [
        (float(atom["x"]), float(atom["y"]), float(atom["z"])) for atom in ligand_atoms
    ]
    result: dict[int, dict[str, Any]] = {}
    for atom in protein_atoms:
        pos = atom["uniprot_position"]
        distance = min(_distance(atom["coord"], coord) for coord in ligand_coords)
        current = result.get(pos)
        if current is None or distance < current["distance"]:
            result[pos] = {
                "distance": distance,
                "residue_name": atom["component"],
                "auth_chain": atom["auth_chain"],
                "auth_seq_id": atom["auth_seq"],
                "label_chain": atom["label_chain"],
            }
    return result


def _write_contact_csv(path: Path, rows: list[dict[str, Any]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    fieldnames = [
        "group_id",
        "pdb_id",
        "uniprot_accession",
        "uniprot_position",
        "residue_name",
        "min_fad_distance_angstrom",
        "min_coa_distance_angstrom",
        "min_acyl_distance_angstrom",
        "fad_contact_4A",
        "coa_contact_4A",
        "acyl_contact_4A",
        "catalytic_base",
        "engineered_position",
        "interpretation_excluded",
    ]
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(rows)


def measure_contacts(
    config_path: Path,
    function_path: Path,
    coordinate_manifest_path: Path,
    output_json: Path,
    output_csv: Path,
) -> dict[str, Any]:
    config = json.loads(config_path.read_text(encoding="utf-8"))
    functions = json.loads(function_path.read_text(encoding="utf-8"))
    manifest = json.loads(coordinate_manifest_path.read_text(encoding="utf-8"))
    if manifest.get("source_config_sha256") != sha256_file(config_path):
        raise ValueError("Coordinate manifest does not match the representative-structure config")

    thresholds = [config["contact_threshold_angstrom"], *config["sensitivity_thresholds_angstrom"]]
    groups = []
    csv_rows = []

    for group_id, item in config["groups"].items():
        pdb_id = item["pdb_id"]
        accession = item["uniprot_accession"]
        coordinate_path = Path(manifest["coordinate_files"][pdb_id]["path"])
        if sha256_file(coordinate_path) != manifest["coordinate_files"][pdb_id]["sha256"]:
            raise ValueError(f"Coordinate file changed after acquisition: {pdb_id}")

        substrate_component = item["substrate_component"]
        component_path = Path(manifest["component_files"][substrate_component]["path"])
        if (
            sha256_file(component_path)
            != manifest["component_files"][substrate_component]["sha256"]
        ):
            raise ValueError(f"Component file changed after acquisition: {substrate_component}")

        cif = MMCIF2Dict(str(coordinate_path))
        atoms = _atom_table(cif)
        entity_sequences = _entity_sequences(cif)
        entry = _find_uniprot_entry(functions, accession)
        uniprot_sequence = entry["sequence"]

        protein_entities = sorted(
            {
                atom["entity"]
                for atom in atoms
                if atom["group"] == "ATOM" and atom["entity"] in entity_sequences
            }
        )
        entity_maps = {}
        identities = {}
        for entity in protein_entities:
            mapping, identity = map_sequence_positions(entity_sequences[entity], uniprot_sequence)
            entity_maps[entity] = mapping
            identities[entity] = identity
        if not identities or max(identities.values()) < 0.85:
            raise ValueError(
                f"Poor structure-to-UniProt sequence identity for {group_id}: {identities}"
            )

        protein = _protein_atoms(atoms, entity_maps)
        substrate = _ligand_atoms(atoms, substrate_component, item["substrate_auth_chain"])
        cofactor = _ligand_atoms(atoms, item["cofactor_component"], item["cofactor_auth_chain"])

        acyl_atom_ids = identify_acyl_atoms(component_path)
        substrate_atom_ids = {atom["atom"] for atom in substrate}
        missing_acyl = sorted(acyl_atom_ids - substrate_atom_ids)
        if missing_acyl:
            raise ValueError(
                f"Configured substrate instance lacks acyl atoms for {group_id}: {missing_acyl}"
            )
        acyl = [atom for atom in substrate if atom["atom"] in acyl_atom_ids]
        coa = [atom for atom in substrate if atom["atom"] not in acyl_atom_ids]
        if not acyl or not coa:
            raise ValueError(f"Could not split substrate atoms for {group_id}")

        fad_distance = _minimum_distances(protein, cofactor)
        coa_distance = _minimum_distances(protein, coa)
        acyl_distance = _minimum_distances(protein, acyl)
        all_positions = sorted(set(fad_distance) | set(coa_distance) | set(acyl_distance))

        residue_rows = []
        for pos in all_positions:
            candidates = [
                x
                for x in (acyl_distance.get(pos), coa_distance.get(pos), fad_distance.get(pos))
                if x
            ]
            residue_name = candidates[0]["residue_name"]
            engineered = pos in set(item["engineered_uniprot_positions"])
            row = {
                "uniprot_position": pos,
                "residue_name": residue_name,
                "min_fad_distance_angstrom": round(fad_distance[pos]["distance"], 3)
                if pos in fad_distance
                else None,
                "min_coa_distance_angstrom": round(coa_distance[pos]["distance"], 3)
                if pos in coa_distance
                else None,
                "min_acyl_distance_angstrom": round(acyl_distance[pos]["distance"], 3)
                if pos in acyl_distance
                else None,
                "catalytic_base": pos == item["catalytic_base_uniprot"],
                "engineered_position": engineered,
                "interpretation_excluded": engineered,
            }
            for threshold in thresholds:
                suffix = str(threshold).replace(".", "p")
                row[f"fad_contact_{suffix}A"] = (
                    pos in fad_distance and fad_distance[pos]["distance"] <= threshold
                )
                row[f"coa_contact_{suffix}A"] = (
                    pos in coa_distance and coa_distance[pos]["distance"] <= threshold
                )
                row[f"acyl_contact_{suffix}A"] = (
                    pos in acyl_distance and acyl_distance[pos]["distance"] <= threshold
                )
            residue_rows.append(row)

            csv_rows.append(
                {
                    "group_id": group_id,
                    "pdb_id": pdb_id,
                    "uniprot_accession": accession,
                    "uniprot_position": pos,
                    "residue_name": residue_name,
                    "min_fad_distance_angstrom": row["min_fad_distance_angstrom"],
                    "min_coa_distance_angstrom": row["min_coa_distance_angstrom"],
                    "min_acyl_distance_angstrom": row["min_acyl_distance_angstrom"],
                    "fad_contact_4A": row["fad_contact_4p0A"],
                    "coa_contact_4A": row["coa_contact_4p0A"],
                    "acyl_contact_4A": row["acyl_contact_4p0A"],
                    "catalytic_base": row["catalytic_base"],
                    "engineered_position": engineered,
                    "interpretation_excluded": engineered,
                }
            )

        primary = config["contact_threshold_angstrom"]
        suffix = str(primary).replace(".", "p")
        groups.append(
            {
                "group_id": group_id,
                "pdb_id": pdb_id,
                "uniprot_accession": accession,
                "substrate_component": substrate_component,
                "substrate_auth_chain": item["substrate_auth_chain"],
                "cofactor_component": item["cofactor_component"],
                "cofactor_auth_chain": item["cofactor_auth_chain"],
                "structure_use": item["structure_use"],
                "catalytic_base_uniprot": item["catalytic_base_uniprot"],
                "engineered_uniprot_positions": item["engineered_uniprot_positions"],
                "structure_sequence_identity": max(identities.values()),
                "substrate_heavy_atom_count": len(substrate),
                "coa_heavy_atom_count": len(coa),
                "acyl_heavy_atom_count": len(acyl),
                "acyl_atom_ids": sorted(acyl_atom_ids),
                "fad_contact_positions_4A": sorted(
                    row["uniprot_position"] for row in residue_rows if row[f"fad_contact_{suffix}A"]
                ),
                "coa_contact_positions_4A": sorted(
                    row["uniprot_position"] for row in residue_rows if row[f"coa_contact_{suffix}A"]
                ),
                "acyl_contact_positions_4A": sorted(
                    row["uniprot_position"]
                    for row in residue_rows
                    if row[f"acyl_contact_{suffix}A"]
                ),
                "residues": residue_rows,
            }
        )

    result = {
        "schema_version": 1,
        "source_config_sha256": sha256_file(config_path),
        "source_function_sha256": sha256_file(function_path),
        "source_coordinate_manifest_sha256": sha256_file(coordinate_manifest_path),
        "primary_threshold_angstrom": config["contact_threshold_angstrom"],
        "sensitivity_thresholds_angstrom": config["sensitivity_thresholds_angstrom"],
        "groups": groups,
    }
    output_json.parent.mkdir(parents=True, exist_ok=True)
    output_json.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    _write_contact_csv(output_csv, csv_rows)
    return result


def validate_contacts(
    config_path: Path,
    function_path: Path,
    coordinate_manifest_path: Path,
    contact_path: Path,
) -> dict[str, Any]:
    config = json.loads(config_path.read_text(encoding="utf-8"))
    contacts = json.loads(contact_path.read_text(encoding="utf-8"))
    errors = []

    expected_hashes = {
        "source_config_sha256": sha256_file(config_path),
        "source_function_sha256": sha256_file(function_path),
        "source_coordinate_manifest_sha256": sha256_file(coordinate_manifest_path),
    }
    for key, expected in expected_hashes.items():
        if contacts.get(key) != expected:
            errors.append(f"{key} mismatch")

    group_map = {group["group_id"]: group for group in contacts.get("groups", [])}
    for group_id, cfg in config["groups"].items():
        group = group_map.get(group_id)
        if group is None:
            errors.append(f"{group_id}: missing contact result")
            continue
        if group["pdb_id"] != cfg["pdb_id"]:
            errors.append(f"{group_id}: unexpected PDB ID")
        if group["structure_sequence_identity"] < 0.85:
            errors.append(f"{group_id}: low structure-to-UniProt identity")
        if not group["acyl_contact_positions_4A"]:
            errors.append(f"{group_id}: no 4.0 Å acyl contacts")
        if not group["coa_contact_positions_4A"]:
            errors.append(f"{group_id}: no 4.0 Å CoA contacts")
        if not group["fad_contact_positions_4A"]:
            errors.append(f"{group_id}: no 4.0 Å FAD contacts")
        engineered = set(cfg["engineered_uniprot_positions"])
        for residue in group["residues"]:
            if residue["uniprot_position"] in engineered and not residue["interpretation_excluded"]:
                errors.append(f"{group_id}: engineered position was not excluded")

    return {
        "valid": not errors,
        "errors": errors,
        "group_count": len(group_map),
    }
