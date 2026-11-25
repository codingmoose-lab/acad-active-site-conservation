from __future__ import annotations

import json
import time
from dataclasses import dataclass
from pathlib import Path
from typing import Any

import requests

from .source_consistency import sha256_file

RCSB_ENTRY = "https://data.rcsb.org/rest/v1/core/entry/{pdb_id}"
RCSB_NONPOLYMER = "https://data.rcsb.org/rest/v1/core/nonpolymer_entity/{pdb_id}/{entity_id}"


@dataclass(frozen=True)
class PDBAcquireConfig:
    timeout_seconds: int = 45
    pause_seconds: float = 0.10
    max_attempts: int = 4
    retry_wait_seconds: float = 0.75


def _resolution(payload: dict[str, Any]) -> float | None:
    values = payload.get("rcsb_entry_info", {}).get("resolution_combined", [])
    if isinstance(values, list) and values:
        try:
            return float(values[0])
        except (TypeError, ValueError):
            return None
    return None


def summarize_entry(payload: dict[str, Any], pdb_id: str) -> dict[str, Any]:
    info = payload.get("rcsb_entry_info", {})
    exp = payload.get("exptl", [])
    ids = payload.get("rcsb_entry_container_identifiers", {})
    accession = payload.get("rcsb_accession_info", {})
    return {
        "pdb_id": pdb_id.upper(),
        "experimental_method": [x.get("method") for x in exp if x.get("method")],
        "structure_determination_methodology": info.get("structure_determination_methodology"),
        "resolution_angstrom": _resolution(payload),
        "deposit_date": accession.get("deposit_date"),
        "initial_release_date": accession.get("initial_release_date"),
        "polymer_entity_ids": ids.get("polymer_entity_ids", []),
        "nonpolymer_entity_ids": ids.get("non_polymer_entity_ids", []),
    }


def summarize_nonpolymer(payload: dict[str, Any], entity_id: str) -> dict[str, Any]:
    entity = payload.get("pdbx_entity_nonpoly", {})
    comp = payload.get("rcsb_nonpolymer_entity", {})
    ids = payload.get("rcsb_nonpolymer_entity_container_identifiers", {})
    return {
        "entity_id": entity_id,
        "component_id": entity.get("comp_id") or ids.get("nonpolymer_comp_id"),
        "name": entity.get("name"),
        "formula_weight": comp.get("formula_weight"),
    }


def _get_json(
    session: requests.Session,
    url: str,
    cfg: PDBAcquireConfig,
    *,
    allow_not_found: bool = False,
) -> dict[str, Any] | None:
    last_error: Exception | None = None
    for attempt in range(1, cfg.max_attempts + 1):
        try:
            response = session.get(url, timeout=cfg.timeout_seconds)
            if response.status_code == 404 and allow_not_found:
                return None
            if response.status_code == 429 or response.status_code >= 500:
                response.raise_for_status()
            response.raise_for_status()
            return response.json()
        except (requests.RequestException, ValueError) as exc:
            last_error = exc
            if attempt == cfg.max_attempts:
                break
            time.sleep(cfg.retry_wait_seconds * attempt)
    assert last_error is not None
    raise last_error


def acquire_structures(
    function_path: Path,
    output_path: Path,
    additions_path: Path | None = None,
    cfg: PDBAcquireConfig | None = None,
) -> dict[str, Any]:
    cfg = cfg or PDBAcquireConfig()
    function_sha256 = sha256_file(function_path)
    functions = json.loads(function_path.read_text(encoding="utf-8"))
    additions: dict[str, Any] = {}
    additions_sha256 = None
    if additions_path is not None:
        additions_sha256 = sha256_file(additions_path)
        additions = json.loads(additions_path.read_text(encoding="utf-8")).get("groups", {})

    groups_to_function_pdb: dict[str, set[str]] = {}
    optional_additions: dict[str, list[dict[str, Any]]] = {}
    for group in functions["candidate_groups"]:
        group_id = group["group_id"]
        ids: set[str] = set()
        for entry in group["entries"]:
            ids.update(str(x).upper() for x in entry.get("pdb_ids", []))
        groups_to_function_pdb[group_id] = ids
        optional_additions[group_id] = list(additions.get(group_id, []))

    session = requests.Session()
    session.headers.update(
        {"User-Agent": "acad-active-site-conservation/0.4 (RCSB structure acquisition)"}
    )

    structures: dict[str, dict[str, Any]] = {}
    all_function_pdb_ids = sorted(
        set().union(*groups_to_function_pdb.values()) if groups_to_function_pdb else set()
    )
    for pdb_id in all_function_pdb_ids:
        payload = _get_json(session, RCSB_ENTRY.format(pdb_id=pdb_id), cfg)
        assert payload is not None
        item = summarize_entry(payload, pdb_id)
        item["ligands"] = []
        for entity_id in item["nonpolymer_entity_ids"]:
            ligand_payload = _get_json(
                session,
                RCSB_NONPOLYMER.format(pdb_id=pdb_id, entity_id=entity_id),
                cfg,
            )
            assert ligand_payload is not None
            item["ligands"].append(summarize_nonpolymer(ligand_payload, entity_id))
            time.sleep(cfg.pause_seconds)
        structures[pdb_id] = item
        time.sleep(cfg.pause_seconds)

    available_additions: dict[str, list[str]] = {}
    unavailable_additions: dict[str, list[dict[str, Any]]] = {}
    for group_id, items in optional_additions.items():
        for item in items:
            pdb_id = str(item.get("pdb_id", "")).upper().strip()
            if not pdb_id or pdb_id in structures:
                continue
            payload = _get_json(
                session,
                RCSB_ENTRY.format(pdb_id=pdb_id),
                cfg,
                allow_not_found=not bool(item.get("required", False)),
            )
            if payload is None:
                unavailable_additions.setdefault(group_id, []).append(
                    {
                        "pdb_id": pdb_id,
                        "publication": item.get("publication"),
                        "doi": item.get("doi"),
                        "reported_status": item.get("reported_status"),
                        "reported_ligand": item.get("reported_ligand"),
                        "reason": "not_available_from_rcsb_data_api",
                    }
                )
                continue
            structure = summarize_entry(payload, pdb_id)
            structure["ligands"] = []
            for entity_id in structure["nonpolymer_entity_ids"]:
                ligand_payload = _get_json(
                    session,
                    RCSB_NONPOLYMER.format(pdb_id=pdb_id, entity_id=entity_id),
                    cfg,
                )
                assert ligand_payload is not None
                structure["ligands"].append(summarize_nonpolymer(ligand_payload, entity_id))
                time.sleep(cfg.pause_seconds)
            structures[pdb_id] = structure
            available_additions.setdefault(group_id, []).append(pdb_id)
            time.sleep(cfg.pause_seconds)

    groups = []
    for group_id, function_ids in groups_to_function_pdb.items():
        added_ids = set(available_additions.get(group_id, []))
        all_ids = function_ids | added_ids
        groups.append(
            {
                "group_id": group_id,
                "pdb_count": len(all_ids),
                "pdb_ids": sorted(all_ids),
                "function_pdb_ids": sorted(function_ids),
                "added_pdb_ids": sorted(added_ids),
                "unavailable_reported_structures": unavailable_additions.get(group_id, []),
            }
        )

    result = {
        "schema_version": 3,
        "source": "RCSB PDB Data API",
        "source_function_sha256": function_sha256,
        "source_structure_additions_sha256": additions_sha256,
        "candidate_groups": groups,
        "structures": structures,
    }
    output_path.parent.mkdir(parents=True, exist_ok=True)
    temporary = output_path.with_suffix(output_path.suffix + ".tmp")
    temporary.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    temporary.replace(output_path)
    return result
