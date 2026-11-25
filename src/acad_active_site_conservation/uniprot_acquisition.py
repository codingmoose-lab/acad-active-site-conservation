from __future__ import annotations

import json
import time
from dataclasses import dataclass
from pathlib import Path
from typing import Any

import requests

from .availability_audit import UNIPROT_SEARCH, load_candidates


@dataclass(frozen=True)
class UniProtAcquireConfig:
    timeout_seconds: int = 45
    pause_seconds: float = 0.15
    page_size: int = 500


def _text(value: Any) -> str | None:
    if isinstance(value, str):
        return value
    if isinstance(value, dict):
        for key in ("value", "fullName", "shortName"):
            if isinstance(value.get(key), str):
                return value[key]
    return None


def _protein_name(entry: dict[str, Any]) -> str | None:
    desc = entry.get("proteinDescription", {})
    recommended = desc.get("recommendedName", {})
    name = _text(recommended.get("fullName"))
    if name:
        return name
    for submitted in desc.get("submissionNames", []):
        name = _text(submitted.get("fullName"))
        if name:
            return name
    return None


def _normalize_name(value: str | None) -> str:
    if not value:
        return ""
    return " ".join(value.casefold().replace("‑", "-").split())


def _matches_group_name(protein_name: str | None, group: dict[str, Any]) -> tuple[bool, str]:
    normalized = _normalize_name(protein_name)
    required = [_normalize_name(x) for x in group.get("recommended_name_contains", [])]
    excluded = [_normalize_name(x) for x in group.get("recommended_name_excludes", [])]
    if not normalized:
        return False, "missing_recommended_name"
    if required and not all(term in normalized for term in required):
        return False, "recommended_name_mismatch"
    if any(term in normalized for term in excluded):
        return False, "recommended_name_excluded"
    return True, "retained"


def _reaction_text(comment: dict[str, Any]) -> list[dict[str, Any]]:
    reaction = comment.get("reaction")
    if reaction is None:
        return []
    reactions = reaction if isinstance(reaction, list) else [reaction]
    out = []
    for item in reactions:
        if isinstance(item, str):
            out.append({"name": item, "reaction_cross_references": [], "support": []})
            continue
        if not isinstance(item, dict):
            continue
        out.append(
            {
                "name": _text(item.get("name")),
                "reaction_cross_references": item.get("reactionCrossReferences", []),
                "support": item.get("evidences", []),
            }
        )
    return out


def _references(entry: dict[str, Any]) -> list[dict[str, Any]]:
    result = []
    for ref in entry.get("references", []):
        citation = ref.get("citation", {})
        result.append(
            {
                "citation_type": citation.get("citationType"),
                "title": citation.get("title"),
                "publication_date": citation.get("publicationDate"),
                "authors": citation.get("authors", []),
                "citation_cross_references": citation.get("citationCrossReferences", []),
                "reference_positions": ref.get("referencePositions", []),
                "reference_comments": ref.get("referenceComments", []),
            }
        )
    return result


def summarize_uniprot_entry(entry: dict[str, Any], group_id: str) -> dict[str, Any]:
    comments = entry.get("comments", [])
    catalytic = [c for c in comments if c.get("commentType") == "CATALYTIC ACTIVITY"]
    kinetics = [c for c in comments if c.get("commentType") == "BIOPHYSICOCHEMICAL PROPERTIES"]
    cofactors = [c for c in comments if c.get("commentType") == "COFACTOR"]
    xrefs = entry.get("uniProtKBCrossReferences", [])
    pdb_ids = sorted({x.get("id") for x in xrefs if x.get("database") == "PDB" and x.get("id")})
    organism = entry.get("organism", {})
    return {
        "group_id": group_id,
        "accession": entry.get("primaryAccession"),
        "entry_id": entry.get("uniProtkbId"),
        "entry_type": entry.get("entryType"),
        "protein_name": _protein_name(entry),
        "organism": {
            "scientific_name": organism.get("scientificName"),
            "common_name": organism.get("commonName"),
            "taxon_id": organism.get("taxonId"),
            "lineage": organism.get("lineage", []),
        },
        "sequence": entry.get("sequence", {}).get("value"),
        "sequence_length": entry.get("sequence", {}).get("length"),
        "catalytic_activity": [item for comment in catalytic for item in _reaction_text(comment)],
        "cofactor_comments": cofactors,
        "kinetics_comments": kinetics,
        "binding_and_active_sites": [
            feature
            for feature in entry.get("features", [])
            if feature.get("type") in {"Binding site", "Active site"}
        ],
        "pdb_ids": pdb_ids,
        "references": _references(entry),
    }


def _accession_membership(groups: list[dict[str, Any]]) -> dict[str, list[str]]:
    membership: dict[str, list[str]] = {}
    for group in groups:
        for entry in group["entries"]:
            accession = entry.get("accession")
            if accession:
                membership.setdefault(accession, []).append(group["group_id"])
    return {k: sorted(v) for k, v in membership.items() if len(set(v)) > 1}


def acquire_functions(
    config_path: Path,
    output_path: Path,
    cfg: UniProtAcquireConfig | None = None,
) -> dict[str, Any]:
    cfg = cfg or UniProtAcquireConfig()
    config = load_candidates(config_path)
    session = requests.Session()
    session.headers.update(
        {"User-Agent": "acad-active-site-conservation/0.3 (UniProt function acquisition)"}
    )

    groups = []
    for group in config["candidate_groups"]:
        params = {
            "query": f"({group['uniprot_query']}) AND (reviewed:true)",
            "format": "json",
            "size": str(cfg.page_size),
        }
        response = session.get(UNIPROT_SEARCH, params=params, timeout=cfg.timeout_seconds)
        response.raise_for_status()
        payload = response.json()
        retained = []
        excluded = []
        for raw_entry in payload.get("results", []):
            item = summarize_uniprot_entry(raw_entry, group["id"])
            keep, reason = _matches_group_name(item.get("protein_name"), group)
            if keep:
                retained.append(item)
            else:
                excluded.append(
                    {
                        "accession": item.get("accession"),
                        "entry_id": item.get("entry_id"),
                        "protein_name": item.get("protein_name"),
                        "sequence_length": item.get("sequence_length"),
                        "pdb_ids": item.get("pdb_ids", []),
                        "reason": reason,
                    }
                )
        groups.append(
            {
                "group_id": group["id"],
                "query": group["uniprot_query"],
                "query_result_count": len(payload.get("results", [])),
                "entry_count": len(retained),
                "excluded_entry_count": len(excluded),
                "entries": retained,
                "excluded_entries": excluded,
            }
        )
        time.sleep(cfg.pause_seconds)

    overlaps = _accession_membership(groups)
    result = {
        "schema_version": 2,
        "source": "UniProtKB reviewed entries",
        "candidate_groups": groups,
        "cross_group_accessions": overlaps,
    }
    output_path.parent.mkdir(parents=True, exist_ok=True)
    output_path.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    if overlaps:
        raise ValueError(f"Retained accessions occur in multiple ACAD groups: {overlaps}")
    return result
