from __future__ import annotations

import json
import time
from dataclasses import dataclass
from pathlib import Path
from typing import Any

import requests

UNIPROT_SEARCH = "https://rest.uniprot.org/uniprotkb/search"
UNIPROT_ENTRY = "https://rest.uniprot.org/uniprotkb/{accession}.json"
EXPECTED_PROTEIN_FAMILY = "acyl-CoA dehydrogenase"


@dataclass(frozen=True)
class AuditConfig:
    timeout_seconds: int = 30
    pause_seconds: float = 0.15


def load_candidates(path: Path) -> dict[str, Any]:
    data = json.loads(path.read_text(encoding="utf-8"))
    if data.get("protein_family") != EXPECTED_PROTEIN_FAMILY:
        raise ValueError("Unexpected protein family")
    if not data.get("candidate_groups"):
        raise ValueError("No candidate groups configured")
    return data


def _get_json(
    session: requests.Session,
    url: str,
    *,
    params: dict[str, str] | None,
    timeout: int,
) -> dict[str, Any]:
    response = session.get(url, params=params, timeout=timeout)
    response.raise_for_status()
    return response.json()


def reviewed_count(session: requests.Session, query: str, timeout: int) -> int:
    params = {
        "query": f"({query}) AND (reviewed:true)",
        "format": "json",
        "size": "0",
    }
    response = session.get(UNIPROT_SEARCH, params=params, timeout=timeout)
    response.raise_for_status()
    return int(response.headers.get("x-total-results", "0"))


def summarize_entry(payload: dict[str, Any]) -> dict[str, Any]:
    comments = payload.get("comments", [])
    features = payload.get("features", [])
    refs = payload.get("references", [])
    xrefs = payload.get("uniProtKBCrossReferences", [])

    catalytic = [c for c in comments if c.get("commentType") == "CATALYTIC ACTIVITY"]
    cofactor = [c for c in comments if c.get("commentType") == "COFACTOR"]
    kinetics = [c for c in comments if c.get("commentType") == "BIOPHYSICOCHEMICAL PROPERTIES"]
    binding = [f for f in features if f.get("type") in {"Binding site", "Active site"}]
    pdb_ids = sorted({x.get("id", "") for x in xrefs if x.get("database") == "PDB" and x.get("id")})

    return {
        "accession": payload.get("primaryAccession"),
        "reviewed_entry_type": payload.get("entryType"),
        "sequence_length": payload.get("sequence", {}).get("length"),
        "catalytic_activity_comment_count": len(catalytic),
        "cofactor_comment_count": len(cofactor),
        "kinetics_comment_count": len(kinetics),
        "binding_or_active_feature_count": len(binding),
        "reference_count": len(refs),
        "pdb_ids": pdb_ids,
        "pdb_count": len(pdb_ids),
    }


def audit(
    config_path: Path,
    output_dir: Path,
    cfg: AuditConfig | None = None,
) -> dict[str, Any]:
    cfg = cfg or AuditConfig()
    config = load_candidates(config_path)
    output_dir.mkdir(parents=True, exist_ok=True)
    session = requests.Session()
    session.headers.update(
        {"User-Agent": "acad-active-site-conservation/0.1 (ACAD data acquisition)"}
    )

    groups: list[dict[str, Any]] = []
    for group in config["candidate_groups"]:
        item: dict[str, Any] = {
            "group_id": group["id"],
            "uniprot_query": group["uniprot_query"],
            "reviewed_query_count": reviewed_count(
                session,
                group["uniprot_query"],
                cfg.timeout_seconds,
            ),
            "seed_entries": [],
        }
        for accession in group.get("seed_accessions", []):
            payload = _get_json(
                session,
                UNIPROT_ENTRY.format(accession=accession),
                params=None,
                timeout=cfg.timeout_seconds,
            )
            item["seed_entries"].append(summarize_entry(payload))
            time.sleep(cfg.pause_seconds)
        groups.append(item)

    result = {
        "schema_version": 1,
        "purpose": "Reviewed UniProt and PDB availability for configured ACAD groups",
        "candidate_groups": groups,
        "rules": config["rules"],
    }
    (output_dir / "candidate_availability.json").write_text(
        json.dumps(result, indent=2, sort_keys=True) + "\n",
        encoding="utf-8",
    )
    return result


def compact_lines(result: dict[str, Any]) -> list[str]:
    lines = []
    for group in result["candidate_groups"]:
        seeds = group["seed_entries"]
        pdb_total = sum(s["pdb_count"] for s in seeds)
        refs_total = sum(s["reference_count"] for s in seeds)
        lines.append(
            f"{group['group_id']}: reviewed_query_count={group['reviewed_query_count']} "
            f"seed_entries={len(seeds)} seed_pdb_links={pdb_total} "
            f"seed_references={refs_total}"
        )
    return lines
