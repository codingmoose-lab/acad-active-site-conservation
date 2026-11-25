"""Reviewed UniProt selection and alignment-to-sequence residue positions."""
from __future__ import annotations

import csv
from collections import Counter
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

import requests
from Bio import AlignIO

from .availability_audit import UNIPROT_SEARCH
from .coordinate_contacts import _find_uniprot_entry
from .uniprot_acquisition import _matches_group_name, _protein_name
from .file_tables import read_json, checksum, write_csv

GROUPS = ("SCAD", "MCAD", "LCAD", "IVD")
POSITIONS = (118, 123, 396)


def alignment_positions(root: Path, output: Path) -> dict:
    alignment_path = root / "results/alignment/primary_aligned.fasta"
    records = list(AlignIO.read(alignment_path, "fasta"))
    metadata = read_json(root / "data/processed/primary_sequences.json")
    reps = read_json(root / "config/structure_representatives.json")["groups"]
    functions = read_json(root / "data/acquired/functions.json")
    expected = read_json(root / "results/summary/key_results.json")
    if len(records) != expected["sequence_count"] or len(records) != len(metadata["records"]):
        raise ValueError("Alignment sequence count differs from processed sequence records")
    if len({len(record.seq) for record in records}) != 1:
        raise ValueError("Aligned sequences have unequal lengths")
    sequence_length = len(records[0].seq)
    if sequence_length != expected["alignment_length"]:
        raise ValueError("Alignment length differs from the saved sequence results")
    aligned = {record.id: record for record in records}
    sequences = {}
    rows = []
    for entry in metadata["records"]:
        accession = entry["accession"]
        group = entry["group_id"]
        record = aligned[entry["sequence_id"]]
        uniprot = _find_uniprot_entry(functions, accession)["sequence"]
        position = entry["analysis_start_uniprot"] - 1
        column_positions = {}
        for column, aa in enumerate(str(record.seq).upper(), start=1):
            number = ""
            if aa != "-":
                position += 1
                number = position
                if position < 1 or position > len(uniprot) or uniprot[position - 1] != aa:
                    raise ValueError(f"UniProt residue differs at {accession}, alignment column {column}")
            column_positions[column] = number
            rows.append({"group_id": group, "accession": accession,
                         "sequence_id": entry["sequence_id"], "msa_position": column,
                         "uniprot_position": number, "residue": aa})
        if position != entry["analysis_end_uniprot"]:
            raise ValueError(f"Aligned residue count differs from processed sequence length for {accession}")
        sequences[accession] = (group, column_positions, record)
    write_csv(output / "msa_sequence_positions.csv", rows,
              ["group_id", "accession", "sequence_id", "msa_position", "uniprot_position", "residue"])
    representative_rows = []
    for column in range(1, sequence_length + 1):
        row = {"msa_position": column}
        for group in GROUPS:
            accession = reps[group]["uniprot_accession"]
            observed_group, position_map, record = sequences[accession]
            if observed_group != group:
                raise ValueError(f"Representative accession is not assigned to {group}")
            row[f"{group.lower()}_uniprot_position"] = position_map[column]
            row[f"{group.lower()}_residue"] = str(record.seq[column - 1]).upper()
        representative_rows.append(row)
    write_csv(output / "msa_to_uniprot_positions.csv", representative_rows,
              ["msa_position"] + [field for group in GROUPS for field in (
                  f"{group.lower()}_uniprot_position", f"{group.lower()}_residue")])
    with (root / "results/summary/acyl_pocket_positions.csv").open(newline="", encoding="utf-8") as handle:
        reported = {int(row["alignment_column"]): row for row in csv.DictReader(handle)}
    for col in POSITIONS:
        row = representative_rows[col - 1]
        for group in GROUPS:
            key = f"{group.lower()}_representative_uniprot_position"
            if int(row[f"{group.lower()}_uniprot_position"]) != int(reported[col][key]):
                raise ValueError(f"Representative residue position differs at {group}, MSA {col}")
    human_group, human_positions, _ = sequences["P16219"]
    if human_group != "SCAD":
        raise ValueError("Human P16219 is not present in the SCAD sequence set")
    return {"sequence_count": len(records), "alignment_length": sequence_length,
            "alignment_sha256": checksum(alignment_path),
            "representative_positions": {group: {str(col): int(representative_rows[col-1][f"{group.lower()}_uniprot_position"])
                                                   for col in POSITIONS} for group in GROUPS},
            "human_scad_positions": {str(col): int(human_positions[col]) for col in POSITIONS},
            "group_sequence_counts": dict(Counter(x["group_id"] for x in metadata["records"]))}


def reviewed_sequence_selection(root: Path, output: Path) -> dict:
    data = read_json(root / "data/acquired/functions.json")
    metadata = read_json(root / "data/processed/primary_sequences.json")
    rows = []
    for group in data["candidate_groups"]:
        name = group["group_id"]
        count = sum(item["group_id"] == name for item in metadata["records"])
        rows.append({"group_id": name, "query_result_count": group["query_result_count"],
                     "name_filter_entry_count": group["entry_count"],
                     "name_filter_excluded_count": group["excluded_entry_count"],
                     "analyzed_sequence_count": count})
        if name in GROUPS and count != group["entry_count"]:
            raise ValueError(f"Sequence selection differs from saved reviewed entry count: {name}")
    write_csv(output / "reviewed_uniprot_selection.csv", rows, list(rows[0]))
    return {"analyzed_sequence_count": sum(row["analyzed_sequence_count"] for row in rows if row["group_id"] in GROUPS)}


def search_reviewed_uniprot(root: Path, output: Path) -> dict:
    config = read_json(root / "config/candidates.json")
    selected = {r["accession"] for r in read_json(root / "data/processed/primary_sequences.json")["records"]}
    session = requests.Session()
    session.headers["User-Agent"] = "acad-active-site-conservation/0.1 (UniProtKB sequence selection)"
    rows, counts = [], {}
    for group in config["candidate_groups"]:
        if group["id"] not in GROUPS:
            continue
        query = f"({group['uniprot_query']}) AND (reviewed:true)"
        url, params = UNIPROT_SEARCH, {"query": query, "format": "json", "size": 500}
        seen, queried = set(), 0
        while url:
            response = session.get(url, params=params, timeout=65)
            response.raise_for_status()
            payload = response.json()
            queried += len(payload.get("results", []))
            for entry in payload.get("results", []):
                accession = entry.get("primaryAccession")
                if not accession or accession in seen:
                    continue
                seen.add(accession)
                name = _protein_name(entry)
                passes, reason = _matches_group_name(name, group)
                catalytic = any(item.get("commentType") == "CATALYTIC ACTIVITY" for item in entry.get("comments", []))
                rows.append({"group_id": group["id"], "accession": accession,
                             "protein_name": name or "", "passes_name_filter": passes,
                             "name_filter_result": reason, "has_catalytic_activity_comment": catalytic,
                             "in_analyzed_sequence_set": accession in selected})
            url, params = response.links.get("next", {}).get("url"), None
            if len(seen) > 10000:
                raise ValueError("Reviewed UniProt search exceeds configured maximum entry count")
        matching = [row for row in rows if row["group_id"] == group["id"] and row["passes_name_filter"]]
        counts[group["id"]] = {"query_result_count": queried,
                                "name_match_count": len(matching),
                                "not_in_analyzed_sequence_set": sum(not row["in_analyzed_sequence_set"] for row in matching),
                                "query": query}
    write_csv(output / "reviewed_uniprot_search.csv", rows,
              ["group_id", "accession", "protein_name", "passes_name_filter", "name_filter_result",
               "has_catalytic_activity_comment", "in_analyzed_sequence_set"])
    return {"accessed_utc": datetime.now(timezone.utc).isoformat(), "groups": counts}
