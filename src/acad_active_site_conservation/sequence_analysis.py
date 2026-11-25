from __future__ import annotations

import hashlib
import json
import math
import random
import shutil
import subprocess
import time
from collections import Counter
from collections.abc import Iterable
from dataclasses import dataclass
from pathlib import Path
from typing import Any

import numpy as np
import requests
from Bio import AlignIO, SeqIO
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord
from scipy.stats import kruskal, mannwhitneyu

UNIPROT_ENTRY = "https://rest.uniprot.org/uniprotkb/{accession}.json"
AA20 = tuple("ACDEFGHIKLMNPQRSTVWY")
AA_INDEX = {aa: i for i, aa in enumerate(AA20)}


@dataclass(frozen=True)
class BoundaryAcquireConfig:
    timeout_seconds: int = 45
    pause_seconds: float = 0.08
    retries: int = 4


def sha256_path(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def _exact_value(value: Any) -> int | None:
    if not isinstance(value, dict):
        return None
    if value.get("modifier") not in (None, "EXACT"):
        return None
    raw = value.get("value")
    return raw if isinstance(raw, int) else None


def extract_analysis_boundary(entry: dict[str, Any]) -> dict[str, Any]:
    sequence = entry.get("sequence", {}).get("value", "")
    length = len(sequence)
    exact_transit = []
    for feature in entry.get("features", []):
        if feature.get("type") != "Transit peptide":
            continue
        location = feature.get("location", {})
        start = _exact_value(location.get("start"))
        end = _exact_value(location.get("end"))
        if start == 1 and isinstance(end, int) and 1 <= end < length:
            exact_transit.append(
                {
                    "start": start,
                    "end": end,
                    "description": feature.get("description"),
                }
            )
    if len(exact_transit) == 1:
        feature = exact_transit[0]
        return {
            "analysis_start_uniprot": feature["end"] + 1,
            "analysis_end_uniprot": length,
            "boundary_source": "exact_transit_peptide",
            "transit_peptide": feature,
            "manual_boundary_check": False,
        }
    return {
        "analysis_start_uniprot": 1,
        "analysis_end_uniprot": length,
        "boundary_source": "full_sequence_no_single_exact_transit_peptide",
        "transit_peptide": None,
        "manual_boundary_check": True,
    }


def _get_json(session: requests.Session, url: str, cfg: BoundaryAcquireConfig) -> dict[str, Any]:
    last_error: Exception | None = None
    for attempt in range(cfg.retries):
        try:
            response = session.get(url, timeout=cfg.timeout_seconds)
            response.raise_for_status()
            return response.json()
        except requests.RequestException as exc:
            last_error = exc
            if attempt + 1 < cfg.retries:
                time.sleep(0.6 * (attempt + 1))
    assert last_error is not None
    raise last_error


def acquire_sequence_boundaries(
    function_path: Path,
    config_path: Path,
    output_path: Path,
    cfg: BoundaryAcquireConfig | None = None,
) -> dict[str, Any]:
    cfg = cfg or BoundaryAcquireConfig()
    functions = json.loads(function_path.read_text(encoding="utf-8"))
    config = json.loads(config_path.read_text(encoding="utf-8"))
    primary = set(config["primary_groups"])
    source_entries = [
        entry
        for group in functions["candidate_groups"]
        if group["group_id"] in primary
        for entry in group["entries"]
    ]
    session = requests.Session()
    session.headers.update({"User-Agent": "acad-active-site-conservation/0.4"})
    records = []
    for source in source_entries:
        accession = source["accession"]
        raw = _get_json(session, UNIPROT_ENTRY.format(accession=accession), cfg)
        current_sequence = raw.get("sequence", {}).get("value", "")
        if current_sequence != source.get("sequence"):
            raise ValueError(f"UniProt sequence changed for {accession}")
        boundary = extract_analysis_boundary(raw)
        records.append(
            {
                "group_id": source["group_id"],
                "accession": accession,
                "protein_name": source["protein_name"],
                "organism": source.get("organism", {}),
                "sequence_length": len(current_sequence),
                **boundary,
            }
        )
        time.sleep(cfg.pause_seconds)
    result = {
        "schema_version": 1,
        "source_function_sha256": sha256_path(function_path),
        "record_count": len(records),
        "manual_boundary_check_required": any(x["manual_boundary_check"] for x in records),
        "records": records,
    }
    output_path.parent.mkdir(parents=True, exist_ok=True)
    output_path.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    return result


def prepare_analysis_sequences(
    function_path: Path,
    boundary_path: Path,
    config_path: Path,
    fasta_path: Path,
    metadata_path: Path,
) -> dict[str, Any]:
    functions = json.loads(function_path.read_text(encoding="utf-8"))
    boundaries = json.loads(boundary_path.read_text(encoding="utf-8"))
    config = json.loads(config_path.read_text(encoding="utf-8"))
    if boundaries["source_function_sha256"] != sha256_path(function_path):
        raise ValueError("Sequence-boundary file does not match the current function file")
    primary = set(config["primary_groups"])
    by_accession = {
        entry["accession"]: entry
        for group in functions["candidate_groups"]
        if group["group_id"] in primary
        for entry in group["entries"]
    }
    records = []
    metadata = []
    seen_ids: set[str] = set()
    for boundary in boundaries["records"]:
        source = by_accession[boundary["accession"]]
        start = boundary["analysis_start_uniprot"]
        end = boundary["analysis_end_uniprot"]
        sequence = source["sequence"][start - 1 : end]
        seq_id = f"{source['group_id']}__{source['accession']}"
        if seq_id in seen_ids:
            raise ValueError(f"Duplicate sequence identifier: {seq_id}")
        seen_ids.add(seq_id)
        records.append(SeqRecord(Seq(sequence), id=seq_id, description=""))
        metadata.append(
            {
                "sequence_id": seq_id,
                "group_id": source["group_id"],
                "accession": source["accession"],
                "protein_name": source["protein_name"],
                "organism": source.get("organism", {}),
                "full_length": len(source["sequence"]),
                "analysis_start_uniprot": start,
                "analysis_end_uniprot": end,
                "analysis_length": len(sequence),
                "boundary_source": boundary["boundary_source"],
                "manual_boundary_check": boundary["manual_boundary_check"],
            }
        )
    if len(records) != config["expected_sequence_count"]:
        raise ValueError(
            f"Expected {config['expected_sequence_count']} sequences, found {len(records)}"
        )
    fasta_path.parent.mkdir(parents=True, exist_ok=True)
    SeqIO.write(records, fasta_path, "fasta")
    result = {
        "schema_version": 1,
        "source_function_sha256": sha256_path(function_path),
        "source_boundary_sha256": sha256_path(boundary_path),
        "record_count": len(records),
        "manual_boundary_check_required": any(x["manual_boundary_check"] for x in metadata),
        "records": metadata,
    }
    metadata_path.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    return result


def find_executable(names: Iterable[str]) -> str | None:
    for name in names:
        path = shutil.which(name)
        if path:
            return path
    return None


def run_mafft(input_path: Path, output_path: Path, log_path: Path) -> dict[str, Any]:
    executable = find_executable(["mafft"])
    if not executable:
        raise FileNotFoundError("MAFFT executable not found")
    command = [executable, "--localpair", "--maxiterate", "1000", str(input_path)]
    proc = subprocess.run(command, capture_output=True, text=True, check=False)
    log_path.parent.mkdir(parents=True, exist_ok=True)
    log_path.write_text(proc.stderr, encoding="utf-8")
    if proc.returncode != 0:
        raise RuntimeError(f"MAFFT failed with exit code {proc.returncode}")
    output_path.write_text(proc.stdout, encoding="utf-8")
    alignment = AlignIO.read(output_path, "fasta")
    return {
        "executable": executable,
        "command": command,
        "record_count": len(alignment),
        "alignment_length": alignment.get_alignment_length(),
        "output_sha256": sha256_path(output_path),
    }


def run_iqtree(alignment_path: Path, output_dir: Path, seed: int) -> dict[str, Any]:
    executable = find_executable(["iqtree3", "iqtree2", "iqtree"])
    if not executable:
        raise FileNotFoundError("IQ-TREE executable not found")
    output_dir.mkdir(parents=True, exist_ok=True)
    prefix = output_dir / "primary"
    command = [
        executable,
        "-s",
        str(alignment_path),
        "-m",
        "MFP",
        "-B",
        "1000",
        "-T",
        "1",
        "-seed",
        str(seed),
        "--prefix",
        str(prefix),
        "-redo",
    ]
    proc = subprocess.run(command, capture_output=True, text=True, check=False)
    (output_dir / "primary.stdout.txt").write_text(proc.stdout, encoding="utf-8")
    (output_dir / "primary.stderr.txt").write_text(proc.stderr, encoding="utf-8")
    if proc.returncode != 0:
        detail = (proc.stderr or proc.stdout).strip()
        tail = "\n".join(detail.splitlines()[-20:])
        raise RuntimeError(f"IQ-TREE failed with exit code {proc.returncode}\n{tail}")
    treefile = Path(str(prefix) + ".treefile")
    if not treefile.is_file():
        raise FileNotFoundError("IQ-TREE treefile was not created")
    return {
        "executable": executable,
        "command": command,
        "treefile": str(treefile),
        "tree_sha256": sha256_path(treefile),
    }


def normalized_conservation(symbols: Iterable[str]) -> float | None:
    residues = [x.upper() for x in symbols if x.upper() in AA_INDEX]
    if not residues:
        return None
    counts = Counter(residues)
    n = len(residues)
    entropy = -sum((c / n) * math.log(c / n) for c in counts.values())
    return 1.0 - entropy / math.log(20.0)


def _distribution(symbols: Iterable[str]) -> np.ndarray:
    counts = np.zeros(len(AA20), dtype=float)
    for symbol in symbols:
        idx = AA_INDEX.get(symbol.upper())
        if idx is not None:
            counts[idx] += 1.0
    if counts.sum() > 0:
        counts /= counts.sum()
    return counts


def _entropy_distribution(p: np.ndarray) -> float:
    q = p[p > 0]
    return float(-(q * np.log(q)).sum()) if len(q) else 0.0


def generalized_js(group_symbols: list[list[str]]) -> float:
    distributions = [_distribution(x) for x in group_symbols]
    distributions = [x for x in distributions if x.sum() > 0]
    if len(distributions) < 2:
        return 0.0
    mixture = np.mean(distributions, axis=0)
    raw = _entropy_distribution(mixture) - float(
        np.mean([_entropy_distribution(x) for x in distributions])
    )
    maximum = math.log(len(distributions))
    return max(0.0, min(1.0, raw / maximum)) if maximum > 0 else 0.0


def dominant_residue(symbols: Iterable[str]) -> tuple[str | None, float]:
    residues = [x.upper() for x in symbols if x.upper() in AA_INDEX]
    if not residues:
        return None, 0.0
    counts = Counter(residues)
    residue, count = min(counts.items(), key=lambda x: (-x[1], x[0]))
    return residue, count / len(residues)


def alignment_position_map(aligned_sequence: str, start_uniprot: int) -> dict[int, int]:
    mapping: dict[int, int] = {}
    pos = start_uniprot - 1
    for column, symbol in enumerate(aligned_sequence, start=1):
        if symbol != "-":
            pos += 1
            mapping[pos] = column
    return mapping


def _contact_column_sets(
    alignment,
    metadata: dict[str, Any],
    contacts: dict[str, Any],
) -> dict[str, dict[int, int]]:
    meta_by_accession = {x["accession"]: x for x in metadata["records"]}
    aln_by_id = {record.id: str(record.seq) for record in alignment}
    support = {"fad": Counter(), "coa": Counter(), "acyl": Counter()}
    for group in contacts["groups"]:
        accession = group["uniprot_accession"]
        meta = meta_by_accession[accession]
        sequence_id = meta["sequence_id"]
        position_map = alignment_position_map(
            aln_by_id[sequence_id], meta["analysis_start_uniprot"]
        )
        for label, key in (
            ("fad", "fad_contact_positions_4A"),
            ("coa", "coa_contact_positions_4A"),
            ("acyl", "acyl_contact_positions_4A"),
        ):
            for position in group[key]:
                column = position_map.get(position)
                if column is not None:
                    support[label][column] += 1
    return {label: dict(counter) for label, counter in support.items()}


def _class_for_column(column: int, support: dict[str, dict[int, int]]) -> str:
    if support["acyl"].get(column, 0):
        return "acyl"
    if support["coa"].get(column, 0):
        return "coa"
    if support["fad"].get(column, 0):
        return "fad"
    return "other"


def _bh_adjust(pvalues: list[float]) -> list[float]:
    n = len(pvalues)
    order = sorted(range(n), key=lambda i: pvalues[i])
    adjusted = [1.0] * n
    running = 1.0
    for rank_index in range(n - 1, -1, -1):
        idx = order[rank_index]
        rank = rank_index + 1
        value = min(1.0, pvalues[idx] * n / rank)
        running = min(running, value)
        adjusted[idx] = running
    return adjusted


def _bootstrap_median_difference(
    x: list[float], y: list[float], replicates: int, seed: int
) -> tuple[float, float]:
    rng = random.Random(seed)
    diffs = []
    for _ in range(replicates):
        bx = [x[rng.randrange(len(x))] for _ in range(len(x))]
        by = [y[rng.randrange(len(y))] for _ in range(len(y))]
        diffs.append(float(np.median(bx) - np.median(by)))
    return float(np.quantile(diffs, 0.025)), float(np.quantile(diffs, 0.975))


def measure_conservation(
    alignment_path: Path,
    metadata_path: Path,
    contact_path: Path,
    config_path: Path,
    output_dir: Path,
) -> dict[str, Any]:
    alignment = AlignIO.read(alignment_path, "fasta")
    metadata = json.loads(metadata_path.read_text(encoding="utf-8"))
    contacts = json.loads(contact_path.read_text(encoding="utf-8"))
    config = json.loads(config_path.read_text(encoding="utf-8"))
    group_by_id = {x["sequence_id"]: x["group_id"] for x in metadata["records"]}
    groups = config["primary_groups"]
    support = _contact_column_sets(alignment, metadata, contacts)
    rows = []
    max_gap = config["alignment"]["max_gap_fraction"]
    for column in range(1, alignment.get_alignment_length() + 1):
        symbols = [str(record.seq[column - 1]).upper() for record in alignment]
        gap_fraction = sum(x == "-" for x in symbols) / len(symbols)
        group_stats = {}
        for group_id in groups:
            values = [
                symbol
                for record, symbol in zip(alignment, symbols)
                if group_by_id[record.id] == group_id
            ]
            dominant, frequency = dominant_residue(values)
            group_stats[group_id] = {
                "conservation": normalized_conservation(values),
                "dominant_residue": dominant,
                "dominant_frequency": frequency,
            }
        rows.append(
            {
                "alignment_column": column,
                "gap_fraction": gap_fraction,
                "primary_column": gap_fraction <= max_gap,
                "conservation": normalized_conservation(symbols),
                "structural_class": _class_for_column(column, support),
                "fad_support": support["fad"].get(column, 0),
                "coa_support": support["coa"].get(column, 0),
                "acyl_support": support["acyl"].get(column, 0),
                "groups": group_stats,
            }
        )
    primary = [x for x in rows if x["primary_column"] and x["conservation"] is not None]
    by_class = {
        label: [x["conservation"] for x in primary if x["structural_class"] == label]
        for label in ("acyl", "coa", "fad", "other")
    }
    if any(len(values) == 0 for values in by_class.values()):
        raise ValueError(f"Empty structural class: { {k: len(v) for k, v in by_class.items()} }")
    kw = kruskal(*(by_class[label] for label in ("acyl", "coa", "fad", "other")))
    comparisons = []
    pvalues = []
    stats_cfg = config["conservation"]
    for index, pair in enumerate(stats_cfg["pairwise_comparisons"]):
        left, right = pair
        x, y = by_class[left], by_class[right]
        test = mannwhitneyu(x, y, alternative="two-sided")
        ci_low, ci_high = _bootstrap_median_difference(
            x,
            y,
            stats_cfg["bootstrap_replicates"],
            stats_cfg["random_seed"] + index,
        )
        pvalues.append(float(test.pvalue))
        comparisons.append(
            {
                "left": left,
                "right": right,
                "n_left": len(x),
                "n_right": len(y),
                "median_left": float(np.median(x)),
                "median_right": float(np.median(y)),
                "median_difference": float(np.median(x) - np.median(y)),
                "bootstrap_ci95": [ci_low, ci_high],
                "mannwhitney_u": float(test.statistic),
                "p_value": float(test.pvalue),
            }
        )
    adjusted = _bh_adjust(pvalues)
    for item, value in zip(comparisons, adjusted):
        item["bh_adjusted_p"] = value
    result = {
        "schema_version": 1,
        "source_alignment_sha256": sha256_path(alignment_path),
        "source_metadata_sha256": sha256_path(metadata_path),
        "source_contacts_sha256": sha256_path(contact_path),
        "alignment_length": alignment.get_alignment_length(),
        "primary_column_count": len(primary),
        "class_counts": {k: len(v) for k, v in by_class.items()},
        "class_medians": {k: float(np.median(v)) for k, v in by_class.items()},
        "kruskal_wallis": {"statistic": float(kw.statistic), "p_value": float(kw.pvalue)},
        "pairwise": comparisons,
        "columns": rows,
    }
    output_dir.mkdir(parents=True, exist_ok=True)
    (output_dir / "residue_conservation.json").write_text(
        json.dumps(result, indent=2, sort_keys=True) + "\n", encoding="utf-8"
    )
    return result


def rank_subfamily_positions(
    conservation_path: Path,
    alignment_path: Path,
    metadata_path: Path,
    config_path: Path,
    output_path: Path,
) -> dict[str, Any]:
    conservation = json.loads(conservation_path.read_text(encoding="utf-8"))
    alignment = AlignIO.read(alignment_path, "fasta")
    metadata = json.loads(metadata_path.read_text(encoding="utf-8"))
    config = json.loads(config_path.read_text(encoding="utf-8"))
    group_by_id = {x["sequence_id"]: x["group_id"] for x in metadata["records"]}
    groups = config["primary_groups"]
    criteria = config["subfamily_positions"]
    ranked = []
    for column_record in conservation["columns"]:
        if not column_record["primary_column"]:
            continue
        column = column_record["alignment_column"]
        per_group_symbols = []
        group_summary = {}
        for group_id in groups:
            symbols = [
                str(record.seq[column - 1]).upper()
                for record in alignment
                if group_by_id[record.id] == group_id
            ]
            dominant, frequency = dominant_residue(symbols)
            group_summary[group_id] = {
                "dominant_residue": dominant,
                "dominant_frequency": frequency,
                "conservation": normalized_conservation(symbols),
            }
            per_group_symbols.append(symbols)
        dominant_values = {
            x["dominant_residue"] for x in group_summary.values() if x["dominant_residue"]
        }
        groups_meeting = sum(
            x["dominant_frequency"] >= criteria["minimum_group_dominant_frequency"]
            for x in group_summary.values()
        )
        js = generalized_js(per_group_symbols)
        within_values = [
            x["conservation"] for x in group_summary.values() if x["conservation"] is not None
        ]
        mean_within = float(np.mean(within_values)) if within_values else 0.0
        score = js * mean_within
        ranked.append(
            {
                "alignment_column": column,
                "structural_class": column_record["structural_class"],
                "acyl_support": column_record["acyl_support"],
                "coa_support": column_record["coa_support"],
                "fad_support": column_record["fad_support"],
                "gap_fraction": column_record["gap_fraction"],
                "family_conservation": column_record["conservation"],
                "mean_within_group_conservation": mean_within,
                "between_group_js": js,
                "subfamily_score": score,
                "different_dominant_residues": len(dominant_values),
                "groups_meeting_dominant_frequency": groups_meeting,
                "candidate": (
                    len(dominant_values) >= 2
                    and groups_meeting >= criteria["minimum_groups_meeting_frequency"]
                ),
                "groups": group_summary,
            }
        )
    ranked.sort(key=lambda x: (-x["subfamily_score"], x["alignment_column"]))
    candidates = [x for x in ranked if x["candidate"]]
    result = {
        "schema_version": 1,
        "source_conservation_sha256": sha256_path(conservation_path),
        "ranked_position_count": len(ranked),
        "candidate_count": len(candidates),
        "top_positions": candidates[: criteria["top_positions"]],
        "acyl_contact_candidates": [x for x in candidates if x["acyl_support"] > 0],
        "positions": ranked,
    }
    output_path.parent.mkdir(parents=True, exist_ok=True)
    output_path.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    return result


def validate_sequence_analysis(
    config_path: Path,
    boundary_path: Path,
    metadata_path: Path,
    alignment_path: Path,
    tree_path: Path,
    conservation_path: Path,
    positions_path: Path,
) -> dict[str, Any]:
    config = json.loads(config_path.read_text(encoding="utf-8"))
    boundaries = json.loads(boundary_path.read_text(encoding="utf-8"))
    metadata = json.loads(metadata_path.read_text(encoding="utf-8"))
    conservation = json.loads(conservation_path.read_text(encoding="utf-8"))
    positions = json.loads(positions_path.read_text(encoding="utf-8"))
    alignment = AlignIO.read(alignment_path, "fasta")
    errors = []
    expected = config["expected_sequence_count"]
    if boundaries["record_count"] != expected:
        errors.append("sequence-boundary count mismatch")
    if metadata["record_count"] != expected:
        errors.append("sequence metadata count mismatch")
    if len(alignment) != expected:
        errors.append("alignment sequence count mismatch")
    if not tree_path.is_file() or not tree_path.read_text(encoding="utf-8").strip().endswith(";"):
        errors.append("treefile missing or invalid")
    if conservation["primary_column_count"] < 250:
        errors.append("too few primary alignment columns")
    for label in ("acyl", "coa", "fad", "other"):
        if conservation["class_counts"].get(label, 0) < 1:
            errors.append(f"missing conservation class {label}")
    if positions["candidate_count"] < 1:
        errors.append("no subfamily-associated candidate positions")
    return {
        "valid": not errors,
        "errors": errors,
        "record_count": len(alignment),
        "alignment_length": alignment.get_alignment_length(),
        "primary_column_count": conservation["primary_column_count"],
        "candidate_count": positions["candidate_count"],
        "manual_boundary_check_required": boundaries["manual_boundary_check_required"],
    }
