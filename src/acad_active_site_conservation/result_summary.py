from __future__ import annotations

import csv
import hashlib
import json
from itertools import combinations
from pathlib import Path
from statistics import median
from typing import Any

from Bio import AlignIO, Phylo

PRIMARY_GROUPS = ("SCAD", "MCAD", "LCAD", "IVD")
KNOWN_CATALYTIC_CORRESPONDENCE_COLUMNS = {275, 397}
FOCUS_POCKET_COLUMNS = {118, 123, 396}


def sha256_path(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def _read_json(path: Path) -> dict[str, Any]:
    return json.loads(path.read_text(encoding="utf-8"))


def _group_from_sequence_id(sequence_id: str) -> str:
    return sequence_id.split("__", 1)[0]


def _pair_identity(left: str, right: str) -> float:
    same = 0
    compared = 0
    for left_residue, right_residue in zip(left, right, strict=True):
        if left_residue == "-" or right_residue == "-":
            continue
        compared += 1
        if left_residue == right_residue:
            same += 1
    return same / compared if compared else 0.0


def group_identity_summary(alignment_path: Path) -> dict[str, dict[str, float | int]]:
    alignment = AlignIO.read(alignment_path, "fasta")
    sequences = {record.id: str(record.seq) for record in alignment}
    by_group: dict[str, list[str]] = {group: [] for group in PRIMARY_GROUPS}

    for sequence_id in sequences:
        group = _group_from_sequence_id(sequence_id)
        if group in by_group:
            by_group[group].append(sequence_id)

    result: dict[str, dict[str, float | int]] = {}
    for group, sequence_ids in by_group.items():
        values = [
            _pair_identity(sequences[left], sequences[right])
            for left, right in combinations(sequence_ids, 2)
        ]
        result[group] = {
            "sequence_count": len(sequence_ids),
            "pair_count": len(values),
            "identity_min": min(values) if values else 1.0,
            "identity_median": median(values) if values else 1.0,
            "identity_max": max(values) if values else 1.0,
        }
    return result


def unrooted_group_splits(tree_path: Path) -> dict[str, dict[str, Any]]:
    tree = Phylo.read(tree_path, "newick")
    all_tips = {terminal.name for terminal in tree.get_terminals()}
    result: dict[str, dict[str, Any]] = {}

    for group in PRIMARY_GROUPS:
        target = {name for name in all_tips if name.startswith(f"{group}__")}
        matches: list[dict[str, Any]] = []

        for clade in tree.find_clades(order="preorder"):
            if clade is tree.root:
                continue
            side = {terminal.name for terminal in clade.get_terminals()}
            complement = all_tips - side
            if side == target or complement == target:
                matches.append(
                    {
                        "support": clade.confidence,
                        "side_size": len(side),
                        "complement_size": len(complement),
                        "target_on_descendant_side": side == target,
                    }
                )

        support_values = [float(item["support"]) for item in matches if item["support"] is not None]
        result[group] = {
            "unrooted_split_present": bool(matches),
            "support": max(support_values) if support_values else None,
        }

    return result


def _contact_lookup(contacts: dict[str, Any]) -> dict[str, dict[int, dict[str, Any]]]:
    lookup: dict[str, dict[int, dict[str, Any]]] = {}
    for group in contacts["groups"]:
        lookup[group["group_id"]] = {int(row["uniprot_position"]): row for row in group["residues"]}
    return lookup


def _alignment_column_to_uniprot(
    aligned_sequence: str, analysis_start_uniprot: int
) -> dict[int, int]:
    position = analysis_start_uniprot - 1
    mapping: dict[int, int] = {}
    for column, residue in enumerate(aligned_sequence, start=1):
        if residue == "-":
            continue
        position += 1
        mapping[column] = position
    return mapping


def representative_column_maps(
    alignment_path: Path,
    metadata: dict[str, Any],
    contacts: dict[str, Any],
) -> dict[str, dict[int, int]]:
    alignment = AlignIO.read(alignment_path, "fasta")
    aligned_by_id = {record.id: str(record.seq) for record in alignment}
    metadata_by_accession = {
        (row["group_id"], row["accession"]): row for row in metadata["records"]
    }

    result: dict[str, dict[int, int]] = {}
    for group in contacts["groups"]:
        group_id = group["group_id"]
        accession = group["uniprot_accession"]
        metadata_row = metadata_by_accession.get((group_id, accession))
        if metadata_row is None:
            raise ValueError(
                f"{group_id}: representative accession {accession} is absent from sequence metadata"
            )

        sequence_id = metadata_row["sequence_id"]
        aligned_sequence = aligned_by_id.get(sequence_id)
        if aligned_sequence is None:
            fallback_id = f"{group_id}__{accession}"
            aligned_sequence = aligned_by_id.get(fallback_id)
        if aligned_sequence is None:
            raise ValueError(
                f"{group_id}: aligned representative sequence is absent for {accession}"
            )

        result[group_id] = _alignment_column_to_uniprot(
            aligned_sequence,
            int(metadata_row["analysis_start_uniprot"]),
        )

    return result


def _position_group_entry(position: dict[str, Any], group_id: str) -> dict[str, Any]:
    group_data = position.get("groups", {}).get(group_id, {})
    if not isinstance(group_data, dict):
        return {}
    return group_data


def _write_csv(path: Path, fieldnames: list[str], rows: list[dict[str, Any]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(rows)


def build_result_summary(
    *,
    sequence_metadata_path: Path,
    alignment_path: Path,
    tree_path: Path,
    conservation_path: Path,
    contacts_path: Path,
    subfamily_positions_path: Path,
    output_dir: Path,
) -> dict[str, Any]:
    metadata = _read_json(sequence_metadata_path)
    conservation = _read_json(conservation_path)
    contacts = _read_json(contacts_path)
    subfamily = _read_json(subfamily_positions_path)

    identity = group_identity_summary(alignment_path)
    splits = unrooted_group_splits(tree_path)
    representative_maps = representative_column_maps(alignment_path, metadata, contacts)
    sequence_counts = {
        group: sum(1 for row in metadata["records"] if row["group_id"] == group)
        for group in PRIMARY_GROUPS
    }

    group_rows: list[dict[str, Any]] = []
    for group in PRIMARY_GROUPS:
        identity_row = identity[group]
        split_row = splits[group]
        group_rows.append(
            {
                "group_id": group,
                "sequence_count": sequence_counts[group],
                "within_group_pair_count": identity_row["pair_count"],
                "within_group_identity_min": f"{identity_row['identity_min']:.6f}",
                "within_group_identity_median": f"{identity_row['identity_median']:.6f}",
                "within_group_identity_max": f"{identity_row['identity_max']:.6f}",
                "unrooted_split_present": str(split_row["unrooted_split_present"]).lower(),
                "unrooted_split_support": (
                    "" if split_row["support"] is None else f"{split_row['support']:.6g}"
                ),
            }
        )

    class_rows = [
        {
            "residue_class": residue_class,
            "column_count": conservation["class_counts"][residue_class],
            "median_conservation": conservation["class_medians"][residue_class],
        }
        for residue_class in ("acyl", "coa", "fad", "other")
    ]

    pairwise_rows = []
    for comparison in conservation["pairwise"]:
        pairwise_rows.append(
            {
                "left": comparison["left"],
                "right": comparison["right"],
                "n_left": comparison["n_left"],
                "n_right": comparison["n_right"],
                "median_left": comparison["median_left"],
                "median_right": comparison["median_right"],
                "median_difference": comparison["median_difference"],
                "ci95_low": comparison["bootstrap_ci95"][0],
                "ci95_high": comparison["bootstrap_ci95"][1],
                "p_value": comparison["p_value"],
                "bh_adjusted_p": comparison["bh_adjusted_p"],
            }
        )

    contact_lookup = _contact_lookup(contacts)

    pocket_rows: list[dict[str, Any]] = []
    for position in sorted(
        subfamily["acyl_contact_candidates"],
        key=lambda row: int(row["alignment_column"]),
    ):
        column = int(position["alignment_column"])
        if column in KNOWN_CATALYTIC_CORRESPONDENCE_COLUMNS:
            interpretation = "known_catalytic_correspondence"
        elif column in FOCUS_POCKET_COLUMNS:
            interpretation = "cross_subfamily_pocket_position"
        else:
            interpretation = "descriptive_acyl_contact_position"

        base = {
            "alignment_column": column,
            "interpretation": interpretation,
            "structural_class": position["structural_class"],
            "acyl_support": position["acyl_support"],
            "coa_support": position["coa_support"],
            "fad_support": position["fad_support"],
            "family_conservation": position["family_conservation"],
            "between_group_js": position["between_group_js"],
            "mean_within_group_conservation": position["mean_within_group_conservation"],
            "subfamily_score": position["subfamily_score"],
            "different_dominant_residues": position["different_dominant_residues"],
        }

        for group in PRIMARY_GROUPS:
            group_data = _position_group_entry(position, group)
            uniprot_position = representative_maps[group].get(column)
            dominant_residue = group_data.get("dominant_residue", "")
            dominant_frequency = group_data.get("dominant_frequency", "")
            contact_row = None
            if uniprot_position is not None:
                contact_row = contact_lookup.get(group, {}).get(uniprot_position)

            prefix = group.lower()
            base[f"{prefix}_dominant_residue"] = dominant_residue
            base[f"{prefix}_dominant_frequency"] = dominant_frequency
            base[f"{prefix}_representative_uniprot_position"] = (
                "" if uniprot_position is None else uniprot_position
            )
            base[f"{prefix}_acyl_contact_3p5A"] = (
                "" if contact_row is None else contact_row["acyl_contact_3p5A"]
            )
            base[f"{prefix}_acyl_contact_4p0A"] = (
                "" if contact_row is None else contact_row["acyl_contact_4p0A"]
            )
            base[f"{prefix}_acyl_contact_4p5A"] = (
                "" if contact_row is None else contact_row["acyl_contact_4p5A"]
            )
            base[f"{prefix}_acyl_contact_5p0A"] = (
                "" if contact_row is None else contact_row["acyl_contact_5p0A"]
            )
            base[f"{prefix}_min_acyl_distance_angstrom"] = (
                "" if contact_row is None else contact_row["min_acyl_distance_angstrom"]
            )
            base[f"{prefix}_engineered_position"] = (
                "" if contact_row is None else contact_row["engineered_position"]
            )
        pocket_rows.append(base)

    output_dir.mkdir(parents=True, exist_ok=True)

    _write_csv(
        output_dir / "group_summary.csv",
        [
            "group_id",
            "sequence_count",
            "within_group_pair_count",
            "within_group_identity_min",
            "within_group_identity_median",
            "within_group_identity_max",
            "unrooted_split_present",
            "unrooted_split_support",
        ],
        group_rows,
    )

    _write_csv(
        output_dir / "residue_class_summary.csv",
        ["residue_class", "column_count", "median_conservation"],
        class_rows,
    )

    _write_csv(
        output_dir / "residue_class_comparisons.csv",
        [
            "left",
            "right",
            "n_left",
            "n_right",
            "median_left",
            "median_right",
            "median_difference",
            "ci95_low",
            "ci95_high",
            "p_value",
            "bh_adjusted_p",
        ],
        pairwise_rows,
    )

    pocket_fields = (
        list(pocket_rows[0])
        if pocket_rows
        else [
            "alignment_column",
            "interpretation",
        ]
    )
    _write_csv(
        output_dir / "acyl_pocket_positions.csv",
        pocket_fields,
        pocket_rows,
    )

    _write_csv(
        output_dir / "phylogenetic_group_summary.csv",
        [
            "group_id",
            "unrooted_split_present",
            "unrooted_split_support",
        ],
        [
            {
                "group_id": group,
                "unrooted_split_present": str(splits[group]["unrooted_split_present"]).lower(),
                "unrooted_split_support": (
                    "" if splits[group]["support"] is None else f"{splits[group]['support']:.6g}"
                ),
            }
            for group in PRIMARY_GROUPS
        ],
    )

    key_results = {
        "schema_version": 1,
        "source_sha256": {
            "sequence_metadata": sha256_path(sequence_metadata_path),
            "alignment": sha256_path(alignment_path),
            "tree": sha256_path(tree_path),
            "conservation": sha256_path(conservation_path),
            "contacts": sha256_path(contacts_path),
            "subfamily_positions": sha256_path(subfamily_positions_path),
        },
        "sequence_count": metadata["record_count"],
        "group_sequence_counts": sequence_counts,
        "alignment_length": conservation["alignment_length"],
        "primary_column_count": conservation["primary_column_count"],
        "residue_class_counts": conservation["class_counts"],
        "residue_class_medians": conservation["class_medians"],
        "kruskal_wallis": conservation["kruskal_wallis"],
        "pairwise": conservation["pairwise"],
        "unrooted_group_splits": splits,
        "ranked_position_count": subfamily["ranked_position_count"],
        "candidate_count": subfamily["candidate_count"],
        "acyl_contact_candidate_count": len(subfamily["acyl_contact_candidates"]),
        "known_catalytic_correspondence_columns": sorted(KNOWN_CATALYTIC_CORRESPONDENCE_COLUMNS),
        "focus_pocket_columns": sorted(FOCUS_POCKET_COLUMNS),
        "interpretation_limits": {
            "pairwise_conservation_claim": (
                "Use adjusted pairwise p-values; do not describe an "
                "acyl-contact class difference as statistically supported "
                "when BH-adjusted p is at least 0.05."
            ),
            "subfamily_position_claim": (
                "Ranked positions are descriptive and are not treated as "
                "independent causal substrate-specificity sites."
            ),
            "catalytic_columns": (
                "Alignment columns 275 and 397 are retained as known "
                "catalytic-base correspondence, not as newly identified "
                "substrate-recognition positions."
            ),
        },
    }
    (output_dir / "key_results.json").write_text(
        json.dumps(key_results, indent=2, sort_keys=True) + "\n",
        encoding="utf-8",
    )

    return {
        "group_rows": len(group_rows),
        "residue_class_rows": len(class_rows),
        "pairwise_rows": len(pairwise_rows),
        "pocket_rows": len(pocket_rows),
        "tree_rows": len(PRIMARY_GROUPS),
        "output_dir": str(output_dir),
    }
