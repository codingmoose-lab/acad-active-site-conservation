from __future__ import annotations

import csv
import json
from pathlib import Path
from typing import Any

import matplotlib.pyplot as plt
import numpy as np
from Bio import Phylo

GROUP_ORDER = ("SCAD", "MCAD", "LCAD", "IVD")
FOCUS_COLUMNS = (118, 123, 396)


def _read_json(path: Path) -> dict[str, Any]:
    return json.loads(path.read_text(encoding="utf-8"))


def _read_csv(path: Path) -> list[dict[str, str]]:
    with path.open(encoding="utf-8", newline="") as handle:
        return list(csv.DictReader(handle))


def _group_from_tip(name: str | None) -> str | None:
    if not name or "__" not in name:
        return None
    group = name.split("__", 1)[0]
    return group if group in GROUP_ORDER else None


def _tip_label(name: str | None) -> str:
    if not name:
        return ""
    if "__" not in name:
        return name
    group, accession = name.split("__", 1)
    return f"{group} {accession}"


def _ensure_output_dir(output_dir: Path) -> None:
    output_dir.mkdir(parents=True, exist_ok=True)


def _trim_white_border(image: np.ndarray, *, padding: int = 24) -> np.ndarray:
    rgb = image[..., :3]
    nonwhite = np.any(rgb < 0.985, axis=2)
    if not np.any(nonwhite):
        return image
    rows, cols = np.where(nonwhite)
    top = max(0, int(rows.min()) - padding)
    bottom = min(image.shape[0], int(rows.max()) + padding + 1)
    left = max(0, int(cols.min()) - padding)
    right = min(image.shape[1], int(cols.max()) + padding + 1)
    return image[top:bottom, left:right]


def make_sequence_structure_summary(
    *,
    tree_path: Path,
    conservation_path: Path,
    group_summary_path: Path,
    output_dir: Path,
) -> list[Path]:
    conservation = _read_json(conservation_path)
    group_rows = _read_csv(group_summary_path)
    tree = Phylo.read(tree_path, "newick")
    non_scad_tips = [tip for tip in tree.get_terminals() if _group_from_tip(tip.name) != "SCAD"]
    if non_scad_tips:
        tree.root_with_outgroup(non_scad_tips)

    fig = plt.figure(figsize=(11.2, 5.6), constrained_layout=True)
    grid = fig.add_gridspec(1, 2, width_ratios=[1.45, 1.0])

    ax_tree = fig.add_subplot(grid[0, 0])
    Phylo.draw(
        tree,
        axes=ax_tree,
        do_show=False,
        label_func=lambda clade: _tip_label(clade.name) if clade.is_terminal() else None,
        show_confidence=False,
    )
    ax_tree.set_title("A", loc="left", fontweight="bold")
    ax_tree.set_xlabel("Substitutions per site")
    ax_tree.set_ylabel("")

    for text in ax_tree.texts:
        label = text.get_text().strip()
        if label.startswith(("SCAD ", "MCAD ", "LCAD ", "IVD ")):
            text.set_fontsize(7.4)

    right = grid[0, 1].subgridspec(2, 1, height_ratios=[1.0, 1.0])
    ax_conservation = fig.add_subplot(right[0, 0])
    ax_group = fig.add_subplot(right[1, 0])

    classes = ("acyl", "coa", "fad", "other")
    class_values = {name: [] for name in classes}
    for column in conservation["columns"]:
        if not column["primary_column"]:
            continue
        value = column["conservation"]
        label = column["structural_class"]
        if value is not None and label in class_values:
            class_values[label].append(float(value))

    box_data = [class_values[name] for name in classes]
    ax_conservation.boxplot(
        box_data,
        tick_labels=["Acyl", "CoA", "FAD", "Other"],
        showfliers=False,
        widths=0.58,
    )
    for index, name in enumerate(classes, start=1):
        values = class_values[name]
        if not values:
            continue
        x = np.linspace(index - 0.12, index + 0.12, len(values))
        ax_conservation.scatter(x, values, s=5, alpha=0.26)
        ax_conservation.text(
            index,
            0.02,
            f"n={len(values)}",
            ha="center",
            va="bottom",
            fontsize=7,
            transform=ax_conservation.get_xaxis_transform(),
        )
    ax_conservation.set_ylim(-0.02, 1.03)
    ax_conservation.set_ylabel("Normalized sequence conservation")
    ax_conservation.set_title(
        "B",
        loc="left",
        fontweight="bold",
    )

    group_names = [row["group_id"] for row in group_rows]
    medians = [float(row["within_group_identity_median"]) for row in group_rows]
    mins = [float(row["within_group_identity_min"]) for row in group_rows]
    maxs = [float(row["within_group_identity_max"]) for row in group_rows]
    lower = np.array(medians) - np.array(mins)
    upper = np.array(maxs) - np.array(medians)
    x = np.arange(len(group_names))
    ax_group.errorbar(
        x,
        medians,
        yerr=np.vstack([lower, upper]),
        fmt="o",
        capsize=4,
    )
    ax_group.set_xticks(x, group_names)
    ax_group.set_ylim(0.45, 1.02)
    ax_group.set_ylabel("Within-group pairwise identity")
    ax_group.set_title(
        "C",
        loc="left",
        fontweight="bold",
    )
    ax_group.grid(axis="y", alpha=0.2)

    outputs = [
        output_dir / "sequence_structure_summary.png",
        output_dir / "sequence_structure_summary.pdf",
    ]
    _ensure_output_dir(output_dir)
    fig.savefig(outputs[0], dpi=600, bbox_inches="tight")
    fig.savefig(outputs[1], bbox_inches="tight")
    plt.close(fig)
    return outputs


def generate_figures(
    *, tree_path: Path, conservation_path: Path, group_summary_path: Path, output_dir: Path
) -> dict[str, Any]:
    outputs = make_sequence_structure_summary(
        tree_path=tree_path,
        conservation_path=conservation_path,
        group_summary_path=group_summary_path,
        output_dir=output_dir,
    )
    return {"figure_count": 1, "files": [str(path) for path in outputs]}


def make_scad_ligand_contact_figure(rows: list[dict[str, Any]], output_dir: Path) -> list[Path]:
    positions = (118, 123, 396)
    pdb_ids = ("9X3I", "9X4S")
    names = ("Butyryl-CoA", "Hexanoyl-CoA")
    markers = ("o", "s")
    colors = ("tab:blue", "tab:orange")
    fig, ax = plt.subplots(figsize=(7.1, 3.9), constrained_layout=True)
    for index, (pdb_id, name, marker) in enumerate(zip(pdb_ids, names, markers)):
        for j, position in enumerate(positions):
            selection = sorted(
                (r for r in rows if r["pdb_id"] == pdb_id and r["alignment_position"] == position),
                key=lambda r: r["author_chain"],
            )
            if len(selection) != 4:
                raise ValueError(f"{pdb_id}: expected four acyl distances for MSA {position}")
            x_center = j + (-0.16 if index == 0 else 0.16)
            offsets = (-0.06, -0.02, 0.02, 0.06)
            x_vals = [x_center + offset for offset in offsets]
            distances = [r["minimum_acyl_distance_angstrom"] for r in selection]
            ax.scatter(x_vals, distances, marker=marker, color=colors[index], s=38, zorder=3,
                       label=name if j == 0 else None)
    ax.axhline(4.0, linestyle="--", color="0.35", linewidth=1)
    ax.set_xticks(range(len(positions)), [f"MSA {pos}" for pos in positions])
    ax.set_ylabel("Minimum distance to acyl group (Å)")
    ax.set_ylim(2.85, 5.25)
    ax.grid(axis="y", alpha=0.18)
    ax.legend(loc="upper right", frameon=False)
    ax.set_title("Human SCAD: ligand-bound chains A–D")
    output_dir.mkdir(parents=True, exist_ok=True)
    paths = [output_dir / "human_scad_acyl_contacts.png", output_dir / "human_scad_acyl_contacts.pdf"]
    fig.savefig(paths[0], dpi=600, bbox_inches="tight")
    fig.savefig(paths[1], bbox_inches="tight")
    plt.close(fig)
    return paths
