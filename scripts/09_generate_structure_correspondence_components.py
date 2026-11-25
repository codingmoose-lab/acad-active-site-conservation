from __future__ import annotations

import csv
import json
import shutil
import subprocess
import tempfile
from pathlib import Path

import matplotlib.pyplot as plt
from PIL import Image

GROUPS = ("SCAD", "MCAD", "LCAD", "IVD")
ROWS = (118, 123, 396)
OUTPUT_ROOT = Path("results/figures/acyl_coa_comparison")
SUMMARY_PATH = Path("results/summary/acyl_pocket_positions.csv")
GROUP_SUMMARY_PATH = Path("results/summary/group_summary.csv")
SUBFAMILY_POSITIONS_PATH = Path("results/subfamily_positions/subfamily_positions.json")


def read_json(path: Path):
    return json.loads(path.read_text(encoding="utf-8"))


def read_position_rows(path: Path) -> dict[int, dict[str, str]]:
    with path.open(encoding="utf-8", newline="") as handle:
        rows = {int(row["alignment_column"]): row for row in csv.DictReader(handle)}
    missing = set(ROWS) - set(rows)
    if missing:
        raise ValueError(f"Missing alignment columns in {path}: {sorted(missing)}")
    return rows


def read_group_counts(path: Path) -> dict[str, int]:
    with path.open(encoding="utf-8", newline="") as handle:
        counts = {row["group_id"]: int(row["sequence_count"]) for row in csv.DictReader(handle)}
    missing = set(GROUPS) - set(counts)
    if missing:
        raise ValueError(f"Missing groups in {path}: {sorted(missing)}")
    return counts


def read_sequence_patterns(path: Path) -> dict[int, dict[str, dict[str, object]]]:
    data = read_json(path)
    by_column = {int(row["alignment_column"]): row for row in data["positions"]}
    missing = set(ROWS) - set(by_column)
    if missing:
        raise ValueError(f"Missing alignment columns in {path}: {sorted(missing)}")
    return {column: by_column[column]["groups"] for column in ROWS}


def sequence_pattern_component(
    patterns: dict[int, dict[str, dict[str, object]]],
    group_counts: dict[str, int],
    output_base: Path,
) -> None:
    fig, ax = plt.subplots(figsize=(6.4, 4.15), constrained_layout=True)
    ax.axis("off")
    col_labels = ["MSA position", *[f"{group}\n(n = {group_counts[group]})" for group in GROUPS]]
    cell_text: list[list[str]] = []
    for column in ROWS:
        row = [str(column)]
        for group in GROUPS:
            record = patterns[column][group]
            residue = str(record["dominant_residue"])
            frequency = float(record["dominant_frequency"])
            count = round(frequency * group_counts[group])
            row.append(f"{residue}\n{count}/{group_counts[group]} ({100 * frequency:.0f}%)")
        cell_text.append(row)
    table = ax.table(
        cellText=cell_text,
        colLabels=col_labels,
        cellLoc="center",
        colLoc="center",
        loc="center",
        bbox=[0.0, 0.02, 1.0, 0.96],
    )
    table.auto_set_font_size(False)
    table.set_fontsize(9.0)
    for (row_index, col_index), cell in table.get_celld().items():
        cell.set_edgecolor("0.72")
        cell.set_linewidth(0.8)
        if row_index == 0 or col_index == 0:
            cell.set_text_props(fontweight="bold")
        if row_index == 3 and col_index > 0:
            cell.set_facecolor("#E8F1FA" if col_index < 4 else "#F8E5E5")
            cell.set_text_props(fontweight="bold")
    output_base.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(output_base.with_suffix(".png"), dpi=600, bbox_inches="tight", facecolor="white")
    fig.savefig(output_base.with_suffix(".pdf"), dpi=600, bbox_inches="tight", facecolor="white")
    plt.close(fig)


def pymol_color(name: str, value: str) -> str:
    h = value.lstrip("#")
    rgb = [int(h[i : i + 2], 16) / 255 for i in (0, 2, 4)]
    return f"set_color {name}, [{rgb[0]:.6f}, {rgb[1]:.6f}, {rgb[2]:.6f}]"


MSA396_CLOSEST_PAIRS = {
    "SCAD": {
        "protein_atom": "CD1",
        "acyl_atom": "O3",
        "distance_angstrom": 3.051893510593054,
    },
    "MCAD": {
        "protein_atom": "CB",
        "acyl_atom": "O1'",
        "distance_angstrom": 3.0838809964069624,
    },
    "LCAD": {
        "protein_atom": "CB",
        "acyl_atom": "O1",
        "distance_angstrom": 3.495247916815058,
    },
    "IVD": {
        "protein_atom": "CA",
        "acyl_atom": "C26",
        "distance_angstrom": 4.306726250877809,
    },
}


def render(config: dict, group: str, out: Path, *, local: bool) -> None:
    pymol = shutil.which("pymol")
    if not pymol:
        raise FileNotFoundError("PyMOL executable not found")

    g = config["groups"][group]
    pdb = g["pdb_id"]
    cif = Path("data/structures/pdb") / f"{pdb}.cif"
    chain = g["chain"]
    substrate = g["substrate_component"]
    fad = g["cofactor_component"]
    focus_resi = str(g["focus_pymol_resi"]["396"])
    palette = config["palette"]
    width, height = (4000, 3000) if not local else (4800, 3600)

    lines = [
        "reinitialize",
        pymol_color("protein", palette["protein"]),
        pymol_color("ligand", palette["ligand"]),
        pymol_color("fad", palette["fad"]),
        pymol_color(
            "focus",
            palette["contact"] if group != "IVD" else palette["noncontact"],
        ),
        f"load {cif.as_posix()}, acad",
        "hide everything, all",
        "select protein_all, acad and polymer.protein",
        f"select substrate_all, acad and resn {substrate}",
        f"select fad_all, acad and resn {fad}",
        (f"select focus396, acad and polymer.protein and chain {chain} and resi {focus_resi}"),
        "bg_color white",
        "set orthoscopic, on",
        "set antialias, 2",
        "set ray_trace_mode, 1",
        "set ray_shadow, off",
        "set ambient, 0.50",
        "set direct, 0.60",
        "set specular, 0.12",
        "set shininess, 8",
        "set cartoon_fancy_helices, on",
        "set cartoon_smooth_loops, on",
    ]

    if local:
        pair = MSA396_CLOSEST_PAIRS[group]
        protein_atom = pair["protein_atom"]
        acyl_atom = pair["acyl_atom"]
        lines += [
            "select substrate_near396, byres (substrate_all within 8.0 of focus396)",
            (
                "select local_backbone, byres "
                "((protein_all and chain "
                f"{chain}) within 5.0 of focus396)"
            ),
            ("select acyl_near396, substrate_all within 6.0 of focus396"),
            "show cartoon, local_backbone",
            "color protein, local_backbone",
            "set cartoon_transparency, 0.20, local_backbone",
            "show sticks, focus396",
            "color focus, focus396",
            "set stick_radius, 0.34, focus396",
            "show sticks, substrate_near396",
            "color ligand, substrate_near396",
            "set stick_radius, 0.24, substrate_near396",
            (f"select msa396_protein_atom, focus396 and name {protein_atom}"),
            (f"select msa396_acyl_atom, substrate_all and chain {chain} and name {acyl_atom}"),
            ("distance msa396_min_distance, msa396_protein_atom, msa396_acyl_atom"),
            "hide labels, msa396_min_distance",
            "set dash_width, 3.0, msa396_min_distance",
            "set dash_gap, 0.28, msa396_min_distance",
            "set dash_length, 0.20, msa396_min_distance",
            "color black, msa396_min_distance",
            ("orient (focus396 or acyl_near396)"),
            ("zoom (focus396 or msa396_acyl_atom), 7.0"),
        ]
    else:
        lines += [
            "show cartoon, protein_all",
            "color protein, protein_all",
            "show sticks, substrate_all",
            "color ligand, substrate_all",
            "show sticks, fad_all",
            "color fad, fad_all",
            "show sticks, focus396",
            "color focus, focus396",
            "set stick_radius, 0.24, substrate_all or fad_all",
            "set stick_radius, 0.34, focus396",
            "orient (protein_all or substrate_all or fad_all)",
            "zoom (protein_all or substrate_all or fad_all), 1.6",
        ]

    lines += [
        f"ray {width}, {height}",
        f"png {out.as_posix()}, dpi=300",
        "quit",
    ]

    with tempfile.NamedTemporaryFile("w", suffix=".pml", delete=False) as handle:
        handle.write("\n".join(lines) + "\n")
        pml = Path(handle.name)

    try:
        proc = subprocess.run(
            [pymol, "-cq", str(pml)],
            capture_output=True,
            text=True,
            check=False,
        )
        if proc.returncode:
            raise RuntimeError((proc.stderr or proc.stdout)[-4000:])
    finally:
        pml.unlink(missing_ok=True)


def framed_component(
    image_path: Path,
    title: str,
    subtitle: str | None,
    output_base: Path,
    *,
    annotations: dict[str, tuple[float, float]] | None = None,
) -> None:
    with Image.open(image_path) as source:
        image = source.convert("RGB")

    fig = plt.figure(figsize=(6.4, 5.0), constrained_layout=True)
    ax = fig.add_subplot(111)
    ax.imshow(image)
    ax.set_xticks([])
    ax.set_yticks([])
    for spine in ax.spines.values():
        spine.set_visible(True)
        spine.set_linewidth(1.15)
        spine.set_color("black")
    ax.set_title(title, fontsize=13, fontweight="bold", pad=8)

    if annotations:
        for label, (x, y) in annotations.items():
            ax.text(
                x,
                y,
                label,
                transform=ax.transAxes,
                ha="center",
                va="center",
                fontsize=10,
                fontweight="bold",
                color="black",
                zorder=10,
            )

    if subtitle:
        ax.text(
            0.5,
            -0.035,
            subtitle,
            transform=ax.transAxes,
            ha="center",
            va="top",
            fontsize=9,
        )

    output_base.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(
        output_base.with_suffix(".png"),
        dpi=600,
        bbox_inches="tight",
        facecolor="white",
    )
    fig.savefig(
        output_base.with_suffix(".pdf"),
        dpi=600,
        bbox_inches="tight",
        facecolor="white",
    )
    plt.close(fig)


def contact_component(
    rows: dict[int, dict[str, str]],
    output_base: Path,
) -> None:
    blue = "#1F77B4"
    groups = list(GROUPS)
    x_base = list(range(len(groups)))
    offsets = {118: -0.18, 123: 0.0, 396: 0.18}
    markers = {118: "o", 123: "s", 396: "D"}

    fig, ax = plt.subplots(figsize=(10.2, 4.8), constrained_layout=True)
    ax.axhline(4.0, color="0.55", linewidth=1.0, linestyle="--", zorder=0)
    ax.text(
        3.48, 4.06, "4.0 Å contact threshold", ha="right", va="bottom", fontsize=8.2, color="0.35"
    )

    for col in ROWS:
        row = rows[col]
        for base_x, group in zip(x_base, groups, strict=True):
            prefix = group.lower()
            contact = row[f"{prefix}_acyl_contact_4p0A"].lower() == "true"
            residue = row[f"{prefix}_dominant_residue"]
            position = row[f"{prefix}_representative_uniprot_position"]
            distance = float(row[f"{prefix}_min_acyl_distance_angstrom"])
            x = base_x + offsets[col]
            size = 82 if col == 396 else 62
            ax.scatter(
                [x],
                [distance],
                s=size,
                marker=markers[col],
                facecolors=blue if contact else "white",
                edgecolors=blue,
                linewidths=1.6,
                zorder=3,
            )
            label_weight = "bold" if col == 396 else "normal"
            ax.annotate(
                f"{residue}{position}",
                (x, distance),
                xytext=(0, 8),
                textcoords="offset points",
                ha="center",
                va="bottom",
                fontsize=7.6,
                fontweight=label_weight,
                color="0.15",
            )

    ax.set_xticks(x_base, groups, fontsize=10, fontweight="bold")
    ax.set_ylabel("Minimum distance to variable acyl group (Å)", fontsize=9.5)
    ax.set_xlim(-0.48, 3.48)
    ax.set_ylim(2.45, 6.72)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.grid(axis="y", color="0.90", linewidth=0.8)
    ax.set_axisbelow(True)

    from matplotlib.lines import Line2D

    legend_handles = [
        Line2D(
            [0],
            [0],
            marker="o",
            linestyle="none",
            markerfacecolor=blue,
            markeredgecolor=blue,
            markersize=7,
            label="MSA 118",
        ),
        Line2D(
            [0],
            [0],
            marker="s",
            linestyle="none",
            markerfacecolor=blue,
            markeredgecolor=blue,
            markersize=7,
            label="MSA 123",
        ),
        Line2D(
            [0],
            [0],
            marker="D",
            linestyle="none",
            markerfacecolor=blue,
            markeredgecolor=blue,
            markersize=7,
            label="MSA 396",
        ),
        Line2D(
            [0],
            [0],
            marker="o",
            linestyle="none",
            markerfacecolor=blue,
            markeredgecolor=blue,
            markersize=7,
            label="≤4.0 Å contact",
        ),
        Line2D(
            [0],
            [0],
            marker="o",
            linestyle="none",
            markerfacecolor="white",
            markeredgecolor=blue,
            markersize=7,
            label=">4.0 Å in selected structure",
        ),
    ]
    ax.legend(
        handles=legend_handles,
        loc="upper center",
        bbox_to_anchor=(0.5, -0.13),
        ncol=5,
        frameon=False,
        fontsize=7.6,
        handletextpad=0.4,
        columnspacing=1.2,
    )

    output_base.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(output_base.with_suffix(".png"), dpi=600, bbox_inches="tight", facecolor="white")
    fig.savefig(output_base.with_suffix(".pdf"), dpi=600, bbox_inches="tight", facecolor="white")
    plt.close(fig)


def manuscript_composite(
    local_components: list[tuple[str, Path]],
    distance_plot: Path,
    sequence_pattern_plot: Path,
    output_base: Path,
) -> None:
    if len(local_components) != len(GROUPS):
        raise ValueError(f"Expected {len(GROUPS)} local components, got {len(local_components)}")
    missing = [str(path) for _, path in local_components if not path.is_file()]
    for path in (distance_plot, sequence_pattern_plot):
        if not path.is_file():
            missing.append(str(path))
    if missing:
        raise FileNotFoundError("Missing figure components: " + ", ".join(missing))

    fig = plt.figure(figsize=(13.2, 6.15))
    grid = fig.add_gridspec(
        2,
        12,
        height_ratios=(0.72, 1.0),
        left=0.025,
        right=0.992,
        bottom=0.025,
        top=0.985,
        hspace=0.035,
        wspace=0.16,
    )

    for index, (_, image_path) in enumerate(local_components):
        ax = fig.add_subplot(grid[0, index * 3 : index * 3 + 3])
        with Image.open(image_path) as source:
            ax.imshow(source.convert("RGB"))
        ax.set_xticks([])
        ax.set_yticks([])
        for spine in ax.spines.values():
            spine.set_visible(False)

    distance_ax = fig.add_subplot(grid[1, :7])
    with Image.open(distance_plot) as source:
        distance_ax.imshow(source.convert("RGB"))
    distance_ax.set_xticks([])
    distance_ax.set_yticks([])
    for spine in distance_ax.spines.values():
        spine.set_visible(False)

    sequence_ax = fig.add_subplot(grid[1, 7:])
    with Image.open(sequence_pattern_plot) as source:
        sequence_ax.imshow(source.convert("RGB"))
    sequence_ax.set_xticks([])
    sequence_ax.set_yticks([])
    for spine in sequence_ax.spines.values():
        spine.set_visible(False)

    fig.text(0.006, 0.985, "A", ha="left", va="top", fontsize=13, fontweight="bold")
    fig.text(0.006, 0.445, "B", ha="left", va="top", fontsize=13, fontweight="bold")
    fig.text(0.584, 0.445, "C", ha="left", va="top", fontsize=13, fontweight="bold")

    output_base.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(
        output_base.with_suffix(".png"),
        dpi=600,
        bbox_inches="tight",
        pad_inches=0.02,
        facecolor="white",
    )
    fig.savefig(
        output_base.with_suffix(".pdf"),
        dpi=600,
        bbox_inches="tight",
        pad_inches=0.02,
        facecolor="white",
    )
    plt.close(fig)


def main() -> None:
    config = read_json(Path("config/structure_figure.json"))
    position_rows = read_position_rows(SUMMARY_PATH)
    group_counts = read_group_counts(GROUP_SUMMARY_PATH)
    sequence_patterns = read_sequence_patterns(SUBFAMILY_POSITIONS_PATH)
    focus_row = position_rows[396]

    experimental = OUTPUT_ROOT / "panels" / "whole_structures"
    local = OUTPUT_ROOT / "panels" / "msa396_local"
    raw = OUTPUT_ROOT / "intermediate" / "pymol"
    raw.mkdir(parents=True, exist_ok=True)

    manifest = {
        "schema_version": 3,
        "summary_source": str(SUMMARY_PATH),
        "components": [],
    }
    local_components: list[tuple[str, Path]] = []

    for group in GROUPS:
        g = config["groups"][group]
        pdb = g["pdb_id"]
        prefix = group.lower()

        whole_raw = raw / f"{group}_{pdb}_whole.png"
        local_raw = raw / f"{group}_{pdb}_position396.png"

        render(config, group, whole_raw, local=False)
        render(config, group, local_raw, local=True)

        framed_component(
            whole_raw,
            f"{group}  {pdb}",
            "Experimental structure with bound acyl-CoA and FAD",
            experimental / f"{group}_{pdb}",
        )

        aa = focus_row[f"{prefix}_dominant_residue"]
        position = focus_row[f"{prefix}_representative_uniprot_position"]
        distance = float(focus_row[f"{prefix}_min_acyl_distance_angstrom"])

        local_annotations = {
            "SCAD": {
                "3.05 Å": (0.385, 0.575),
                "Acyl-CoA\n(acyl group)": (0.735, 0.420),
            },
            "MCAD": {
                "3.08 Å": (0.470, 0.575),
                "Acyl-CoA\n(acyl group)": (0.735, 0.405),
            },
            "LCAD": {
                "3.50 Å": (0.455, 0.575),
                "Acyl-CoA\n(acyl group)": (0.735, 0.405),
            },
            "IVD": {
                "4.31 Å": (0.385, 0.555),
                "Acyl-CoA\n(acyl group)": (0.735, 0.395),
            },
        }

        framed_component(
            local_raw,
            f"{group}  {aa}{position}",
            f"MSA 396; {distance:.2f} Å to variable acyl group",
            local / f"{group}_{aa}{position}",
            annotations=local_annotations[group],
        )

        local_components.append((f"{group}  {aa}{position}", local / f"{group}_{aa}{position}.png"))

        pair = MSA396_CLOSEST_PAIRS[group]
        if round(pair["distance_angstrom"], 3) != round(distance, 3):
            raise ValueError(
                f"{group}: annotated atom-pair distance "
                f"{pair['distance_angstrom']:.3f} Å does not match "
                f"summary distance {distance:.3f} Å"
            )

        manifest["components"].append(
            {
                "group": group,
                "pdb_id": pdb,
                "whole": str(experimental / f"{group}_{pdb}.pdf"),
                "position396": str(local / f"{group}_{aa}{position}.pdf"),
                "alignment_column": 396,
                "residue": aa,
                "representative_position": int(position),
                "distance_angstrom": distance,
                "closest_protein_atom": pair["protein_atom"],
                "closest_acyl_atom": pair["acyl_atom"],
                "closest_atom_pair_distance_angstrom": pair["distance_angstrom"],
                "contact_4A": (focus_row[f"{prefix}_acyl_contact_4p0A"].lower() == "true"),
            }
        )

    distance_base = OUTPUT_ROOT / "panels" / "acyl_contact_distances"
    contact_component(position_rows, distance_base)

    sequence_base = OUTPUT_ROOT / "panels" / "sequence_patterns"
    sequence_pattern_component(sequence_patterns, group_counts, sequence_base)

    comparison_base = OUTPUT_ROOT / "manuscript" / "homologous_substrate_contact_comparison"
    manuscript_composite(
        local_components,
        distance_base.with_suffix(".png"),
        sequence_base.with_suffix(".png"),
        comparison_base,
    )
    manifest["manuscript_comparison"] = {
        "png": str(comparison_base.with_suffix(".png")),
        "pdf": str(comparison_base.with_suffix(".pdf")),
        "panel_a": "MSA 396 local structural comparison",
        "panel_b": "Minimum distances for MSA 118, 123, and 396",
        "panel_c": "Sequence patterns for MSA 118, 123, and 396",
        "panel_c_source": str(SUBFAMILY_POSITIONS_PATH),
        "group_count_source": str(GROUP_SUMMARY_PATH),
    }

    (OUTPUT_ROOT / "component_manifest.json").write_text(
        json.dumps(manifest, indent=2) + "\n",
        encoding="utf-8",
    )

    print("===== ACYL-COA STRUCTURE COMPARISON COMPONENTS =====")
    for path in sorted(OUTPUT_ROOT.rglob("*")):
        if path.is_file():
            print(path)


if __name__ == "__main__":
    main()
