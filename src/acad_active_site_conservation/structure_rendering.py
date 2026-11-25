from __future__ import annotations

import csv
import json
import shutil
import subprocess
import tempfile
from pathlib import Path
from typing import Any

from PIL import Image

GROUP_ORDER = ("SCAD", "MCAD", "LCAD", "IVD")
FOCUS_COLUMNS = (118, 123, 396)


def _read_json(path: Path) -> dict[str, Any]:
    return json.loads(path.read_text(encoding="utf-8"))


def _read_csv(path: Path) -> list[dict[str, str]]:
    with path.open(encoding="utf-8", newline="") as handle:
        return list(csv.DictReader(handle))


def _pymol_color_command(name: str, hex_color: str) -> str:
    value = hex_color.lstrip("#")
    if len(value) != 6:
        raise ValueError(f"Expected 6-digit hex color, got {hex_color!r}")
    rgb = [int(value[index : index + 2], 16) / 255 for index in (0, 2, 4)]
    return f"set_color {name}, [{rgb[0]:.6f}, {rgb[1]:.6f}, {rgb[2]:.6f}]"


def _focus_status_by_group(pocket_rows: list[dict[str, str]]) -> dict[str, dict[int, bool]]:
    by_column = {int(row["alignment_column"]): row for row in pocket_rows}
    status: dict[str, dict[int, bool]] = {group: {} for group in GROUP_ORDER}
    for column in FOCUS_COLUMNS:
        row = by_column[column]
        for group in GROUP_ORDER:
            raw = row[f"{group.lower()}_acyl_contact_4p0A"].strip().lower()
            if raw not in {"true", "false"}:
                raise ValueError(
                    f"Unexpected 4.0 A contact value for {group} column {column}: {raw!r}"
                )
            status[group][column] = raw == "true"
    return status


def _base_script(
    coordinate_path: Path, group_config: dict[str, Any], palette: dict[str, str]
) -> list[str]:
    substrate = group_config["substrate_component"]
    cofactor = group_config["cofactor_component"]
    return [
        "reinitialize",
        _pymol_color_command("acad_protein", palette["protein"]),
        _pymol_color_command("acad_ligand", palette["ligand"]),
        _pymol_color_command("acad_fad", palette["fad"]),
        _pymol_color_command("acad_contact", palette["contact"]),
        _pymol_color_command("acad_noncontact", palette["noncontact"]),
        _pymol_color_command("acad_engineered", palette["engineered"]),
        f"load {coordinate_path.as_posix()}, acad",
        "hide everything, all",
        "select protein_all, acad and polymer.protein",
        f"select substrate_all, acad and resn {substrate}",
        f"select cofactor_all, acad and resn {cofactor}",
    ]


def _render_settings() -> list[str]:
    return [
        "bg_color white",
        "set orthoscopic, on",
        "set antialias, 2",
        "set ray_trace_mode, 1",
        "set ray_shadow, off",
        "set ambient, 0.52",
        "set direct, 0.58",
        "set specular, 0.16",
        "set shininess, 10",
        "set cartoon_fancy_helices, on",
        "set cartoon_smooth_loops, on",
    ]


def build_pymol_script(
    *,
    coordinate_path: Path,
    output_png: Path,
    group: str,
    group_config: dict[str, Any],
    palette: dict[str, str],
    focus_status: dict[int, bool],
    width: int = 2400,
    height: int = 1800,
    zoom_buffer_angstrom: float = 8.0,
    protein_cartoon_transparency: float = 0.06,
) -> str:
    if group not in GROUP_ORDER:
        raise ValueError(f"Unexpected group: {group}")
    chain = group_config["chain"]
    lines = _base_script(coordinate_path, group_config, palette)
    lines.extend(
        [
            "show cartoon, protein_all",
            "color acad_protein, protein_all",
            f"set cartoon_transparency, {protein_cartoon_transparency:.3f}, protein_all",
            "show sticks, substrate_all",
            "color acad_ligand, substrate_all",
            "show sticks, cofactor_all",
            "color acad_fad, cofactor_all",
            "set stick_radius, 0.20, substrate_all or cofactor_all",
        ]
    )
    for column in FOCUS_COLUMNS:
        resi = str(group_config["focus_pymol_resi"][str(column)])
        name = f"focus_{column}"
        color = "acad_contact" if focus_status[column] else "acad_noncontact"
        lines.extend(
            [
                f"select {name}, acad and polymer.protein and chain {chain} and resi {resi}",
                f"show sticks, {name}",
                f"color {color}, {name}",
                f"set stick_radius, 0.28, {name}",
            ]
        )
    engineered_resi = group_config.get("engineered_pymol_resi")
    if engineered_resi:
        lines.extend(
            [
                f"select engineered_site, acad and polymer.protein and chain {chain} and resi {engineered_resi}",
                "show sticks, engineered_site",
                "color acad_engineered, engineered_site",
                "set stick_radius, 0.30, engineered_site",
            ]
        )
    full_selection = "protein_all or substrate_all or cofactor_all"
    lines.extend(_render_settings())
    lines.extend(
        [
            f"orient ({full_selection})",
            f"zoom ({full_selection}), {zoom_buffer_angstrom:.1f}",
            "turn x, -5",
            "turn y, 7",
            f"ray {width}, {height}",
            f"png {output_png.as_posix()}, dpi=300",
            "quit",
        ]
    )
    return "\n".join(lines) + "\n"


def build_focus_pymol_script(
    *,
    coordinate_path: Path,
    output_png: Path,
    group: str,
    group_config: dict[str, Any],
    palette: dict[str, str],
    contact: bool,
    width: int = 4800,
    height: int = 3600,
    zoom_buffer_angstrom: float = 5.5,
) -> str:
    if group not in GROUP_ORDER:
        raise ValueError(f"Unexpected group: {group}")
    chain = group_config["chain"]
    resi = str(group_config["focus_pymol_resi"]["396"])
    color = "acad_contact" if contact else "acad_noncontact"
    lines = _base_script(coordinate_path, group_config, palette)
    lines.extend(
        [
            f"select focus_396, acad and polymer.protein and chain {chain} and resi {resi}",
            f"select focus_neighborhood, byres (acad and polymer.protein and chain {chain} within 5.0 of (focus_396 or substrate_all))",
            "show cartoon, focus_neighborhood",
            "color acad_protein, focus_neighborhood",
            "set cartoon_transparency, 0.35, focus_neighborhood",
            "show sticks, substrate_all",
            "color acad_ligand, substrate_all",
            "show sticks, cofactor_all",
            "color acad_fad, cofactor_all",
            "show sticks, focus_396",
            f"color {color}, focus_396",
            "set stick_radius, 0.30, focus_396",
            "set stick_radius, 0.22, substrate_all or cofactor_all",
        ]
    )
    lines.extend(_render_settings())
    focus_selection = "focus_396 or substrate_all"
    lines.extend(
        [
            f"orient ({focus_selection})",
            f"zoom ({focus_selection}), {zoom_buffer_angstrom:.1f}",
            f"ray {width}, {height}",
            f"png {output_png.as_posix()}, dpi=300",
            "quit",
        ]
    )
    return "\n".join(lines) + "\n"


def _png_to_pdf(png_path: Path, pdf_path: Path) -> None:
    with Image.open(png_path) as image:
        image.convert("RGB").save(pdf_path, "PDF", resolution=600.0)


def _run_pymol(pymol: str, script_path: Path, png_path: Path) -> None:
    proc = subprocess.run(
        [pymol, "-cq", str(script_path)], capture_output=True, text=True, check=False
    )
    if proc.returncode != 0:
        detail = (proc.stderr or proc.stdout).strip()
        raise RuntimeError(f"PyMOL failed for {script_path.name}:\n{detail[-4000:]}")
    if not png_path.is_file() or png_path.stat().st_size < 1000:
        raise RuntimeError(f"PyMOL did not create a usable render: {png_path}")


def render_structure_panels(
    *, config_path: Path, pocket_positions_path: Path, coordinate_dir: Path, output_dir: Path
) -> dict[str, Any]:
    pymol = shutil.which("pymol")
    if not pymol:
        raise FileNotFoundError("PyMOL executable not found")
    config = _read_json(config_path)
    pocket_rows = _read_csv(pocket_positions_path)
    focus_status = _focus_status_by_group(pocket_rows)
    render_config = config.get("render", {})
    output_dir.mkdir(parents=True, exist_ok=True)
    files: list[str] = []
    records: list[dict[str, Any]] = []
    with tempfile.TemporaryDirectory(prefix="acad_pymol_") as temp_dir:
        temp_root = Path(temp_dir)
        for group in GROUP_ORDER:
            group_config = config["groups"][group]
            pdb_id = group_config["pdb_id"]
            coordinate_path = coordinate_dir / f"{pdb_id}.cif"
            if not coordinate_path.is_file():
                raise FileNotFoundError(coordinate_path)
            png_path = output_dir / f"{group}_{pdb_id}.png"
            pdf_path = output_dir / f"{group}_{pdb_id}.pdf"
            focus_png = output_dir / f"{group}_{pdb_id}_MSA396.png"
            focus_pdf = output_dir / f"{group}_{pdb_id}_MSA396.pdf"
            overview_script = temp_root / f"{group}_{pdb_id}.pml"
            focus_script = temp_root / f"{group}_{pdb_id}_MSA396.pml"
            overview_script.write_text(
                build_pymol_script(
                    coordinate_path=coordinate_path,
                    output_png=png_path,
                    group=group,
                    group_config=group_config,
                    palette=config["palette"],
                    focus_status=focus_status[group],
                    width=int(render_config.get("width", 2400)),
                    height=int(render_config.get("height", 1800)),
                    zoom_buffer_angstrom=float(render_config.get("zoom_buffer_angstrom", 8.0)),
                    protein_cartoon_transparency=float(
                        render_config.get("protein_cartoon_transparency", 0.06)
                    ),
                ),
                encoding="utf-8",
            )
            focus_script.write_text(
                build_focus_pymol_script(
                    coordinate_path=coordinate_path,
                    output_png=focus_png,
                    group=group,
                    group_config=group_config,
                    palette=config["palette"],
                    contact=focus_status[group][396],
                    width=int(render_config.get("focus_width", 1600)),
                    height=int(render_config.get("focus_height", 1200)),
                    zoom_buffer_angstrom=float(
                        render_config.get("focus_zoom_buffer_angstrom", 5.5)
                    ),
                ),
                encoding="utf-8",
            )
            _run_pymol(pymol, overview_script, png_path)
            _run_pymol(pymol, focus_script, focus_png)
            _png_to_pdf(png_path, pdf_path)
            _png_to_pdf(focus_png, focus_pdf)
            files.extend(map(str, (png_path, pdf_path, focus_png, focus_pdf)))
            records.append(
                {
                    "group_id": group,
                    "pdb_id": pdb_id,
                    "png": str(png_path),
                    "pdf": str(pdf_path),
                    "focus_396_png": str(focus_png),
                    "focus_396_pdf": str(focus_pdf),
                    "engineered_label": group_config.get("engineered_label"),
                    "render_scope": render_config.get(
                        "render_scope",
                        "all modeled protein chains plus all configured ligand instances",
                    ),
                    "focus_chain": group_config["chain"],
                }
            )
    manifest = {
        "schema_version": 3,
        "palette": config["palette"],
        "render": render_config,
        "records": records,
    }
    manifest_path = output_dir / "structure_figure_manifest.json"
    manifest_path.write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8")
    files.append(str(manifest_path))
    return {"structure_count": len(records), "files": files, "manifest": str(manifest_path)}
