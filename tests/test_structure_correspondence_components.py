import importlib.util
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np


def _load_script_module():
    path = Path("scripts/09_generate_structure_correspondence_components.py")
    spec = importlib.util.spec_from_file_location("structure_components", path)
    if spec is None or spec.loader is None:
        raise RuntimeError(f"Cannot load {path}")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def test_manuscript_composite_writes_png_and_pdf(tmp_path):
    module = _load_script_module()
    local_components = []
    image = np.ones((120, 160, 3), dtype=float)
    image[25:95, 35:125, :] = 0.72

    for group in module.GROUPS:
        path = tmp_path / f"{group}.png"
        plt.imsave(path, image)
        local_components.append((f"{group} test", path))

    distance_plot = tmp_path / "distances.png"
    plt.imsave(distance_plot, image)
    sequence_plot = tmp_path / "sequence.png"
    plt.imsave(sequence_plot, image)
    output_base = tmp_path / "homologous_substrate_contact_comparison"

    module.manuscript_composite(local_components, distance_plot, sequence_plot, output_base)

    for suffix in (".png", ".pdf"):
        output = output_base.with_suffix(suffix)
        assert output.is_file()
        assert output.stat().st_size > 1000


def test_manuscript_composite_requires_all_groups(tmp_path):
    module = _load_script_module()
    distance_plot = tmp_path / "distances.png"
    plt.imsave(distance_plot, np.ones((20, 20, 3), dtype=float))

    try:
        module.manuscript_composite([], distance_plot, distance_plot, tmp_path / "out")
    except ValueError as exc:
        assert "Expected 4 local components" in str(exc)
    else:
        raise AssertionError("Expected ValueError")


def test_sequence_pattern_component_uses_source_frequencies(tmp_path):
    module = _load_script_module()
    patterns = {
        column: {
            group: {"dominant_residue": "Y", "dominant_frequency": 1.0} for group in module.GROUPS
        }
        for column in module.ROWS
    }
    patterns[118]["LCAD"] = {"dominant_residue": "L", "dominant_frequency": 0.6}
    counts = {"SCAD": 6, "MCAD": 11, "LCAD": 5, "IVD": 8}
    output = tmp_path / "sequence_patterns"
    module.sequence_pattern_component(patterns, counts, output)
    assert output.with_suffix(".png").stat().st_size > 1000
    assert output.with_suffix(".pdf").stat().st_size > 1000


def test_live_sequence_sources_preserve_observed_msa396_pattern():
    module = _load_script_module()
    patterns = module.read_sequence_patterns(
        Path("results/subfamily_positions/subfamily_positions.json")
    )
    counts = module.read_group_counts(Path("results/summary/group_summary.csv"))
    assert counts == {"SCAD": 6, "MCAD": 11, "LCAD": 5, "IVD": 8}
    assert {group: patterns[396][group]["dominant_residue"] for group in module.GROUPS} == {
        "SCAD": "Y",
        "MCAD": "Y",
        "LCAD": "Y",
        "IVD": "G",
    }
    assert all(patterns[396][group]["dominant_frequency"] == 1.0 for group in module.GROUPS)
    assert patterns[118]["LCAD"]["dominant_frequency"] == 0.6
    assert patterns[118]["MCAD"]["dominant_frequency"] == 10 / 11


def test_manuscript_wording_uses_structural_comparison():
    module = _load_script_module()
    source = Path(module.__file__).read_text(encoding="utf-8")
    assert 'panel_a": "MSA 396 local structural comparison"' in source
    assert "local structural correspondence" not in source


def test_sequence_pattern_component_avoids_redundant_title_and_note():
    source = Path("scripts/09_generate_structure_correspondence_components.py").read_text(
        encoding="utf-8"
    )
    assert 'ax.set_title("Sequence pattern at MSA 118, 123, and 396"' not in source
    assert "MSA 396: Tyr in all sampled" not in source


def test_msa396_closest_atom_pairs_match_independently_recovered_distances():
    module = _load_script_module()

    expected = {
        "SCAD": ("CD1", "O3", 3.052),
        "MCAD": ("CB", "O1'", 3.084),
        "LCAD": ("CB", "O1", 3.495),
        "IVD": ("CA", "C26", 4.307),
    }

    for group, (protein_atom, acyl_atom, distance) in expected.items():
        pair = module.MSA396_CLOSEST_PAIRS[group]
        assert pair["protein_atom"] == protein_atom
        assert pair["acyl_atom"] == acyl_atom
        assert round(pair["distance_angstrom"], 3) == distance


def test_msa396_atom_pair_annotations_are_not_tyr_oh_assumptions():
    module = _load_script_module()

    for group in ("SCAD", "MCAD", "LCAD"):
        assert module.MSA396_CLOSEST_PAIRS[group]["protein_atom"] != "OH"


def test_msa396_ivd_remains_outside_primary_four_angstrom_cutoff():
    module = _load_script_module()

    assert module.MSA396_CLOSEST_PAIRS["SCAD"]["distance_angstrom"] <= 4.0
    assert module.MSA396_CLOSEST_PAIRS["MCAD"]["distance_angstrom"] <= 4.0
    assert module.MSA396_CLOSEST_PAIRS["LCAD"]["distance_angstrom"] <= 4.0
    assert module.MSA396_CLOSEST_PAIRS["IVD"]["distance_angstrom"] > 4.0


def test_local_render_keeps_distance_geometry_without_pymol_text_labels():
    module = _load_script_module()
    source = Path(module.__file__).read_text(encoding="utf-8")
    assert "distance msa396_min_distance, msa396_protein_atom, msa396_acyl_atom" in source
    assert '"hide labels, msa396_min_distance"' in source
    assert '"label msa396_protein_atom, "' not in source
    assert '"pseudoatom msa396_distance_label, "' not in source


def test_local_annotations_do_not_misidentify_focus_residue_as_fad():
    source = Path("scripts/09_generate_structure_correspondence_components.py").read_text(
        encoding="utf-8"
    )
    annotation_block = source[
        source.index("        local_annotations = {") : source.index(
            "\n\n        framed_component(", source.index("        local_annotations = {")
        )
    ]
    assert '"FAD"' not in annotation_block
    for label in ("3.05 Å", "3.08 Å", "3.50 Å", "4.31 Å"):
        assert label in annotation_block


def test_figure_outputs_use_manuscript_panels_and_intermediate_directories():
    module = _load_script_module()
    source = Path(module.__file__).read_text(encoding="utf-8")
    assert module.OUTPUT_ROOT == Path("results/figures/acyl_coa_comparison")
    assert 'OUTPUT_ROOT / "manuscript"' in source
    assert 'OUTPUT_ROOT / "panels" / "msa396_local"' in source
    assert 'OUTPUT_ROOT / "panels" / "whole_structures"' in source
    assert 'OUTPUT_ROOT / "intermediate" / "pymol"' in source


def test_local_camera_targets_focus_and_acyl_region():
    module = _load_script_module()
    source = Path(module.__file__).read_text(encoding="utf-8")
    assert "select acyl_near396, substrate_all within 6.0 of focus396" in source
    assert '"orient (focus396 or acyl_near396)"' in source
    assert "zoom (focus396 or msa396_acyl_atom), 7.0" in source
    assert '"orient (focus396 or substrate_near396)"' not in source
