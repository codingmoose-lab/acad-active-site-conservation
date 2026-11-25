from acad_active_site_conservation.structure_rendering import (
    build_focus_pymol_script,
    build_pymol_script,
)


def test_build_pymol_script_uses_whole_structure_and_requested_palette(tmp_path):
    coordinate_path = tmp_path / "1JQI.cif"
    coordinate_path.write_text("data_1JQI\n", encoding="utf-8")
    output_png = tmp_path / "SCAD_1JQI.png"
    group_config = {
        "chain": "A",
        "substrate_component": "CAA",
        "cofactor_component": "FAD",
        "focus_pymol_resi": {"118": "94", "123": "98", "396": "367"},
        "engineered_pymol_resi": None,
    }
    palette = {
        "protein": "#D9D9D9",
        "ligand": "#2F6B3C",
        "fad": "#D7BD3F",
        "contact": "#F8ED62",
        "noncontact": "#DA2C43",
        "engineered": "#3FA66B",
    }

    script = build_pymol_script(
        coordinate_path=coordinate_path,
        output_png=output_png,
        group="SCAD",
        group_config=group_config,
        palette=palette,
        focus_status={118: True, 123: True, 396: False},
    )

    assert "bg_color white" in script
    assert "select protein_all, acad and polymer.protein" in script
    assert "select substrate_all, acad and resn CAA" in script
    assert "select cofactor_all, acad and resn FAD" in script
    assert "show cartoon, protein_all" in script
    assert "show sticks, substrate_all" in script
    assert "show sticks, cofactor_all" in script
    assert "select focus_118" in script
    assert "resi 94" in script
    assert "color acad_contact, focus_118" in script
    assert "color acad_noncontact, focus_396" in script
    assert "orient (protein_all or substrate_all or cofactor_all)" in script
    assert "zoom (protein_all or substrate_all or cofactor_all), 8.0" in script
    assert "ray 2400, 1800" in script
    assert f"png {output_png.as_posix()}, dpi=300" in script


def test_build_focus_pymol_script_centers_msa396_and_bound_substrate(tmp_path):
    coordinate_path = tmp_path / "1JQI.cif"
    coordinate_path.write_text("data_1JQI\n", encoding="utf-8")
    output_png = tmp_path / "SCAD_1JQI_MSA396.png"
    group_config = {
        "chain": "A",
        "substrate_component": "CAA",
        "cofactor_component": "FAD",
        "focus_pymol_resi": {"118": "94", "123": "98", "396": "367"},
        "engineered_pymol_resi": None,
    }
    palette = {
        "protein": "#D9D9D9",
        "ligand": "#2F6B3C",
        "fad": "#D7BD3F",
        "contact": "#F8ED62",
        "noncontact": "#DA2C43",
        "engineered": "#3FA66B",
    }
    script = build_focus_pymol_script(
        coordinate_path=coordinate_path,
        output_png=output_png,
        group="SCAD",
        group_config=group_config,
        palette=palette,
        contact=True,
    )
    assert "select focus_396" in script
    assert "chain A and resi 367" in script
    assert "focus_neighborhood" in script
    assert "focus_396 or substrate_all" in script
    assert "color acad_contact, focus_396" in script
    assert "ray 4800, 3600" in script
