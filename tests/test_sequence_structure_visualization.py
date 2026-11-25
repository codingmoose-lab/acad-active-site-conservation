from pathlib import Path

import acad_active_site_conservation.sequence_structure_visualization as visualization


def test_original_figure1_public_contract_is_present():
    assert callable(visualization.make_sequence_structure_summary)
    assert callable(visualization.generate_figures)


def test_original_figure1_output_contract_is_preserved():
    source = Path(visualization.__file__).read_text(encoding="utf-8")

    assert "def make_sequence_structure_summary(" in source
    assert "def generate_figures(" in source
    assert "sequence_structure_summary.png" in source
    assert "sequence_structure_summary.pdf" in source


def test_rejected_visualization_api_is_absent():
    source = Path(visualization.__file__).read_text(encoding="utf-8")

    rejected = (
        "make_contact_distance_panel",
        "make_threshold_panel",
        "make_evidence_design",
        "make_figure1",
        "make_figure2",
        "figure1_sequence_analysis",
        "figure2_homologous_pockets",
        "figure3_evidence_design",
    )

    for name in rejected:
        assert name not in source


def test_display_orientation_preserves_sequence_tree_distances(tmp_path):
    from Bio import Phylo
    tree_file = Path(__file__).resolve().parents[1] / "results/phylogeny/primary.treefile"
    tree = Phylo.read(tree_file, "newick")
    tips = [tip.name for tip in tree.get_terminals()]
    distances = {(a, b): tree.distance(a, b) for a in tips for b in tips if a < b}
    tree.root_with_outgroup([tip for tip in tree.get_terminals() if not tip.name.startswith("SCAD__")])
    assert sorted(tip.name for tip in tree.get_terminals()) == sorted(tips)
    assert any({tip.name for tip in clade.get_terminals()} == {t for t in tips if t.startswith("SCAD__")}
               for clade in tree.get_nonterminals())
    for (a, b), distance in distances.items():
        assert abs(tree.distance(a, b) - distance) < 1e-8
