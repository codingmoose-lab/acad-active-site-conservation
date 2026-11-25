import math
from pathlib import Path

from acad_active_site_conservation.sequence_analysis import (
    _bh_adjust,
    alignment_position_map,
    dominant_residue,
    extract_analysis_boundary,
    generalized_js,
    normalized_conservation,
)


def test_extract_analysis_boundary_uses_exact_transit_peptide():
    entry = {
        "sequence": {"value": "A" * 100},
        "features": [
            {
                "type": "Transit peptide",
                "location": {
                    "start": {"modifier": "EXACT", "value": 1},
                    "end": {"modifier": "EXACT", "value": 23},
                },
                "description": "Mitochondrion",
            }
        ],
    }
    result = extract_analysis_boundary(entry)
    assert result["analysis_start_uniprot"] == 24
    assert result["manual_boundary_check"] is False


def test_extract_analysis_boundary_keeps_full_sequence_without_exact_feature():
    entry = {"sequence": {"value": "A" * 100}, "features": []}
    result = extract_analysis_boundary(entry)
    assert result["analysis_start_uniprot"] == 1
    assert result["manual_boundary_check"] is True


def test_alignment_position_map_preserves_original_numbering():
    mapping = alignment_position_map("A-CDE", 31)
    assert mapping == {31: 1, 32: 3, 33: 4, 34: 5}


def test_conservation_extremes():
    assert math.isclose(normalized_conservation("AAAA"), 1.0)
    mixed = normalized_conservation("ACDEFGHIKLMNPQRSTVWY")
    assert mixed is not None
    assert math.isclose(mixed, 0.0, abs_tol=1e-12)


def test_generalized_js_separates_distinct_groups():
    same = generalized_js([list("AAAA"), list("AAAA"), list("AAAA"), list("AAAA")])
    distinct = generalized_js([list("AAAA"), list("CCCC"), list("DDDD"), list("EEEE")])
    assert same == 0.0
    assert distinct > 0.99


def test_dominant_residue():
    residue, frequency = dominant_residue("AAAC")
    assert residue == "A"
    assert frequency == 0.75


def test_bh_adjust_is_monotone_and_bounded():
    adjusted = _bh_adjust([0.01, 0.04, 0.03])
    assert all(0.0 <= x <= 1.0 for x in adjusted)
    assert adjusted[0] <= adjusted[1]


def test_iqtree_command_uses_supported_redo_and_single_thread(tmp_path, monkeypatch):
    alignment = tmp_path / "alignment.fasta"
    alignment.write_text(">A\nAAAA\n>B\nAAAT\n", encoding="utf-8")
    output_dir = tmp_path / "tree"
    seen = {}

    class Result:
        returncode = 0
        stdout = ""
        stderr = ""

    def fake_run(command, capture_output, text, check):
        seen["command"] = command
        prefix = command[command.index("--prefix") + 1]
        Path(prefix + ".treefile").write_text("(A,B);\n", encoding="utf-8")
        return Result()

    monkeypatch.setattr(
        "acad_active_site_conservation.sequence_analysis.find_executable",
        lambda names: "/usr/local/bin/iqtree3",
    )
    monkeypatch.setattr(
        "acad_active_site_conservation.sequence_analysis.subprocess.run",
        fake_run,
    )

    from acad_active_site_conservation.sequence_analysis import run_iqtree

    run_iqtree(alignment, output_dir, 20260915)
    assert "-redo" in seen["command"]
    assert "--redo" not in seen["command"]
    thread_index = seen["command"].index("-T")
    assert seen["command"][thread_index + 1] == "1"
    assert "AUTO" not in seen["command"]
    seed_index = seen["command"].index("-seed")
    assert seen["command"][seed_index + 1] == "20260915"
