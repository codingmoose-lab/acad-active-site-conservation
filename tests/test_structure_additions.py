import json
from pathlib import Path


def test_scad_current_structure_additions_are_recorded() -> None:
    root = Path(__file__).resolve().parents[1]
    data = json.loads((root / "config" / "structure_additions.json").read_text())
    ids = {x["pdb_id"] for x in data["groups"]["SCAD"]}
    assert ids == {"9X3I", "9X4S"}
