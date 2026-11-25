"""Sequence and structural coordinate validation for the selected ACAD complexes."""
import csv
from pathlib import Path

import pytest
from Bio.PDB.MMCIF2Dict import MMCIF2Dict

from acad_active_site_conservation.sequence_sampling import (
    alignment_positions, reviewed_sequence_selection,
)
from acad_active_site_conservation.ligand_state_comparison import evaluate_structure, ligand_instances, summarize_scad_ligand_contacts
from acad_active_site_conservation.coordinate_contacts import _atom_table
from acad_active_site_conservation.file_tables import read_json

ROOT = Path(__file__).resolve().parents[1]


def test_alignment_sequence_position_tables(tmp_path):
    info = alignment_positions(ROOT, tmp_path)
    assert info["sequence_count"] == 30
    assert info["alignment_length"] == 423
    assert info["group_sequence_counts"] == {"SCAD": 6, "MCAD": 11, "LCAD": 5, "IVD": 8}
    assert info["representative_positions"]["SCAD"]["396"] == 391
    assert info["representative_positions"]["IVD"]["396"] == 406
    assert info["human_scad_positions"] == {"118": 118, "123": 122, "396": 391}
    with (tmp_path / "msa_sequence_positions.csv").open(newline="", encoding="utf-8") as handle:
        assert len(list(csv.DictReader(handle))) == 30 * 423


def test_reviewed_sequence_selection(tmp_path):
    info = reviewed_sequence_selection(ROOT, tmp_path)
    assert info["analyzed_sequence_count"] == 30
    assert (tmp_path / "reviewed_uniprot_selection.csv").exists()


@pytest.mark.parametrize("pdb,component,count", [
    ("1JQI", "CAA", 2), ("3MDE", "CO8", 2), ("8W0U", "CAA", 2), ("9JQ5", "IVC", 4),
])
def test_ligand_instance_counts(pdb, component, count):
    cif = MMCIF2Dict(str(ROOT / f"data/structures/pdb/{pdb}.cif"))
    instances = ligand_instances(_atom_table(cif), component)
    assert len(instances) == count
    assert len({key for key, _ in instances}) == count


@pytest.mark.parametrize("pdb,component,accession,positions,expected", [
    ("1JQI", "CAA", "P15651", {118: 118, 123: 122, 396: 391}, 3.052),
    ("3MDE", "CO8", "P41367", {118: 123, 123: 128, 396: 400}, 3.084),
    ("8W0U", "CAA", "P28330", {118: 136, 123: 140, 396: 411}, 3.495),
    ("9JQ5", "IVC", "P26440", {118: 131, 123: 135, 396: 406}, 4.307),
])
def test_selected_complex_contact_distances(pdb, component, accession, positions, expected):
    instances, contacts = evaluate_structure(
        ROOT / f"data/structures/pdb/{pdb}.cif",
        ROOT / f"data/structures/components/{component}.cif",
        accession, read_json(ROOT / "data/acquired/functions.json"), positions, pdb, component, {"A"},
    )
    assert len(instances) == 1
    row = next(item for item in contacts if item["alignment_position"] == 396)
    assert row["minimum_acyl_distance_angstrom"] == expected


@pytest.mark.parametrize("pdb,component,counts", [
    ("9X3I", "BCO", {118: 2, 123: 4, 396: 4}),
    ("9X4S", "HXC", {118: 4, 123: 4, 396: 4}),
])
def test_human_scad_acyl_contacts_across_four_chains(pdb, component, counts):
    instances, rows = evaluate_structure(
        ROOT / f"data/structures/pdb/{pdb}.cif",
        ROOT / f"data/structures/components/{component}.cif",
        "P16219", read_json(ROOT / "data/acquired/functions.json"),
        {118: 118, 123: 122, 396: 391}, pdb, component,
    )
    assert len(instances) == 4
    assert {row["author_chain"] for row in instances} == {"A", "B", "C", "D"}
    assert len(rows) == 12
    for column, count in counts.items():
        assert sum(row["contact_4A"] for row in rows if row["alignment_position"] == column) == count


def test_scad_contact_summary_preserves_between_chain_differences(tmp_path):
    rows = []
    for pdb, component in (("9X3I", "BCO"), ("9X4S", "HXC")):
        _, contact_rows = evaluate_structure(
            ROOT / f"data/structures/pdb/{pdb}.cif",
            ROOT / f"data/structures/components/{component}.cif",
            "P16219", read_json(ROOT / "data/acquired/functions.json"),
            {118: 118, 123: 122, 396: 391}, pdb, component,
        )
        rows.extend(contact_rows)
    report = summarize_scad_ligand_contacts(rows, tmp_path / "contacts.csv")
    assert report["ligand_instance_count"] == 8
    assert report["contact_4A_counts"]["9X3I"] == {"118": 2, "123": 4, "396": 4}
    assert report["contact_4A_counts"]["9X4S"] == {"118": 4, "123": 4, "396": 4}
    with (tmp_path / "contacts.csv").open(newline="", encoding="utf-8") as handle:
        data = list(csv.DictReader(handle))
    assert len(data) == 6
    assert next(row for row in data if row["pdb_id"] == "9X3I" and row["alignment_position"] == "118")["maximum_distance_angstrom"] == "4.971"
