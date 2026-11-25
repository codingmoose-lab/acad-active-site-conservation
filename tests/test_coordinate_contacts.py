from pathlib import Path

from acad_active_site_conservation.coordinate_contacts import (
    identify_acyl_atoms,
    map_sequence_positions,
)


def test_identify_acyl_atoms_from_thioester_graph(tmp_path: Path):
    path = tmp_path / "LIG.cif"
    path.write_text(
        """data_LIG
loop_
_chem_comp_atom.atom_id
_chem_comp_atom.type_symbol
S1 S
CA C
OA O
C2 C
C3 C
CB C
NB N
loop_
_chem_comp_bond.atom_id_1
_chem_comp_bond.atom_id_2
_chem_comp_bond.value_order
S1 CA SING
CA OA DOUB
CA C2 SING
C2 C3 SING
S1 CB SING
CB NB SING
#
""",
        encoding="utf-8",
    )
    assert identify_acyl_atoms(path) == {"CA", "OA", "C2", "C3"}


def test_sequence_position_mapping_handles_terminal_targeting_peptide():
    structure = "ACDEFGHIK"
    uniprot = "MMMMACDEFGHIK"
    mapping, identity = map_sequence_positions(structure, uniprot)
    assert mapping[1] == 5
    assert mapping[9] == 13
    assert identity == 1.0


def test_sequence_position_mapping_keeps_engineered_mismatch_aligned():
    structure = "ACDAFG"
    uniprot = "ACDEFG"
    mapping, identity = map_sequence_positions(structure, uniprot)
    assert mapping[4] == 4
    assert identity == 5 / 6
