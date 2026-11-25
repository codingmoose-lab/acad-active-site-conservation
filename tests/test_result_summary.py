import csv
import json

from acad_active_site_conservation.result_summary import (
    build_result_summary,
    group_identity_summary,
    representative_column_maps,
    unrooted_group_splits,
)


def test_group_identity_summary(tmp_path):
    alignment = tmp_path / "alignment.fasta"
    alignment.write_text(
        ">SCAD__A\nAAAA\n"
        ">SCAD__B\nAAAT\n"
        ">MCAD__A\nCCCC\n"
        ">MCAD__B\nCCCT\n"
        ">LCAD__A\nGGGG\n"
        ">LCAD__B\nGGGA\n"
        ">IVD__A\nTTTT\n"
        ">IVD__B\nTTTA\n",
        encoding="utf-8",
    )
    result = group_identity_summary(alignment)
    assert result["SCAD"]["sequence_count"] == 2
    assert result["SCAD"]["identity_median"] == 0.75


def test_unrooted_group_splits_handles_complement_side(tmp_path):
    tree_path = tmp_path / "tree.nwk"
    tree_path.write_text(
        "((MCAD__A,MCAD__B)100,(LCAD__A,LCAD__B)100,(IVD__A,IVD__B)100,(SCAD__A,SCAD__B)100);\n",
        encoding="utf-8",
    )
    result = unrooted_group_splits(tree_path)
    for group in ("SCAD", "MCAD", "LCAD", "IVD"):
        assert result[group]["unrooted_split_present"] is True
        assert result[group]["support"] == 100.0


def test_representative_column_maps_uses_mature_sequence_start(tmp_path):
    alignment = tmp_path / "alignment.fasta"
    alignment.write_text(
        ">SCAD__P1\nA-BC\n>MCAD__P2\nAB-C\n>LCAD__P3\nABC-\n>IVD__P4\n-ABC\n",
        encoding="utf-8",
    )
    metadata = {
        "records": [
            {
                "group_id": "SCAD",
                "accession": "P1",
                "sequence_id": "SCAD__P1",
                "analysis_start_uniprot": 10,
            },
            {
                "group_id": "MCAD",
                "accession": "P2",
                "sequence_id": "MCAD__P2",
                "analysis_start_uniprot": 20,
            },
            {
                "group_id": "LCAD",
                "accession": "P3",
                "sequence_id": "LCAD__P3",
                "analysis_start_uniprot": 30,
            },
            {
                "group_id": "IVD",
                "accession": "P4",
                "sequence_id": "IVD__P4",
                "analysis_start_uniprot": 40,
            },
        ]
    }
    contacts = {
        "groups": [
            {"group_id": "SCAD", "uniprot_accession": "P1"},
            {"group_id": "MCAD", "uniprot_accession": "P2"},
            {"group_id": "LCAD", "uniprot_accession": "P3"},
            {"group_id": "IVD", "uniprot_accession": "P4"},
        ]
    }

    maps = representative_column_maps(alignment, metadata, contacts)

    assert maps["SCAD"] == {1: 10, 3: 11, 4: 12}
    assert maps["MCAD"] == {1: 20, 2: 21, 4: 22}
    assert maps["LCAD"] == {1: 30, 2: 31, 3: 32}
    assert maps["IVD"] == {2: 40, 3: 41, 4: 42}


def test_build_result_summary_joins_representative_contacts(tmp_path):
    metadata = {
        "schema_version": 1,
        "record_count": 8,
        "manual_boundary_check_required": False,
        "records": [
            {
                "accession": f"{group}{index}",
                "group_id": group,
                "sequence_id": f"{group}__{group}{index}",
                "analysis_start_uniprot": 10,
            }
            for group in ("SCAD", "MCAD", "LCAD", "IVD")
            for index in (1, 2)
        ],
    }
    metadata_path = tmp_path / "metadata.json"
    metadata_path.write_text(json.dumps(metadata), encoding="utf-8")

    alignment_path = tmp_path / "alignment.fasta"
    alignment_path.write_text(
        ">SCAD__SCAD1\nAAAA\n>SCAD__SCAD2\nAAAT\n"
        ">MCAD__MCAD1\nCCCC\n>MCAD__MCAD2\nCCCT\n"
        ">LCAD__LCAD1\nGGGG\n>LCAD__LCAD2\nGGGA\n"
        ">IVD__IVD1\nTTTT\n>IVD__IVD2\nTTTA\n",
        encoding="utf-8",
    )

    tree_path = tmp_path / "tree.nwk"
    tree_path.write_text(
        "((SCAD__SCAD1,SCAD__SCAD2)100,"
        "(MCAD__MCAD1,MCAD__MCAD2)100,"
        "(LCAD__LCAD1,LCAD__LCAD2)100,"
        "(IVD__IVD1,IVD__IVD2)100);\n",
        encoding="utf-8",
    )

    conservation = {
        "schema_version": 1,
        "alignment_length": 4,
        "primary_column_count": 4,
        "class_counts": {"acyl": 1, "coa": 1, "fad": 1, "other": 1},
        "class_medians": {"acyl": 0.5, "coa": 0.8, "fad": 0.9, "other": 0.6},
        "kruskal_wallis": {"statistic": 3.0, "p_value": 0.2},
        "pairwise": [
            {
                "left": "acyl",
                "right": "coa",
                "n_left": 1,
                "n_right": 1,
                "median_left": 0.5,
                "median_right": 0.8,
                "median_difference": -0.3,
                "bootstrap_ci95": [-0.3, -0.3],
                "p_value": 1.0,
                "bh_adjusted_p": 1.0,
                "mannwhitney_u": 0.0,
            }
        ],
        "columns": [
            {
                "alignment_column": column,
                "primary_column": True,
                "groups": {},
            }
            for column in (1, 2, 3, 4)
        ],
    }
    conservation_path = tmp_path / "conservation.json"
    conservation_path.write_text(json.dumps(conservation), encoding="utf-8")

    contact_residue = {
        "uniprot_position": 10,
        "acyl_contact_3p5A": True,
        "acyl_contact_4p0A": True,
        "acyl_contact_4p5A": True,
        "acyl_contact_5p0A": True,
        "min_acyl_distance_angstrom": 3.2,
        "engineered_position": False,
    }
    contacts = {
        "schema_version": 1,
        "groups": [
            {
                "group_id": group,
                "uniprot_accession": f"{group}1",
                "residues": [contact_residue],
            }
            for group in ("SCAD", "MCAD", "LCAD", "IVD")
        ],
    }
    contacts_path = tmp_path / "contacts.json"
    contacts_path.write_text(json.dumps(contacts), encoding="utf-8")

    group_summary = {
        group: {
            "dominant_residue": residue,
            "dominant_frequency": 1.0,
        }
        for group, residue in {
            "SCAD": "A",
            "MCAD": "C",
            "LCAD": "G",
            "IVD": "T",
        }.items()
    }
    acyl_position = {
        "alignment_column": 1,
        "structural_class": "acyl",
        "acyl_support": 4,
        "coa_support": 0,
        "fad_support": 0,
        "family_conservation": 0.5,
        "between_group_js": 1.0,
        "mean_within_group_conservation": 1.0,
        "subfamily_score": 1.0,
        "different_dominant_residues": 4,
        "groups": group_summary,
    }
    subfamily = {
        "schema_version": 1,
        "ranked_position_count": 4,
        "candidate_count": 1,
        "positions": [acyl_position],
        "top_positions": [acyl_position],
        "acyl_contact_candidates": [acyl_position],
    }
    subfamily_path = tmp_path / "subfamily.json"
    subfamily_path.write_text(json.dumps(subfamily), encoding="utf-8")

    output_dir = tmp_path / "summary"
    result = build_result_summary(
        sequence_metadata_path=metadata_path,
        alignment_path=alignment_path,
        tree_path=tree_path,
        conservation_path=conservation_path,
        contacts_path=contacts_path,
        subfamily_positions_path=subfamily_path,
        output_dir=output_dir,
    )

    assert result["group_rows"] == 4
    assert result["pocket_rows"] == 1
    assert (output_dir / "key_results.json").is_file()

    with (output_dir / "acyl_pocket_positions.csv").open(encoding="utf-8", newline="") as handle:
        rows = list(csv.DictReader(handle))

    assert rows[0]["scad_representative_uniprot_position"] == "10"
    assert rows[0]["scad_acyl_contact_4p0A"] == "True"
    assert rows[0]["scad_min_acyl_distance_angstrom"] == "3.2"
