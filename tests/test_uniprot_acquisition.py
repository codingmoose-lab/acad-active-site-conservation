from acad_active_site_conservation.uniprot_acquisition import summarize_uniprot_entry


def _base_entry(reaction):
    return {
        "primaryAccession": "PTEST",
        "uniProtkbId": "TEST_HUMAN",
        "entryType": "UniProtKB reviewed (Swiss-Prot)",
        "proteinDescription": {"recommendedName": {"fullName": {"value": "Test ACAD"}}},
        "organism": {"scientificName": "Homo sapiens", "taxonId": 9606},
        "sequence": {"value": "MTEST", "length": 5},
        "comments": [{"commentType": "CATALYTIC ACTIVITY", "reaction": reaction}],
        "features": [{"type": "Active site", "location": {}}],
        "uniProtKBCrossReferences": [
            {"database": "PDB", "id": "1ABC"},
            {"database": "PDB", "id": "2DEF"},
        ],
        "references": [],
    }


def test_current_uniprot_reaction_object() -> None:
    payload = _base_entry(
        {
            "name": "A = B",
            "reactionCrossReferences": [{"database": "Rhea", "id": "RHEA:1"}],
            "evidences": [{"evidenceCode": "ECO:0000269"}],
        }
    )
    item = summarize_uniprot_entry(payload, "MCAD")
    assert item["pdb_ids"] == ["1ABC", "2DEF"]
    assert item["catalytic_activity"][0]["name"] == "A = B"
    assert item["catalytic_activity"][0]["reaction_cross_references"][0]["id"] == "RHEA:1"


def test_reaction_list_is_accepted() -> None:
    item = summarize_uniprot_entry(_base_entry([{"name": "A = B"}, {"name": "C = D"}]), "SCAD")
    assert [x["name"] for x in item["catalytic_activity"]] == ["A = B", "C = D"]


def test_reaction_string_is_accepted() -> None:
    item = summarize_uniprot_entry(_base_entry("A = B"), "IVD")
    assert item["catalytic_activity"] == [
        {"name": "A = B", "reaction_cross_references": [], "support": []}
    ]


def test_group_name_filter_excludes_very_long_chain_from_lcad() -> None:
    from acad_active_site_conservation.uniprot_acquisition import _matches_group_name

    group = {
        "recommended_name_contains": ["long-chain specific acyl-coa dehydrogenase"],
        "recommended_name_excludes": ["very long-chain", "very-long-chain"],
    }
    keep, reason = _matches_group_name(
        "Very long-chain specific acyl-CoA dehydrogenase, mitochondrial",
        group,
    )
    assert keep is False
    assert reason == "recommended_name_excluded"


def test_group_name_filter_retains_lcad_recommended_name() -> None:
    from acad_active_site_conservation.uniprot_acquisition import _matches_group_name

    group = {
        "recommended_name_contains": ["long-chain specific acyl-coa dehydrogenase"],
        "recommended_name_excludes": ["very long-chain", "very-long-chain"],
    }
    keep, reason = _matches_group_name(
        "Long-chain specific acyl-CoA dehydrogenase, mitochondrial",
        group,
    )
    assert keep is True
    assert reason == "retained"
