from acad_active_site_conservation.pdb_acquisition import summarize_entry, summarize_nonpolymer


def test_summarize_entry_extracts_resolution_and_nonpolymer_ids() -> None:
    payload = {
        "rcsb_entry_info": {
            "resolution_combined": [1.8],
            "structure_determination_methodology": "experimental",
        },
        "exptl": [{"method": "X-RAY DIFFRACTION"}],
        "rcsb_entry_container_identifiers": {
            "polymer_entity_ids": ["1"],
            "non_polymer_entity_ids": ["2", "3"],
        },
        "rcsb_accession_info": {"deposit_date": "2024-01-01"},
    }
    item = summarize_entry(payload, "8W0U")
    assert item["pdb_id"] == "8W0U"
    assert item["resolution_angstrom"] == 1.8
    assert item["nonpolymer_entity_ids"] == ["2", "3"]


def test_summarize_nonpolymer_extracts_component() -> None:
    payload = {
        "pdbx_entity_nonpoly": {"comp_id": "FAD", "name": "FLAVIN-ADENINE DINUCLEOTIDE"},
        "rcsb_nonpolymer_entity": {"formula_weight": 785.55},
    }
    item = summarize_nonpolymer(payload, "2")
    assert item["component_id"] == "FAD"
    assert "FLAVIN" in item["name"]


class _NotFoundResponse:
    status_code = 404

    def raise_for_status(self) -> None:
        import requests

        raise requests.HTTPError("404")

    def json(self):
        return {}


class _NotFoundSession:
    def get(self, url, timeout):
        return _NotFoundResponse()


def test_optional_reported_structure_can_be_unavailable() -> None:
    from acad_active_site_conservation.pdb_acquisition import PDBAcquireConfig, _get_json

    result = _get_json(
        _NotFoundSession(),
        "https://example.test/9X3I",
        PDBAcquireConfig(max_attempts=1),
        allow_not_found=True,
    )
    assert result is None
