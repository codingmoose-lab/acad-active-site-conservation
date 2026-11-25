"""Calculate ACAD sequence positions and acyl-group contacts for selected ligands."""
import argparse
import json
from pathlib import Path

from acad_active_site_conservation.ligand_state_comparison import run

if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--offline", action="store_true", help="Read available coordinate files without online requests")
    parser.add_argument("--skip-uniprot", action="store_true", help="Do not query UniProtKB")
    parser.add_argument("--skip-structure-download", action="store_true", help="Use locally available PDB coordinates")
    arguments = parser.parse_args()
    report = run(Path.cwd(), fetch=not (arguments.offline or arguments.skip_structure_download),
                 survey=not (arguments.offline or arguments.skip_uniprot))
    print(json.dumps({"sequence_count": report["sequence_alignment"]["sequence_count"],
                      "alignment_length": report["sequence_alignment"]["alignment_length"],
                      "human_scad_positions": report["sequence_alignment"]["human_scad_positions"],
                      "ligand_instance_count": report["ligand_contacts"]["ligand_instance_count"],
                      "distance_row_count": report["ligand_contacts"]["distance_row_count"],
                      "structures_with_coordinates": report["ligand_contacts"]["structures_with_coordinates"],
                      "structures_missing_coordinates": report["ligand_contacts"]["structures_missing_coordinates"],
                      "reviewed_uniprot_search": report.get("reviewed_uniprot_search", {}).get("groups", {})},
                     indent=2, sort_keys=True))
