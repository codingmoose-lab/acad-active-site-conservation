from pathlib import Path

from acad_active_site_conservation.homologous_position_evidence import (
    prepare_homologous_position_evidence,
)

if __name__ == "__main__":
    result = prepare_homologous_position_evidence(
        pocket_path=Path("results/summary/acyl_pocket_positions.csv"),
        group_summary_path=Path("results/summary/group_summary.csv"),
        output_dir=Path("results/sequence_structure_evidence"),
    )
    for k, v in result.items():
        print(f"{k}={v}")
