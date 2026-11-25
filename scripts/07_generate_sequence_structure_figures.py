from pathlib import Path

from acad_active_site_conservation.sequence_structure_visualization import generate_figures

result = generate_figures(
    tree_path=Path("results/phylogeny/primary.treefile"),
    conservation_path=Path("results/conservation/residue_conservation.json"),
    group_summary_path=Path("results/summary/group_summary.csv"),
    output_dir=Path("results/figures"),
)
print("===== SEQUENCE-STRUCTURE SUMMARY =====")
print(f"figure_count={result['figure_count']}")
for path in result["files"]:
    print(path)
