from pathlib import Path

from acad_active_site_conservation.result_summary import build_result_summary

result = build_result_summary(
    sequence_metadata_path=Path("data/processed/primary_sequences.json"),
    alignment_path=Path("results/alignment/primary_aligned.fasta"),
    tree_path=Path("results/phylogeny/primary.treefile"),
    conservation_path=Path("results/conservation/residue_conservation.json"),
    contacts_path=Path("results/ligand_residue_contacts/ligand_residue_contacts.json"),
    subfamily_positions_path=Path("results/subfamily_positions/subfamily_positions.json"),
    output_dir=Path("results/summary"),
)
print("===== ACAD CONSERVATION SUMMARY =====")
for key, value in result.items():
    print(f"{key}={value}")
