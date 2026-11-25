import json
from pathlib import Path

from acad_active_site_conservation.sequence_analysis import (
    acquire_sequence_boundaries,
    measure_conservation,
    prepare_analysis_sequences,
    rank_subfamily_positions,
    run_iqtree,
    run_mafft,
    validate_sequence_analysis,
)

boundaries = acquire_sequence_boundaries(
    Path("data/acquired/functions.json"),
    Path("config/sequence_analysis.json"),
    Path("data/acquired/sequence_boundaries.json"),
)
print("===== ACAD SEQUENCE BOUNDARIES =====")
print(
    f"records={boundaries['record_count']} manual_boundary_check_required={str(boundaries['manual_boundary_check_required']).lower()}"
)

sequences = prepare_analysis_sequences(
    Path("data/acquired/functions.json"),
    Path("data/acquired/sequence_boundaries.json"),
    Path("config/sequence_analysis.json"),
    Path("data/processed/primary_mature.fasta"),
    Path("data/processed/primary_sequences.json"),
)
print("===== ACAD ANALYSIS SEQUENCES =====")
print(f"records={sequences['record_count']}")

alignment = run_mafft(
    Path("data/processed/primary_mature.fasta"),
    Path("results/alignment/primary_aligned.fasta"),
    Path("results/alignment/mafft.log"),
)
print("===== MULTIPLE SEQUENCE ALIGNMENT =====")
print(
    f"records={alignment['record_count']} alignment_length={alignment['alignment_length']} sha256={alignment['output_sha256']}"
)

sequence_config = json.loads(Path("config/sequence_analysis.json").read_text(encoding="utf-8"))
tree = run_iqtree(
    Path("results/alignment/primary_aligned.fasta"),
    Path("results/phylogeny"),
    int(sequence_config["conservation"]["random_seed"]),
)
print("===== ACAD PHYLOGENY =====")
print(f"treefile={tree['treefile']} sha256={tree['tree_sha256']}")

conservation = measure_conservation(
    Path("results/alignment/primary_aligned.fasta"),
    Path("data/processed/primary_sequences.json"),
    Path("results/ligand_residue_contacts/ligand_residue_contacts.json"),
    Path("config/sequence_analysis.json"),
    Path("results/conservation"),
)
print("===== RESIDUE CONSERVATION =====")
for label in ("acyl", "coa", "fad", "other"):
    print(
        f"{label}: n={conservation['class_counts'][label]} median={conservation['class_medians'][label]:.4f}"
    )

subfamily = rank_subfamily_positions(
    Path("results/conservation/residue_conservation.json"),
    Path("results/alignment/primary_aligned.fasta"),
    Path("data/processed/primary_sequences.json"),
    Path("config/sequence_analysis.json"),
    Path("results/subfamily_positions/subfamily_positions.json"),
)
print("===== ACAD SUBFAMILY POSITIONS =====")
print(
    f"ranked={subfamily['ranked_position_count']} candidates={subfamily['candidate_count']} acyl_contact_candidates={len(subfamily['acyl_contact_candidates'])}"
)

check = validate_sequence_analysis(
    Path("config/sequence_analysis.json"),
    Path("data/acquired/sequence_boundaries.json"),
    Path("data/processed/primary_sequences.json"),
    Path("results/alignment/primary_aligned.fasta"),
    Path("results/phylogeny/primary.treefile"),
    Path("results/conservation/residue_conservation.json"),
    Path("results/subfamily_positions/subfamily_positions.json"),
)
print("===== SEQUENCE-CONSERVATION CHECK =====")
print(
    f"records={check['record_count']} alignment_length={check['alignment_length']} primary_columns={check['primary_column_count']} candidates={check['candidate_count']} errors={len(check['errors'])} valid={str(check['valid']).lower()}"
)
for error in check["errors"]:
    print(f"ERROR {error}")
raise SystemExit(0 if check["valid"] else 1)
