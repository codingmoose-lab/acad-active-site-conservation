# Sequence–structure evidence outputs

The figure set is generated from completed sequence, conservation, phylogeny, and experimental structure outputs. Figure generation does not select new candidate positions.

- `position_evidence.csv` joins dominant residue frequencies with representative acyl-contact distances for MSA 118, 123, and 396.
- `threshold_sensitivity.csv` records support across the prespecified 3.5, 4.0, 4.5, and 5.0 Å contact thresholds.
- `claim_evidence.json` records the MSA 396 sequence and contact values.
- PNG outputs use 600 dpi; PDF plot elements remain vector where possible. Existing PyMOL structure renders are reused rather than recomputing molecular geometry during layout.

The alignment-to-UniProt position tables are in `results/alignment/`. The per-ligand distance table and ligand identities are in `results/ligand_residue_contacts/`. Human SCAD structures 9X3I and 9X4S are compared separately at MSA 118, 123 and 396. The four-group residue classes and statistical comparisons retain their original four selected structures.

The human SCAD ligand comparison includes all four ligand instances from each of 9X3I and 9X4S. `human_scad_contact_summary.csv` gives the number of contacts at 4.0 Å and the minimum, median, and maximum distances across chains. `results/figures/human_scad_acyl_contacts.pdf` displays the individual chain distances. The tree in `sequence_structure_summary.pdf` is an unrooted maximum-likelihood phylogram whose branches are oriented for display with SCAD sequences together; no ancestral direction is implied by this orientation.
