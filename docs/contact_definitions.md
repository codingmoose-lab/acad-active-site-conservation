# ACAD structural contact definitions

Four representative structures are used: SCAD 1JQI, MCAD 3MDE, LCAD 8W0U, and IVD 9JQ5. The first three are used as deposited wild-type structures. IVD 9JQ5 contains the engineered E286A catalytic-base substitution; UniProt position 286 is therefore marked as engineered and is excluded from residue interpretation.

Protein-ligand contacts use heavy atoms only. The primary distance threshold is 4.0 Å. Contact sets are also measured at 3.5, 4.5, and 5.0 Å for sensitivity checks.

For acyl-CoA ligands, the variable acyl group is identified from the chemical-component bond graph. The thioester sulfur is located, the sulfur-bound carbonyl carbon is identified, and the connected heavy-atom component on the carbonyl side is treated as the variable acyl group. The remaining heavy atoms form the CoA portion. This avoids relying on atom-name conventions that differ among PDB chemical components.

FAD contacts are measured against all FAD heavy atoms. CoA and acyl contacts are stored independently; a residue can contact more than one ligand region. The catalytic base is recorded separately rather than treated as a statistical residue class.

The configured substrate instance uses author chain A. Contacts are measured from that ligand instance to all modeled protein chains present in the deposited coordinate file, allowing residues contributed by a partner subunit to be retained. Protein residues are mapped to the linked UniProt sequence before group-level comparison.

SCAD 1JQI contains acetoacetyl-CoA as an inhibitor and is used only to locate the occupied acyl pocket. LCAD 8W0U similarly supplies occupied acyl-pocket geometry without being described as a preferred physiological substrate complex. MCAD 3MDE contains octanoyl-CoA. IVD 9JQ5 contains isovaleryl-CoA but carries E286A as noted above.

Ligand-state distances for human SCAD 9X3I and 9X4S are reported separately at MSA 118, 123 and 396. Their UniProt positions are obtained from the saved 30-sequence alignment for P16219. The four-group residue-class assignments and reported comparisons are calculated using 1JQI, 3MDE, 8W0U and 9JQ5.

For the two human SCAD complexes (9X3I and 9X4S), contacts are measured separately for the ligand associated with each of the four protein chains A–D. Counts and distance ranges describe differences between chains of the same deposited structure; the chains are not independent protein sequences or experimental replicates. The original four-group contact assignments remain based on one ligand instance per selected structure.
