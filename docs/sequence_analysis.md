# ACAD sequence analysis

The primary sequence set contains reviewed UniProtKB entries assigned to SCAD, MCAD, LCAD, and IVD. Mitochondrial transit peptides are removed when UniProt provides an exact N-terminal transit-peptide boundary. If an exact boundary is absent, the full sequence is retained and the record is flagged in the sequence-boundary output.

The 30 analysis sequences are aligned with MAFFT L-INS-i. Alignment columns with more than 20% gaps are excluded from the primary conservation comparison. The maximum-likelihood tree is estimated from the same alignment with IQ-TREE model selection and 1,000 ultrafast bootstrap replicates. The tree is used to show sequence-group structure; residue differences are described as subfamily-associated rather than independent substrate-determining substitutions.

Per-column conservation is calculated as one minus Shannon entropy divided by log(20), with gaps omitted from the residue-frequency calculation. Structural contacts from the four fixed representative structures are mapped to alignment columns using UniProt residue numbers. A column is classified as acyl contact if any representative maps an acyl contact there; otherwise CoA contact, otherwise FAD contact, otherwise other. The original per-structure contact assignments remain available separately.

The primary residue-class comparison uses a Kruskal-Wallis test across acyl, CoA, FAD, and other columns. Three pairwise comparisons are fixed in advance: acyl versus CoA, acyl versus FAD, and acyl versus other. Pairwise tests use two-sided Mann-Whitney U statistics with Benjamini-Hochberg correction. Median conservation differences are accompanied by bootstrap confidence intervals.

Subfamily-associated positions are ranked descriptively. For each alignment column, the score combines mean within-group conservation with the Jensen-Shannon separation of amino-acid distributions among the four ACAD groups. Positions are not called causal specificity determinants. The ranking retains structural-contact annotations so that acyl-pocket positions can be interpreted separately from the rest of the protein.
