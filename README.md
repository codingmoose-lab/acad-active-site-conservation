# Substrate-contact residue variation across acyl-CoA dehydrogenases

Acyl-CoA dehydrogenases (ACADs) catalyze the FAD-dependent dehydrogenation of acyl-CoA thioesters. Their related protein folds accommodate acyl groups of different lengths and branching patterns. This study compares short-chain (SCAD), medium-chain (MCAD), long-chain (LCAD) and isovaleryl-CoA dehydrogenases (IVD) to identify homologous residues near their bound acyl groups.

Thirty reviewed UniProtKB proteins were included: six SCAD, eleven MCAD, five LCAD and eight IVD. A common multiple sequence alignment permits comparisons of residue conservation and ligand contacts at the same homologous positions. The sequence set is limited to the reviewed entries meeting the stated selection criteria; it is not a census of ACAD sequences.

## Sequence conservation and ACAD groups

![Phylogenetic grouping of 30 ACAD proteins, conservation by ligand-contact class and within-group sequence identity](results/figures/sequence_structure_summary.png)

The 30 sequences form four groups in the maximum-likelihood tree. Conservation was calculated at 383 alignment columns and compared among residues contacting the variable acyl group, the CoA portion, FAD or none of these ligand regions. The overall conservation distributions differed (Kruskal–Wallis, *p* = 1.82 × 10⁻⁴), but **none of the three acyl-contact comparisons was supported after Benjamini–Hochberg correction**. The analysis therefore does not indicate a general conservation difference between acyl-contact residues and the other residue classes.

## Homologous residues at the acyl-binding site

![Experimental ACAD structures and comparisons of homologous acyl-contact residues](results/figures/acyl_coa_comparison/manuscript/homologous_substrate_contact_comparison.png)

Four experimentally determined structures were used to measure heavy-atom distances to the variable acyl portion of their bound ligands: rat SCAD **1JQI**, pig MCAD **3MDE**, human LCAD **8W0U** and human IVD **9JQ5**. SCAD 1JQI and LCAD 8W0U contain acetoacetyl-CoA, which supplies occupied-pocket geometry rather than a preferred-substrate complex. IVD 9JQ5 carries the engineered E286A substitution.

At MSA position **396**, the sampled SCAD, MCAD and LCAD proteins contain Tyr, whereas the sampled IVD proteins contain Gly. The selected structures place these homologous residues close to the variable acyl group:

| Enzyme | Homologous residue | Minimum acyl distance |
|:--|:--|--:|
| SCAD | Y391 | 3.052 Å |
| MCAD | Y400 | 3.084 Å |
| LCAD | Y411 | 3.495 Å |
| IVD | G406 | 4.307 Å |

Three residues satisfy the 4.0 Å contact criterion; all four fall within 4.5 Å. The IVD Tyr/Gly difference was described previously, including its possible contribution to space for branched isovaleryl-CoA. These distances confirm residue proximity, not the effect of a Tyr-to-Gly substitution on catalytic activity or substrate preference.

MSA positions **118** and **123** also have differing residues among the four groups, but their contact distances are less consistent across the selected structures.

## Human SCAD with two bound acyl-CoA ligands

![Minimum distances from V118, L122 and Y391 to acyl groups in four chains of human SCAD structures 9X3I and 9X4S](results/figures/human_scad_acyl_contacts.png)

Human SCAD structures **9X3I** (butyryl-CoA) and **9X4S** (hexanoyl-CoA) provide an additional comparison at the three homologous positions. Each structure contains four ligand-bearing protein chains. At the 4.0 Å threshold:

| Human SCAD residue | Butyryl-CoA, 9X3I | Hexanoyl-CoA, 9X4S |
|:--|--:|--:|
| V118 (MSA 118) | 2/4 chains | 4/4 chains |
| L122 (MSA 123) | 4/4 chains | 4/4 chains |
| Y391 (MSA 396) | 4/4 chains | 4/4 chains |

Y391 and L122 contact the acyl group in every measured chain of both structures. The V118 contact varies among chains of the butyryl-CoA complex. These chains are part of two deposited structures, **not independent enzyme samples**; contact frequencies alone cannot establish a substrate-dependent residue effect.

## Biological limits and further tests

The four-family distance comparison uses one representative structure and one selected ligand instance per enzyme group. Sequence counts are small and unequal, and the bound ligand is not always the enzyme's preferred physiological substrate. The findings identify homologous positions suitable for substitution experiments and enzyme activity measurements across defined acyl-CoA substrates. Direct biochemical measurements would be needed to test the role of Y391/G406 and neighboring residues in substrate recognition.

The complete sequence alignment and residue-number tables are available under [`results/alignment/`](results/alignment/); structural distance tables are under [`results/ligand_residue_contacts/`](results/ligand_residue_contacts/). Sequence inclusion, structure selection and ligand-contact definitions are documented in [`docs/`](docs/).

## Relevant structural studies

- [Narayanan and colleagues (2024), human LCAD substrate cavities](https://doi.org/10.1038/s41598-024-63027-6)
- [Ju and colleagues (2025), human IVD substrate-bound structures](https://doi.org/10.34133/research.0661)
- [Bai and colleagues (2026), human SCAD with butyryl-CoA and hexanoyl-CoA](https://doi.org/10.3390/ijms27062657)

Protein and structure records: [UniProtKB](https://www.uniprot.org/) and [RCSB Protein Data Bank](https://www.rcsb.org/).
