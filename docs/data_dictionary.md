# Data Dictionary

## Main columns

- `miRNA`: miRNA identifier.
- `Group`: Class label. `Significant` indicates disease-associated miRNA; `Random` indicates randomly selected control miRNA.
- `N`: miRNA sequence length.
- `freq_A`, `freq_C`, `freq_G`, `freq_U`: Nucleotide frequencies.
- `mean_mass`: Mean molecular mass calculated from nucleotide composition.
- `hydrogen_bonds`: Estimated hydrogen bond count.
- Gene-symbol columns: Binary predicted target-gene features from miRDB.
- `motif_*`: Binary sequence motif features indicating whether a 2-, 3-, or 4-nucleotide motif is present.
- `KEGG_*`: Binary KEGG pathway enrichment features.

## Training sets

Training sets contain both disease-associated miRNAs and randomly selected control miRNAs.

## Independent test sets

Independent test sets contain disease-associated miRNAs only and were used for external positive-class validation.
