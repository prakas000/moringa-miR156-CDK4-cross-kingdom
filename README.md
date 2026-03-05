# Computational Identification of Cross-Kingdom microRNA Compatibility Between *Moringa oleifera* miR156 and the Human CDK4 Transcript

**Authors:** Prakash Raj Govindaraj\*, Akaya Madu Pascal  
**Affiliation:** Moscow Institute of Physics and Technology, Moscow, Russia  
**Correspondence:** govindaradzh.p@phystech.edu  
**Status:** Preprint — submitted to bioRxiv

---

## Overview

This repository contains all analysis scripts, figures, and the manuscript for our computational study identifying predicted molecular compatibility between a conserved plant microRNA (**mol-miR156** from *Moringa oleifera*) and the human **CDK4** oncogene 3′UTR — a key cell-cycle regulator dysregulated in triple-negative breast cancer (TNBC).

> **Important:** This is a computational, hypothesis-generating study. Physiological delivery and functional repression of CDK4 by mol-miR156 are not demonstrated here. These findings establish a molecular framework for future experimental investigation.

---

## Key Findings

| Finding | Result |
|---|---|
| Alignment score (mol-miR156 vs CDK4) | 22 (Smith-Waterman) |
| Complementary motif length | 12 uninterrupted nucleotides |
| CDK4 3′UTR position | 383–394 (Ensembl ENST00000257904) |
| Predicted duplex free energy (ΔG) | −8.3 kcal/mol |
| Scrambled control score | 8 (vs 22 for original) |
| Secondary target (NF1) score | 24 |

---

## Repository Structure

```
├── README.md                                          # This file
├── Computational_identification_SUBMISSION_READY.docx # Full manuscript
├── figures/
│   ├── Figure3_Alignment.png                          # Nucleotide alignment diagram
│   └── Figure4_MFE_NegControl.png                     # Thermodynamic & specificity analysis
└── scripts/
    └── moringa_cdk4_analysis_corrected.R              # Full R analysis script
```

---

## Figures

### Figure 3 — Nucleotide-Resolution Alignment
![Figure 3](figures/Figure3_Alignment.png)

*Optimal Smith-Waterman local alignment maps a 12-nucleotide uninterrupted complementary motif to positions 383–394 of the CDK4 3′UTR.*

### Figure 4 — Thermodynamic and Specificity Analysis
![Figure 4](figures/Figure4_MFE_NegControl.png)

*Left: predicted duplex free energy (ΔG = −8.3 kcal/mol). Right: scrambled negative control confirms sequence-specific complementarity (2-fold enrichment in match length, ~3-fold in alignment score).*

---

## Reproducing the Analysis

### Requirements

**R packages:**
```r
install.packages(c("ggplot2", "reshape2"))
BiocManager::install(c("Biostrings", "pwalign", "biomaRt"))
```

**Python (for figures):**
```
matplotlib >= 3.7
numpy >= 1.24
```

### Run the R script

```r
source("scripts/moringa_cdk4_analysis_corrected.R")
```

The script will:
1. Load mol-miR156 and CDK4/NF1 sequences
2. Run Smith-Waterman pairwise alignment (antiparallel, as required for miRNA targeting)
3. Generate the alignment score heatmap (Figure 2)
4. Output alignment scores and motif positions

> **Note:** `set.seed(42)` is used for all random operations to ensure full reproducibility.

---

## Methods Summary

- **miRNA source:** mol-miR156 mature sequence from *Moringa oleifera* (Pirrò et al., 2016; miRBase)
- **Target sequences:** Human 3′UTRs retrieved from Ensembl via biomaRt (Durinck et al., 2009)
- **Alignment:** Smith-Waterman local alignment (Biostrings/pwalign R packages) against reverse complement of target (antiparallel configuration)
- **Threshold:** Score > 20 (requires >10 contiguous complementary nucleotides)
- **Thermodynamics:** Nearest-neighbour parameters at 37°C
- **Negative control:** Mononucleotide-composition-preserving scrambled sequence

---

## Citation

If you use this code or data, please cite:

> Govindaraj PR, Pascal AM. Computational identification of cross-kingdom microRNA compatibility between *Moringa oleifera* miR156 and the human CDK4 transcript. *bioRxiv* (2025). [DOI to be added upon posting]

---

## License

This repository is released under the [MIT License](LICENSE).

---

## Competing Interests

The authors declare no competing interests.
