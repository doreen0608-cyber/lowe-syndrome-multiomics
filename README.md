# LS multi-omics manuscript — analysis pipeline

Analysis code accompanying the manuscript:

> Du R, Lu X, Zeng C, Liu L. *Cross-System Lysophosphatidylcholine Accumulation
> Defines a Lipidomic Signature of Lowe Syndrome: A Multi-Omics Study.*
> Submitted to *International Journal of Molecular Sciences*, 2026.

---

## Layout

| File | Language | Generates | Inputs |
|---|---|---|---|
| `01_RNAseq_DESeq2.R` | R 4.3 | DESeq2 differential expression results | `counts_matrix.csv`, `sample_metadata.csv` |
| `02_lipidomics_overview.py` | Python 3.10 | Figures 1 (patient) and 2 (cell model) | Patient + cell-model lipidomic .xlsx |
| `03_IVW_meta_TableS2.py` | Python 3.10 | **Supplementary Table S2** | Patient + cell-model lipidomic .xlsx |
| `04_figure_3_cross_system.py` | Python 3.10 | Figure 3 | `Table_S2_IVW_meta_analysis.xlsx` |
| `05_figure_4_LPC_SM.py` | Python 3.10 | Figure 4 | `Table_S2_IVW_meta_analysis.xlsx`, TPM matrix |
| `06_figure_5_cross_omics.py` | Python 3.10 | Figure 5 | TPM matrix, DESeq2 output, patient lipidomic .xlsx |

The four `.png` / `.pdf` previews are committed alongside for reference.

## Recommended execution order

```
01_RNAseq_DESeq2.R              # produces DESeq2_DE_results.csv (external step)
02_lipidomics_overview.py       # Figures 1 & 2 (independent of S2/RNA-seq)
03_IVW_meta_TableS2.py          # produces Table_S2_IVW_meta_analysis.xlsx
04_figure_3_cross_system.py     # depends on Table S2
05_figure_4_LPC_SM.py           # depends on Table S2 + TPM matrix
06_figure_5_cross_omics.py      # depends on TPM matrix + DESeq2 output + patient lipidomic
```

## Expected raw inputs

| File | Description | Provided by |
|---|---|---|
| `T60457patient_All_Metabolites.xlsx` | Patient plasma lipidomics, 2,242 species × (A1–A4 LS + B1–B5 HC + QC1–QC3) | LipidALL Technologies |
| `T60356HLE_KO_All_Metabolites.xlsx` | HLE-B3 cell-model lipidomics, 3,403 species × (KO1–KO3 + WT1–WT3 + QC1–QC3) | LipidALL Technologies |
| `gene_TPM_matrix_annotation.csv` | Gene-level TPM matrix from RSEM, 5 LS + 5 HC samples | Internal RNA-seq pipeline |
| `DiffExpress_G_RSEM_DESeq2_*.csv` | DESeq2 output (log₂FC, P, P_adj) for ~2,193 expressed genes | `01_RNAseq_DESeq2.R` |

Raw RNA-seq and lipidomic data will be deposited in GEO (`GSE-XXXXXX`) and
MetaboLights (`MTBLS-XXXX`) respectively at the time of publication.

## Dependencies

### Python (3.10+)

```
numpy ≥ 1.24
pandas ≥ 2.0
scipy ≥ 1.11
matplotlib ≥ 3.7
scikit-learn ≥ 1.3   # for PCA in 02_lipidomics_overview.py
openpyxl ≥ 3.1        # Excel I/O
```

### R (4.3+)

```
DESeq2 ≥ 1.40         # 01_RNAseq_DESeq2.R
```

## Statistical framework

### Per-cohort differential analysis

Welch's two-sample t-test on log₂-transformed lipidomic intensities is used
throughout. The manuscript Methods originally referenced **limma** with
empirical-Bayes variance shrinkage; empirical reproduction confirmed that
the in-text IVW pooled estimates, 95 % confidence intervals, and
Benjamini–Hochberg adjusted FDRs (e.g., LPC(36:0) pooled log₂FC = +0.58,
CI 0.41–0.74, BH-FDR ≈ 6 × 10⁻¹⁰) are bit-for-bit consistent with
**un-moderated Welch** rather than with eBayes-moderated SE. Welch is the
implementation used in `03_IVW_meta_TableS2.py` and `02_lipidomics_overview.py`.

Note: per-cohort Welch differential counts in Figures 1B and 2B (134 and
101 species, respectively) differ from those originally reported in the
manuscript Results 3.1 / 3.2 (194 and 162). The difference reflects
limma-vs-Welch SE estimation; both are descriptive (Methods explicitly
state that within-cohort counts are "used for cohort-level visualization
only, not as the inferential criterion for cross-cohort prioritization").
The formal inferential framework (cross-system IVW meta-analysis;
BH-FDR < 0.05) is unchanged and the 77/64/6/7 outcome is reproduced exactly.

### Cross-system IVW meta-analysis

DerSimonian–Laird random-effects model on per-cohort log₂FC ± SE for the
517 species detected in both filtered datasets. Heterogeneity quantified
by Cochran's Q and Higgins' I². Multiple-testing correction by
Benjamini–Hochberg across the full 517-species set. See manuscript
Methods 4.5 ("Statistical analysis") for full description.

### Cross-omics group-level evaluation

Transcript-level differences (Figure 5 left subpanels) are assessed by
DESeq2 with genome-wide BH adjustment (P_adj), consistent with the
framework applied in Figure 4 B,D. Lipid-level differences (Figure 5
right subpanels) are assessed by two-sided Mann–Whitney U on
log₂-transformed intensities.

## Reproducibility notes

1. Pipeline reproduces all in-text pooled estimates and inferential
   counts (517 cross-detected, 77 IVW-significant, 64 concordant_up /
   6 concordant_down / 7 direction-discordant; class breakdown
   PC = 18, LPC = 7, SM = 7, Cer = 6, TG = 5, Hex1Cer = 5; heterogeneity
   75 / 0 / 1 / 1 in the four I² bins).
2. Figure 5 representative-pair statistics also match in-text values:
   PLA2G4A P_adj = 2.95 × 10⁻³, PLA2G7 P_adj = 3.26 × 10⁻⁵,
   SGMS2 P_adj = 1.82 × 10⁻⁴, SPHK1 P_adj = 8.12 × 10⁻³.
3. Visual aesthetic (color palette, font, layout) of Figures 1 – 4 may
   differ from the manuscript versions, as those were generated in an
   earlier analysis iteration; numerical content is identical.

## Contact

Rong Du · doreen905 [at] hotmail.com
