# Soil legacy effect — figure & table script package

This folder is a **safe copy** of the original repository
(`E:/Github/Soil legacy effect`), fully renumbered to the **current manuscript**
(Fig. 1–6, Fig. S1–S14, Table S1–S9).

* Folders are named after the current figure/table numbers they produce.
* Where one script produces several items, all numbers appear in the folder name
  (e.g. `Fig3_FigS6_TableS5_TableS6/`).
* Scripts, sub-folders and figure outputs were renamed together, and every path
  inside the scripts was rewritten to match.

The original repository was not modified.

## Structure

```
.
├── README.md / INDEX.md / INDEX.csv
├── FINAL_FIGURES/                          final TIFFs (Fig1–6, FigS1–S14)
├── Fig1/                                   design schematic (no script)
├── Fig2/                                   soil legacies & starting communities
├── Fig3_FigS6_TableS5_TableS6/             PCoA, Mantel, iCAMP, SourceTracker
├── Fig4_FigS9_TableS3_TableS4/             networks, centrality, network tables
├── Fig5/                                   RES main panels a–c + RD panels d,e
├── Fig5_TableS7_TableS8_TableS9_FigS10_FigS14/
│                                           Tables S7–S9, current S10 and S14
├── Fig6_FigS11/                            N-cycling panels a–f + current S11
├── FigS1_FigS2/  FigS3/  FigS4/  FigS5/  FigS6/  FigS7_FigS8/
├── FigS12/  FigS13/  FigS14/
├── TableS1/                                manual note (primers)
├── TableS2/                                soil-property ANOVA
└── RawData/                                all inputs
```

> **Two Fig. 5 folders.** `Fig5/` holds the final revision scripts for panels
> a–c and d,e. `Fig5_TableS7_TableS8_TableS9_FigS10_FigS14/` holds the
> first-submission RES scripts that still generate Tables S7–S9, plus the
> scripts for current S10 and S14. They cover different parts of the paper.

## Running the scripts

* All scripts start with
  `setwd("E:/Github/Soil-legacy-effect-figures")`; outputs are written into the
  renumbered folders.
* Inputs are read from `RawData/` at the root.
* `baseline_pca.rds` is provided in `Fig5/`, `FigS12/`, `FigS13/` and
  `Fig6_FigS11/` for the scripts that need it.
* Cross-folder reads were updated, e.g.
  `FigS14/FigS14_correlates.R` reads
  `Fig5_TableS7_TableS8_TableS9_FigS10_FigS14/Tables/RES_soil_correlations_BH.csv`,
  and `Fig6_FigS11/Fig6E_anova_heatmap.R` reads `RES_sample_scores.csv` from the
  same folder.
* Source tracking (`Fig3_FigS6_TableS5_TableS6/Fig3FG_TableS5_TableS6/`) was run under QIIME with
  the bundled `SourceTracker2.r`; the R scripts there plot the exported results.
  Their original Linux input paths are retained as a record and must be pointed
  to the local files before rerunning.
* Network layouts for Fig. 4a–d were finished in Gephi
  (`Fig4_FigS9_TableS3_TableS4/Fig4ABCD_Gephi/*.gephi`).

## Not scripted

* **Fig. 1** — hand-drawn schematic (`FINAL_FIGURES/Fig1.tif`).
* **Table S1** — primers/thermal profiles assembled manually (`TableS1/README.md`).

## Software

R (≥ 4.2) with `readr`, `dplyr`, `tidyr`, `ggplot2`, `patchwork`, `vegan`,
`agricolae`, `multcompView`, `effectsize`, `car`, `linkET`, `ggrepel`,
`ggExtra`, `ggiraphExtra`. SourceTracker under QIIME; Gephi for network layout.
