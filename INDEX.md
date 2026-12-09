# Index — current manuscript numbering → script → output

Every folder, script and display output now follows the **current** manuscript
numbering. Where one script produces several items, all numbers appear in the
folder name (e.g. `Fig3_FigS6_TableS5_TableS6/`).

Paths are relative to this folder.

---

## Main figures

### Fig. 1 — Experimental design
| Panels | Script | Output |
|---|---|---|
| a–e | — (hand-drawn schematic, Illustrator) | `FINAL_FIGURES/Fig1.tif` |

### Fig. 2 — Soil legacies and starting communities
| Panels | Script | Output |
|---|---|---|
| a, b | `Fig2/Fig2AB_radar_soil_nutrients_enzymes.R` | `Fig2/Fig2AB_radar.pdf` |
| c, d | `Fig2/Fig2CD_boxplots_EMF_pH.R` | `Fig2/Fig2C_boxplot_EMF.pdf`; `Fig2/Fig2D_boxplot_pH.pdf` |
| e, f | `Fig2/Fig2EF_RDA.R` | `Fig2/Fig2EF_RDA/Rhizobia_Original_RDA.pdf`; `AMF_Original_RDA.pdf` |
| g | `Fig2/Fig2GHI_mantel.R` | `Fig2/Fig2G_mantel_heatmap.pdf` |
| h, i | `Fig2/Fig2GHI_mantel.R` | `Fig2/Fig2HI_mantel_r_boxplot.pdf` |
| j, k | `Fig2/Fig2JKLM_ternary_enrichment.R` | `Fig2/Fig2J_rhizobia_ternary.pdf`; `Fig2/Fig2K_AMF_ternary.pdf` |
| l, m | `Fig2/Fig2JKLM_ternary_enrichment.R` | `Fig2/Fig2L_rhizobia_enriched.pdf`; `Fig2/Fig2M_AMF_enriched.pdf` |

### Fig. 3 — Differential transmission along the continuum
| Panels | Script | Output | Notes |
|---|---|---|---|
| a, b | `Fig3_FigS6_TableS5_TableS6/Fig3AB_PCoA.R` | `Fig3_FigS6_TableS5_TableS6/Fig3AB_PCoA.pdf` | stats `Fig3AB_PCoA_stats.csv` |
| c | `Fig3_FigS6_TableS5_TableS6/Fig3C_mantel.R` | `Fig3_FigS6_TableS5_TableS6/Fig3C_mantel.pdf` | |
| d, e | `Fig3_FigS6_TableS5_TableS6/Fig3DE_FigS6_iCAMP.R` | `Fig3_FigS6_TableS5_TableS6/Fig3DE_iCAMP.pdf` | also writes `FigS6/` |
| f | `Fig3_FigS6_TableS5_TableS6/Fig3FG_TableS5_TableS6/Fig3F_TableS5_source_tracker_rhizobia.R` | `Fig3_FigS6_TableS5_TableS6/Fig3FG_TableS5_TableS6/Fig3F_source_tracker_rhizobia.pdf` | |
| g | `Fig3_FigS6_TableS5_TableS6/Fig3FG_TableS5_TableS6/Fig3G_TableS6_source_tracker_AMF.R` | `Fig3_FigS6_TableS5_TableS6/Fig3FG_TableS5_TableS6/Fig3G_source_tracker_AMF.pdf` | |

### Fig. 4 — Cross-kingdom networks
| Panels | Script | Output | Notes |
|---|---|---|---|
| a–d | `Fig4_FigS9_TableS3_TableS4/Fig4ABCD_network_build.R` → Gephi | `Fig4_FigS9_TableS3_TableS4/Fig4ABCD_Gephi/RZS.pdf`, `RS.pdf`, `RE.pdf`, `NE.pdf` | data in `Network_Edges_*.csv` |
| e–h | `Fig4_FigS9_TableS3_TableS4/Fig4EFGH_TableS3_radar.R` | `Fig4_FigS9_TableS3_TableS4/Fig4EFGH_radar_Combined_4Niches.pdf` | |
| i, j | `Fig4_FigS9_TableS3_TableS4/Fig4IJK_FigS9_TableS4_nodes.R` | `Fig4_FigS9_TableS3_TableS4/Fig4IJ_key_nodes.pdf` | |
| k | `Fig4_FigS9_TableS3_TableS4/Fig4IJK_FigS9_TableS4_nodes.R` | `Fig4_FigS9_TableS3_TableS4/Fig4K_global_topology.pdf` | |

### Fig. 5 — Root economics strategies
| Panels | Script | Output | Notes |
|---|---|---|---|
| a, c | `Fig5/Fig5AC_main_R2.R` | `Fig5/Fig5AC_main_R2.pdf` | radar (a) and treatment R² (c) |
| b | `Fig5/Fig5B_PCA.R` (older `Fig5B_PCA_v1.R`) | `Fig5/Fig5B_PCA.pdf` | PCA with marginal violins |
| d, e | `Fig5/Fig5DE_RD_redundancy/Fig5DE_RD_redundancy.R` | `Fig5/Fig5DE_RD_redundancy/Fig5DE_regression.pdf` | stats: `Fig5C_axis_R2_stats.R`, `Fig5DE_loadings_check.R` |

Final composite: Illustrator `manuscript/Figures/改图/Fig.5new.ai`; TIFF `FINAL_FIGURES/Fig5.tif`.

### Fig. 6 — Nitrogen cycling
| Panels | Script | Output | Notes |
|---|---|---|---|
| a, b | `Fig6_FigS11/Fig6AB_triangles.R` | `Fig6_FigS11/Fig6AB_triangles.pdf` | layout folder `Fig6AB_triangle_layout/` |
| c, d | `Fig6_FigS11/Fig6CD_nifH_bars.R` | `Fig6_FigS11/Fig6CD_nifH_bars.pdf` | |
| e | `Fig6_FigS11/Fig6E_anova_heatmap.R` | `Fig6_FigS11/Fig6E_ANOVA.pdf` | |
| f | `Fig6_FigS11/Fig6F_composite/Fig6F_composite.R` | `Fig6_FigS11/Fig6F_composite/Fig6F_composite.pdf` | |
| (support) | `Fig6_FigS11/Fig6_support_within_niche.R` | — | within-niche correlations |

Final composite: Illustrator `manuscript/Figures/改图/Fig.6再改2.ai`; TIFF `FINAL_FIGURES/Fig6.tif`.

---

## Supporting figures

| Current | Script | Output |
|---|---|---|
| S1 | `FigS1_FigS2/FigS1_FigS2_bars.R` | `FigS1_FigS2/FigS1_nutrients.pdf` |
| S2 | `FigS1_FigS2/FigS1_FigS2_bars.R` | `FigS1_FigS2/FigS2_enzymes.pdf` |
| S3 | `FigS3/FigS3_composition.R` | `FigS3/FigS3A_rhizobia_composition.pdf`; `FigS3B_AMF_composition.pdf` |
| S4 | `FigS4/FigS4_richness.R` | `FigS4/Rhizobia_alpha_combined.pdf`; `Bacteria_alpha_combined.pdf`; `AMF_alpha_combined.pdf` |
| S5 | `FigS5/FigS5_PCoA_OFS.R` | `FigS5/Rhizobia_PCoA_BrayCurtis.pdf`; `FigS5/Bacteria_PCoA_BrayCurtis.pdf`; `FigS5/AMF_PCoA_BrayCurtis.pdf` |
| S6 | `Fig3_FigS6_TableS5_TableS6/Fig3DE_FigS6_iCAMP.R` | `FigS6/FigS6_iCAMP_OFS.pdf` |
| S7 | `FigS7_FigS8/FigS7_FigS8_NCM.R` | `FigS7_FigS8/FigS7A_NCM_rhizobia_treatment.pdf`; `FigS7B_NCM_AMF_treatment.pdf` |
| S8 | `FigS7_FigS8/FigS7_FigS8_NCM.R` | `FigS7_FigS8/FigS8A_NCM_rhizobia_niche.pdf`; `FigS8B_NCM_AMF_niche.pdf` |
| S9 | `Fig4_FigS9_TableS3_TableS4/Fig4IJK_FigS9_TableS4_nodes.R` | `Fig4_FigS9_TableS3_TableS4/FigS9_centrality.pdf` |
| S10 | `Fig5_TableS7_TableS8_TableS9_FigS10_FigS14/FigS10_nodule_traits.R` | `Fig5_TableS7_TableS8_TableS9_FigS10_FigS14/FigS10_nodule_RES_heatmap.pdf`; `FigS10_nodule_soil_heatmap.pdf` |
| S11 | `Fig6_FigS11/FigS11_gene_abundance.R` | `Fig6_FigS11/FigS11_gene_abundance.pdf` |
| S12 | `FigS12/FigS12_null_model.R` | `FigS12/FigS12_null.pdf` |
| S13 | `FigS13/FigS13_RES.R` (older `FigS13_RES_v1.R`, `FigS13_RES_v0.R`) | `FigS13/FigS13_RES.pdf` |
| S14 | `FigS14/FigS14_correlates.R` | `FigS14/FigS14_correlates.pdf` |

Supporting PC1/PC2 scripts for S14 are in
`Fig5_TableS7_TableS8_TableS9_FigS10_FigS14/FigS14_support/`.

---

## Supporting tables

| Current | Script | Key output |
|---|---|---|
| S1 | — | `TableS1/README.md` (primers assembled manually) |
| S2 | `TableS2/TableS2_soil_ANOVA.R` | `TableS2/Supplementary_Table_S2.csv` |
| S3 | `Fig4_FigS9_TableS3_TableS4/Fig4EFGH_TableS3_radar.R` | `Fig4_FigS9_TableS3_TableS4/TableS3_topology_<niche>.csv`; `SubNetwork_Topology_ThreeLineTable_All.csv` |
| S4 | `Fig4_FigS9_TableS3_TableS4/Fig4IJK_FigS9_TableS4_nodes.R` | `Fig4_FigS9_TableS3_TableS4/TableS4_key_nodes.csv`; `TableS4_key_nodes.docx` |
| S5 | `Fig3_FigS6_TableS5_TableS6/Fig3FG_TableS5_TableS6/Fig3F_TableS5_source_tracker_rhizobia.R` | `Fig3_FigS6_TableS5_TableS6/Fig3FG_TableS5_TableS6/TableS5_source_tracker_rhizobia_letters.csv` |
| S6 | `Fig3_FigS6_TableS5_TableS6/Fig3FG_TableS5_TableS6/Fig3G_TableS6_source_tracker_AMF.R` | `Fig3_FigS6_TableS5_TableS6/Fig3FG_TableS5_TableS6/TableS6_source_tracker_AMF_letters.csv` |
| S7 | `Fig5_TableS7_TableS8_TableS9_FigS10_FigS14/TableS7_phenotype_anova.R` | `Fig5_TableS7_TableS8_TableS9_FigS10_FigS14/Tables/TableS7_phenotype_summary.csv` |
| S8 | `Fig5_TableS7_TableS8_TableS9_FigS10_FigS14/TableS8_TableS9_RES_PCA.R` | `Fig5_TableS7_TableS8_TableS9_FigS10_FigS14/Tables/TableS8_RES_PCA_loadings.csv` |
| S9 | `Fig5_TableS7_TableS8_TableS9_FigS10_FigS14/TableS8_TableS9_RES_PCA.R` | `Fig5_TableS7_TableS8_TableS9_FigS10_FigS14/Tables/TableS9_RES_centroids.csv` |

---

## Final artwork

`FINAL_FIGURES/Fig1.tif` … `Fig6.tif`, `FigS1.tif` … `FigS14.tif`.
