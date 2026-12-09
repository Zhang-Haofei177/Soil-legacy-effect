# =============================================================================
# PCoA analysis for Bacteria, AMF, and Rhizobia
# Exactly follows original script (PCoA.R from Fig2 and FigS5)
# Only changes: treatments N0/N2/N4/N6 → CK/M/NPK
# =============================================================================

rm(list = ls())
library(tidyr)
library(reshape2)
library(ggplot2)
library(vegan)

setwd("E:/Github/Soil-legacy-effect-figures/")

# Load group data
group <- read.csv("RawData/Metadata/group.csv", header = TRUE)

# Function to perform PCoA analysis for a microbe (exact copy from original)
perform_pcoa_analysis <- function(microbe_name) {
  cat(paste("\n=== Analyzing", microbe_name, "===\n"))

  # Load data
  a <- read.csv(paste0("RawData/ASV_tables/", microbe_name, "_ASV.csv"),
                header = TRUE, row.names = 1)

  # CHANGED: select CK/M/NPK samples (NOT N0/N2/N4/N6)
  a2 <- a[grepl("CK|M|NPK", colnames(a))]
  # Exclude Original/O samples (exact same as original)
  a2 <- a2[!grepl("O", colnames(a2))]
  otu <- t(a2)

  # Prepare data frame
  df <- as.data.frame(otu)
  df$sample <- rownames(df)

  # Merge with group data
  a_g <- merge(df, group, by = "sample")
  rownames(a_g) <- a_g$sample
  a_g$sample <- NULL

  # Remove Original samples from group data
  a_g <- a_g[!grepl("O", rownames(a_g)), ]
  a_g <- a_g[rownames(otu), ]

  # Calculate Bray-Curtis distance
  distance <- vegdist(otu, method = 'bray')

  # Perform PCoA
  pcoa <- cmdscale(distance, k = (nrow(otu) - 1), eig = TRUE)
  pcoa_eig <- (pcoa$eig)[1:2] / sum(pcoa$eig)

  # Prepare sample site data
  sample_site <- data.frame({pcoa$point})[1:2]
  sample_site$sample <- rownames(sample_site)
  names(sample_site)[1:2] <- c('PCoA1', 'PCoA2')
  sample_site <- merge(sample_site, group, by = 'sample', all.x = TRUE)

  # CHANGED: Set factor levels for CK/M/NPK
  sample_site$treatment <- factor(sample_site$treatment,
                                   levels = c("CK", "M", "NPK"))
  sample_site$Niche <- factor(sample_site$Niche,
                               levels = c("Rootzone", "Rhizosphere", "Root", "Nodule"),
                               labels = c("RZS", "RS", "RE", "NE"))

  # PERMANOVA: Niche effect
  adonis_niche <- adonis2(distance ~ a_g$Niche, distance = "bray", permutations = 999)
  r2_niche <- round(adonis_niche$R2[1], 3)
  p_niche <- adonis_niche$`Pr(>F)`[1]
  p_niche_formatted <- ifelse(p_niche < 0.001, "<0.001", sprintf("%.3f", p_niche))

  # PERMANOVA: Treatment effect
  adonis_treatment <- adonis2(distance ~ a_g$treatment, distance = "bray", permutations = 999)
  r2_treatment <- round(adonis_treatment$R2[1], 3)
  p_treatment <- adonis_treatment$`Pr(>F)`[1]
  p_treatment_formatted <- ifelse(p_treatment < 0.001, "<0.001", sprintf("%.3f", p_treatment))

  # Niche Nitrogen Effects Index
  nne_index <- round(r2_niche / r2_treatment, 3)

  # Annotation text
  annotation_text <- paste0(
    "Niche: R² = ", r2_niche, ", p = ", p_niche_formatted, "\n",
    "Treatment: R² = ", r2_treatment, ", p = ", p_treatment_formatted, "\n",
    "NNE Index = ", nne_index
  )

  # CHANGED: 3 treatment colors instead of 4
  treat_colors <- c("CK" = "#3162A0", "M" = "#3FBDA7", "NPK" = "#F08080")

  # Create plot (exact same aesthetic as original)
  p <- ggplot(sample_site, aes(PCoA1, PCoA2)) +
    theme(
      panel.grid = element_line(color = 'gray', linetype = 2, size = 0.1),
      panel.background = element_rect(color = 'black', fill = 'transparent'),
      legend.key = element_rect(fill = 'transparent'),
      text = element_text(family = "sans"),
      legend.spacing.y = unit(-0.1, "cm")
    ) +
    geom_vline(xintercept = 0, color = 'gray', size = 0.4) +
    geom_hline(yintercept = 0, color = 'gray', size = 0.4) +
    guides(
      fill = guide_legend(order = 1),
      shape = guide_legend(order = 2),
      color = guide_legend(order = 3)
    ) +
    scale_shape_manual(values = c(15, 16, 17, 18)) +  # 4 niches (no Original)
    scale_color_manual(values = treat_colors) +
    geom_point(aes(color = treatment, shape = Niche),
               size = 2.5, alpha = 0.8) +
    labs(
      x = paste('PCoA axis1: ', round(100 * pcoa_eig[1], 2), '%'),
      y = paste('PCoA axis2: ', round(100 * pcoa_eig[2], 2), '%'),
      title = microbe_name
    ) +
    annotate('text',
             label = annotation_text,
             x = min(sample_site$PCoA1) + (max(sample_site$PCoA1) - min(sample_site$PCoA1)) * 0.02,
             y = max(sample_site$PCoA2) * 0.95,
             hjust = 0, vjust = 1,
             size = 3,
             colour = 'black',
             family = "sans")

  # Save plot
  ggsave(paste0("Fig3_FigS6_TableS5_TableS6/", microbe_name, "_PCoA.pdf"),
         plot = p, device = "pdf", dpi = 300, width = 4, height = 3)

  # Save data
  write.csv(sample_site,
            paste0("Fig3_FigS6_TableS5_TableS6/", microbe_name, "_PCoA_coordinates.csv"),
            row.names = FALSE)

  # Print results
  cat(paste0("Niche effect: R² = ", r2_niche, ", p = ", p_niche_formatted, "\n"))
  cat(paste0("Treatment effect: R² = ", r2_treatment, ", p = ", p_treatment_formatted, "\n"))
  cat(paste0("NNE Index = ", nne_index, "\n"))

  list(
    microbe = microbe_name,
    plot = p,
    data = sample_site,
    stats = data.frame(
      Microbe = microbe_name,
      R2_niche = r2_niche,
      p_niche = p_niche_formatted,
      R2_treatment = r2_treatment,
      p_treatment = p_treatment_formatted,
      NNE_index = nne_index
    )
  )
}

# Analyze all microbes
microbes <- c("Bacteria", "AMF", "Rhizobia")
all_results <- list()

for (microbe in microbes) {
  results <- perform_pcoa_analysis(microbe)
  all_results[[microbe]] <- results
}

# Combined statistics
combined_stats <- do.call(rbind, lapply(all_results, function(x) x$stats))
write.csv(combined_stats, "Fig3_FigS6_TableS5_TableS6/Fig3AB_PCoA_stats.csv",
          row.names = FALSE)

cat("\n========== SUMMARY ==========\n")
print(combined_stats)

# Combined plot (exact same as original)
library(patchwork)
p_bacteria <- all_results[["Bacteria"]]$plot + labs(title = NULL)
p_amf <- all_results[["AMF"]]$plot + labs(title = NULL)
p_rhizobia <- all_results[["Rhizobia"]]$plot + labs(title = NULL)

combined_plot <- (p_rhizobia|p_amf ) +
  plot_annotation(tag_levels = 'A') &
  theme(plot.tag = element_text(size = 12, face = "bold", family = "sans"))
combined_plot
ggsave("Fig3_FigS6_TableS5_TableS6/Fig3AB_PCoA.pdf",
       plot = combined_plot, device = "pdf", dpi = 300,
       width = 8, height = 3)

cat("\n========== PCoA COMPLETE ==========\n")
