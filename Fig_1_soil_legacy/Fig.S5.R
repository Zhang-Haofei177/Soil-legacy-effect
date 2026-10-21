# =============================================================================
# PCoA and PERMANOVA for Original soil samples (Niche = "Original")
# Based on Bray-Curtis dissimilarity
# 
# Inputs:
#   - 00_RawData/ASV_tables/Bacteria_ASV.csv
#   - 00_RawData/ASV_tables/AMF_ASV.csv
#   - 00_RawData/ASV_tables/Rhizobia_ASV.csv
#   - 00_RawData/Metadata/group.csv
#
# Outputs (in 08_Figures/Fig_1_soil_legacy/):
#   - Bacteria_PCoA_BrayCurtis.png
#   - AMF_PCoA_BrayCurtis.png
#   - Rhizobia_PCoA_BrayCurtis.png
# =============================================================================

# Load required packages
library(vegan)       # for vegdist, adonis2, cmdscale
library(ggplot2)
library(dplyr)

# -----------------------------------------------------------------------------
# 1. Paths and global settings
# -----------------------------------------------------------------------------
setwd("E:/施肥类型的遗留效应")

asv_files <- list(
  Bacteria  = "00_RawData/ASV_tables/Bacteria_ASV.csv",
  AMF       = "00_RawData/ASV_tables/AMF_ASV.csv",
  Rhizobia  = "00_RawData/ASV_tables/Rhizobia_ASV.csv"
)
metadata_file <- "00_RawData/Metadata/group.csv"
output_dir <- "08_Figures/Fig_1_soil_legacy"

dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

# Aesthetic settings
base_font_family <- "sans"
base_font_size_pt <- 6
line_width_mm <- 0.3 / 2.83465

trt_levels <- c("CK", "M", "NPK")
trt_colors <- c(
  CK  = "#3162A0",
  M   = "#3FBDA7",
  NPK = "#F08080"
)

# -----------------------------------------------------------------------------
# 2. Load metadata and filter original samples
# -----------------------------------------------------------------------------
metadata <- read.csv(metadata_file, header = TRUE)
# Assume columns: sample, treatment, Niche
metadata_orig <- metadata %>%
  filter(Niche == "Original") %>%
  mutate(treatment = factor(treatment, levels = trt_levels))
# Extract sample names
orig_samples <- metadata_orig$sample

# -----------------------------------------------------------------------------
# 3. Function to perform PCoA and PERMANOVA for one group
# -----------------------------------------------------------------------------
plot_pcoa <- function(asv_path, group_name) {
  
  # Read ASV table (rows = ASVs, columns = samples)
  asv <- read.csv(asv_path, header = TRUE, row.names = 1)
  
  # Keep only original samples (columns)
  asv_orig <- asv[, colnames(asv) %in% orig_samples, drop = FALSE]
  
  # Ensure the sample order matches metadata_orig
  # Transpose to samples × ASVs
  asv_t <- t(asv_orig)
  asv_t <- asv_t[orig_samples, ]  # reorder to match metadata_orig
  
  # Check that sample order is consistent
  if (!all(rownames(asv_t) == metadata_orig$sample)) {
    stop("Sample order mismatch for ", group_name)
  }
  
  # Compute Bray-Curtis distance
  dist_bc <- vegdist(asv_t, method = "bray")
  
  # PERMANOVA (adonis2)
  set.seed(123)
  permanova <- adonis2(dist_bc ~ treatment, data = metadata_orig, permutations = 999)
  r2 <- permanova$R2[1]
  pval <- permanova$`Pr(>F)`[1]
  
  # PCoA (using cmdscale)
  pcoa_res <- cmdscale(dist_bc, k = 2, eig = TRUE)
  # Extract eigenvalues for variance explained
  eig <- pcoa_res$eig
  var_exp <- eig / sum(eig) * 100
  pcoa_df <- as.data.frame(pcoa_res$points)
  colnames(pcoa_df) <- c("PCo1", "PCo2")
  pcoa_df$sample <- rownames(pcoa_df)
  # Merge with treatment info
  pcoa_df <- left_join(pcoa_df, metadata_orig, by = "sample")
  
  # Build the plot
  p <- ggplot(pcoa_df, aes(x = PCo1, y = PCo2, color = treatment)) +
    geom_point(size = 1.2, alpha = 0.8) +
    stat_ellipse(level = 0.95, linewidth = line_width_mm) +
    scale_color_manual(values = trt_colors) +
    labs(
      x = paste0("PCo1 (", round(var_exp[1], 1), "%)"),
      y = paste0("PCo2 (", round(var_exp[2], 1), "%)"),
      color = "Treatment"
    ) +
    # Annotate R² and p-value
    annotate(
      "text",
      x = Inf, y = -Inf,
      label = paste0("R² = ", round(r2, 3), ", p = ", ifelse(pval < 0.001, "< 0.001", round(pval, 3))),
      hjust = 1.1, vjust = -0.5,
      size = base_font_size_pt / 2.845,  # convert pt to mm? geom_text size is in mm? Actually it uses points; we set same as base
      family = base_font_family,
      color = "black"
    ) +
    theme_bw(base_size = base_font_size_pt, base_family = base_font_family) +
    theme(
      panel.grid = element_blank(),
      panel.border = element_rect(linewidth = line_width_mm, color = "black", fill = NA),
      axis.ticks = element_line(linewidth = line_width_mm, color = "black"),
      axis.text = element_text(size = base_font_size_pt, family = base_font_family, color = "black"),
      axis.title = element_text(size = base_font_size_pt, family = base_font_family),
      legend.text = element_text(size = base_font_size_pt, family = base_font_family),
      legend.title = element_text(size = base_font_size_pt, family = base_font_family),
      legend.key.size = unit(0.7, "lines"),
      plot.margin = margin(3, 3, 3, 3, unit = "pt")
    )
  
  # Save plot as PNG with dpi=300
  out_file <- file.path(output_dir, paste0(group_name, "_PCoA_BrayCurtis.pdf"))
  ggsave(
    out_file,
    plot = p,
    device = "pdf",
    width = 60, height = 40,   # adjust as needed
    units = "mm",
    dpi = 300
  )
  cat("  Saved:", out_file, "\n")
  
  # Print PERMANOVA result to console
  cat("\nPERMANOVA for", group_name, ":\n")
  print(permanova)
}

# -----------------------------------------------------------------------------
# 4. Run for each group
# -----------------------------------------------------------------------------
for (g in names(asv_files)) {
  cat("\nProcessing:", g, "\n")
  plot_pcoa(asv_files[[g]], g)
}

cat("\n========== All PCoA plots completed ==========\n")

