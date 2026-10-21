# =============================================================================
# Alpha diversity analysis and boxplots (combined x-axis layout)
# 
# This script generates boxplots for Richness and Shannon index across all
# treatment-niche combinations on a single x-axis, with grey background blocks
# separating niches. Significance letters (Tukey HSD) are added per niche.
#
# Inputs:
#   - 00_RawData/ASV_tables/Bacteria_ASV_rarefaction.csv
#   - 00_RawData/ASV_tables/AMF_ASV_rarefaction.csv
#   - 00_RawData/ASV_tables/Rhizobia_ASV_rarefaction.csv
#   - 00_RawData/Metadata/group.csv
#
# Outputs (in 08_Figures/Fig_1_soil_legacy/):
#   - Bacteria_alpha_combined.pdf
#   - AMF_alpha_combined.pdf
#   - Rhizobia_alpha_combined.pdf
#   - Also saves alpha indices as CSV.
# =============================================================================

rm(list = ls())
library(vegan)
library(dplyr)
library(ggplot2)
library(agricolae)
library(patchwork)
set.seed(123)

# =============================================================================
# 1. Paths and global settings
# =============================================================================

setwd("E:/施肥类型的遗留效应")

asv_files <- list(
  Bacteria  = "00_RawData/ASV_tables/Bacteria_ASV.csv",
  AMF      = "00_RawData/ASV_tables/AMF_ASV.csv",
  Rhizobia = "00_RawData/ASV_tables/Rhizobia_ASV.csv"
)
metadata_file <- "00_RawData/Metadata/group.csv"
output_dir <- "08_Figures/Fig_1_soil_legacy"
if (!dir.exists(output_dir)) dir.create(output_dir, recursive = TRUE)

# Style settings
base_font_family <- "sans"
base_font_size_pt <- 6
line_width_pt <- 0.1
line_width_mm <- line_width_pt / 2.83465

treatment_levels <- c("CK", "M", "NPK")
treat_colors <- c("CK" = "#3162A0", "M" = "#3FBDA7", "NPK" = "#F08080")
niche_levels <- c("Original", "Rootzone", "Rhizosphere", "Root", "Nodule")
niche_labels <- c("MFS", "RZS", "RS", "RE", "NE")

# Order of combinations: loop over niches, then treatments
comb_levels <- c()
for (n in niche_labels) {
  for (t in treatment_levels) {
    comb_levels <- c(comb_levels, paste(t, n, sep = "_"))
  }
}

# =============================================================================
# 2. Alpha diversity calculation function
# =============================================================================

ly.alpha <- function(a, method = "x") {
  names <- c("observed_otus", "shannon", "simpson", "chao1", "ace", 
             "goods_coverage", "pielou.evenness")
  TF <- method %in% names
  if (FALSE %in% TF == TRUE) {
    print("Error: Please input correct alpha diversity index names")
  } else {
    alpha.1 = NULL
    if ("observed_otus" %in% method == TRUE) {
      observed_otus <- rowSums(a > 0)
      alpha.1 <- cbind(alpha.1, observed_otus)
    }
    if ("shannon" %in% method == TRUE) {
      shannon <- {a / as.vector(rowSums(a))} * {log(a / as.vector(rowSums(a)), 2)}
      shannon[is.na(shannon)] <- 0
      shannon <- {-rowSums(shannon)}
      alpha.1 <- cbind(alpha.1, shannon)
    }
    if ("simpson" %in% method == TRUE) {
      simpson <- diversity(a, index = "simpson")
      alpha.1 <- cbind(alpha.1, simpson)
    }
    if ("chao1" %in% method == TRUE) {
      observed_otus <- rowSums(a > 0)
      chao1 <- observed_otus + ((rowSums(a == 1)) * (rowSums(a == 1) - 1)) / (2 * (rowSums(a == 2) + 1))
      alpha.1 <- cbind(alpha.1, chao1)
    }
    if ("ace" %in% method == TRUE) {
      n.rare <- 0
      for (i in 1:10) {
        n.rare = n.rare + i * rowSums(a == i)
      }
      c.ace <- 1 - rowSums(a == 1) / n.rare
      j <- 0
      for (i in 1:10) {
        j = j + i * (i - 1) * rowSums(a == i)
      }
      max <- rowSums(a <= 10 & a > 0) * j / (c.ace * n.rare * (n.rare - 1)) - 1
      max[max < 0] <- 0
      ace <- rowSums(a > 10) + rowSums(a <= 10 & a > 0) / c.ace + max * rowSums(a == 1) / c.ace
      alpha.1 <- cbind(alpha.1, ace)
    }
    if ("goods_coverage" %in% method == TRUE) {
      goods_coverage <- 1 - rowSums(a == 1) / (as.vector(rowSums(a))[1])
      alpha.1 <- cbind(alpha.1, goods_coverage)
    }
    if ("pielou.evenness" %in% method == TRUE) {
      observed_otus <- rowSums(a > 0)
      shannon <- {a / as.vector(rowSums(a))} * {log(a / as.vector(rowSums(a)), 2)}
      shannon[is.na(shannon)] <- 0
      shannon <- {-rowSums(shannon)}
      pielou.evenness <- shannon / log(observed_otus)
      alpha.1 <- cbind(alpha.1, pielou.evenness)
    }
    alpha.1
  }
}

# =============================================================================
# 3. Helper function to compute significance letters per niche
# =============================================================================

compute_letters <- function(data, index_name) {
  # data must have columns: treatment, Niche, and the index
  # Returns a data frame with columns: treatment, Niche, groups, y_pos
  letter_df <- data.frame()
  for (niche in unique(data$Niche)) {
    sub <- data[data$Niche == niche, ]
    if (length(unique(sub$treatment)) >= 3) {
      aov_res <- aov(as.formula(paste(index_name, "~ treatment")), data = sub)
      tukey <- HSD.test(aov_res, "treatment", group = TRUE)
      letters <- tukey$groups
      letters$treatment <- rownames(letters)
      letters$Niche <- niche
      letters$index <- index_name
      letter_df <- rbind(letter_df, letters[, c("treatment", "Niche", "groups")])
    } else {
      # If fewer than 3 groups, assign "a" to all
      temp <- data.frame(treatment = unique(sub$treatment),
                         Niche = niche,
                         groups = "a")
      letter_df <- rbind(letter_df, temp)
    }
  }
  # Calculate y position: max value per treatment*niche + offset
  max_vals <- data %>%
    group_by(treatment, Niche) %>%
    summarise(max_val = max(.data[[index_name]], na.rm = TRUE), .groups = "drop")
  letter_df <- left_join(letter_df, max_vals, by = c("treatment", "Niche"))
  # offset = 5% of global range
  global_range <- diff(range(data[[index_name]], na.rm = TRUE))
  letter_df$y_pos <- letter_df$max_val + 0.05 * global_range
  return(letter_df)
}

# =============================================================================
# 4. Function to create a combined boxplot for one index
# =============================================================================

plot_alpha_combined <- function(data, index_name, y_label, letters_df, niche_positions) {
  # data: merged data with columns: treatment, Niche, combination (factor), and index
  # letters_df: data frame with columns: treatment, Niche, groups, y_pos
  # niche_positions: data frame with niche and xmin/xmax for rectangles
  
  p <- ggplot(data, aes(x = combination, y = .data[[index_name]], fill = treatment)) +
    # Grey background rectangles
    geom_rect(data = niche_positions, 
              aes(xmin = 3.5, xmax = 6.5, ymin = -Inf, ymax = Inf),
              inherit.aes = FALSE, fill = "#ECECEC", alpha = 0.3) +
    geom_rect(data = niche_positions, 
              aes(xmin = 9.5, xmax = 12.5, ymin = -Inf, ymax = Inf),
              inherit.aes = FALSE, fill = "#ECECEC", alpha = 0.3) +
    geom_vline(xintercept = 3.5, linewidth = line_width_mm, color = "black") +
    geom_vline(xintercept = 6.5, linewidth = line_width_mm, color = "black") +
    geom_vline(xintercept = 9.5, linewidth = line_width_mm, color = "black") +
    geom_vline(xintercept = 12.5, linewidth = line_width_mm, color = "black") +
    # Boxplot
    geom_boxplot(width = 0.6, outlier.shape = NA, 
                 color = "black", linewidth = line_width_mm) +
    # Jitter points
    geom_jitter(position = position_jitterdodge(dodge.width = 0.6, jitter.width = 0.1),
                size = 0.8, shape = 21, color = "black", stroke = line_width_mm,
                alpha = 0.6) +
    # Significance letters (we need to match treatment and niche)
    geom_text(data = letters_df,
              aes(x = paste(treatment, Niche, sep = "_"), y = y_pos, label = groups),
              inherit.aes = FALSE,
              size = base_font_size_pt / 2.845,  # convert pt to mm? geom_text uses size in mm? Actually it uses points? We set same as base.
              vjust = 0, family = base_font_family, color = "black") +
    scale_fill_manual(values = treat_colors) +
    labs(x = NULL, y = y_label) +
    theme_bw(base_size = base_font_size_pt, base_family = base_font_family) +
    theme(
      panel.grid = element_blank(),
      panel.border = element_rect(linewidth = line_width_mm, color = "black", fill = NA),
      axis.ticks = element_line(linewidth = line_width_mm, color = "black"),
      axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1,
                                 size = base_font_size_pt, family = base_font_family),
      axis.text.y = element_text(size = base_font_size_pt, family = base_font_family),
      axis.title = element_text(size = base_font_size_pt, family = base_font_family),
      legend.position = "none",
      plot.margin = margin(3, 3, 3, 3, unit = "pt")
    )
  return(p)
}

# =============================================================================
# 5. Main loop over microbial groups
# =============================================================================

for (group_name in names(asv_files)) {
  
  cat("\nProcessing:", group_name, "\n")
  
  # Read ASV data (rows = samples, columns = ASVs)
  asv <- read.csv(asv_files[[group_name]], row.names = 1)
  asv_t <- t(asv)
  
  # Calculate alpha indices
  alpha_df <- as.data.frame(ly.alpha(asv_t, c("observed_otus", "shannon")))
  alpha_df$sample <- rownames(alpha_df)
  
  # Load metadata and merge
  metadata <- read.csv(metadata_file, header = TRUE)
  metadata$treatment <- factor(metadata$treatment, levels = treatment_levels)
  metadata$Niche <- factor(metadata$Niche, levels = niche_levels, labels = niche_labels)
  
  merged <- merge(alpha_df, metadata, by = "sample")
  
  # Create combination factor
  merged$combination <- paste(merged$treatment, merged$Niche, sep = "_")
  merged$combination <- factor(merged$combination, levels = comb_levels)
  
  # Save alpha indices CSV
  write.csv(alpha_df, file.path(output_dir, paste0(group_name, "_alpha.csv")), row.names = FALSE)
  
  # Compute letters for each index
  letters_rich <- compute_letters(merged, "observed_otus")
  letters_shan <- compute_letters(merged, "shannon")
  # ---------- 导出汇总统计和显著性字母 ----------
  # 计算每个组合的均值、标准差、样本量
  summary_stats <- merged %>%
    group_by(treatment, Niche) %>%
    summarise(
      Richness_mean = mean(observed_otus, na.rm = TRUE),
      Richness_sd   = sd(observed_otus, na.rm = TRUE),
      Richness_n    = n(),
      Shannon_mean  = mean(shannon, na.rm = TRUE),
      Shannon_sd    = sd(shannon, na.rm = TRUE),
      Shannon_n     = n(),
      .groups = "drop"
    )
  
  # 提取字母列（只保留 treatment, Niche, groups）
  letters_rich_clean <- letters_rich[, c("treatment", "Niche", "groups")]
  letters_shan_clean <- letters_shan[, c("treatment", "Niche", "groups")]
  colnames(letters_rich_clean)[3] <- "Richness_letters"
  colnames(letters_shan_clean)[3] <- "Shannon_letters"
  
  # 合并汇总统计与字母
  summary_with_letters <- summary_stats %>%
    left_join(letters_rich_clean, by = c("treatment", "Niche")) %>%
    left_join(letters_shan_clean, by = c("treatment", "Niche"))
  
  # 调整列顺序，方便阅读
  summary_with_letters <- summary_with_letters %>%
    select(treatment, Niche, 
           Richness_mean, Richness_sd, Richness_n, Richness_letters,
           Shannon_mean, Shannon_sd, Shannon_n, Shannon_letters)
  
  # 保存为CSV
  write.csv(summary_with_letters,
            file = file.path(output_dir, paste0(group_name, "_alpha_summary.csv")),
            row.names = FALSE)
  cat("  Summary table saved:", file.path(output_dir, paste0(group_name, "_alpha_summary.csv")), "\n")
  # Define background rectangles for each niche
  # Positions: each niche occupies 3 consecutive positions (1-3, 4-6, 7-9, 10-12, 13-15)
  niche_positions <- data.frame(
    niche = niche_labels,
    xmin = seq(1, by = 3, length.out = 5) - 0.5,
    xmax = seq(3, by = 3, length.out = 5) + 0.5
  )
  
  # Create plots
  p_rich <- plot_alpha_combined(merged, "observed_otus", "Richness", letters_rich, niche_positions)
  p_shan <- plot_alpha_combined(merged, "shannon", "Shannon index", letters_shan, niche_positions)
  
  # Combine with patchwork
  combined <- p_rich + p_shan +
    plot_annotation(
      title = paste(group_name, "Alpha Diversity"),
      theme = theme(
        plot.title = element_text(size = base_font_size_pt, family = base_font_family,
                                  hjust = 0.5, face = "plain")
      )
    )
  
  # Save
  out_file <- file.path(output_dir, paste0(group_name, "_alpha_combined.pdf"))
  ggsave(out_file, plot = combined, device = "pdf",
         width = 120, height = 50, units = "mm",dpi = 300)
  cat("  Saved:", out_file, "\n")
}

cat("\n========== All combined alpha diversity plots generated ==========\n")

