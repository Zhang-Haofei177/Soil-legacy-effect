# =============================================================================
# Mantel analysis for AMF and Rhizobia (CK/M/NPK)
# Faithfully follows: Mantel_test_and_plot_FDR.R from original paper
# Only changes: treatments N0/N2/N4/N6 → CK/M/NPK
# AND: EXCLUDE ORIGINAL NICHE (.O.) ENTIRELY
# AND: MANTEL CURVE VISUALIZATION MATCHES REFERENCE SCRIPT
# AND: USE NUMERIC p_adj FROM FULL RESULTS FOR MANTEL CURVE COLORING
# =============================================================================

# PART 1: Mantel calculation + FDR correction ===================================
rm(list = ls())
library(linkET)
library(dplyr)
library(reshape2)
library(tidyverse)

setwd("E:/Github/Soil legacy effect/")

data_dir <- "RawData/SoilProperties/"
results_dir <- "Fig.2/"

cat("Loading and preparing data...\n")

# Load soil properties
trait <- read.csv(file.path(data_dir, "Mantel_env_all_sample.csv"), header = TRUE)

# Load microbial data
AMF <- read.csv("RawData/ASV_tables/AMF_ASV.csv", header = TRUE, row.names = 1)
Rhizobia <- read.csv("RawData/ASV_tables/Rhizobia_ASV.csv", header = TRUE, row.names = 1)

# CHANGED: Select CK/M/NPK samples (was: N0|N2|N4|N6)
AMF <- AMF[, grepl("CK|M|NPK", colnames(AMF))]
Rhizobia <- Rhizobia[, grepl("CK|M|NPK", colnames(Rhizobia))]

# Prepare soil properties data
# Original: trait <- trait[, c(1, 5:25)]
# Our data: sample(1), group(2), Treatment(3), Niche(4), TN(5)...EMF(25)
trait <- trait[, c(1, 5:25)]
rownames(trait) <- trait$sample
trait$sample <- NULL

# Transpose microbial data
TAMF <- t(AMF)
TRhizobia <- t(Rhizobia)

# Combine AMF and Rhizobia data
TASV <- cbind(TAMF, TRhizobia)

# Split data by niche (exact same patterns as original)
ORI <- TASV[grepl("\\.O\\.", rownames(TASV)), ]
BS  <- TASV[grepl("\\.Z\\.", rownames(TASV)), ]
RH  <- TASV[grepl("\\.RH\\.", rownames(TASV)), ]
RT  <- TASV[grepl("\\.RT\\.", rownames(TASV)), ]
NOD <- TASV[grepl("\\.N\\.", rownames(TASV)), ]

cat("\nSample counts by niche:\n")
cat("ORI (Original):", nrow(ORI), "samples (will be excluded)\n")
cat("BS (Rootzone):", nrow(BS), "samples\n")
cat("RH (Rhizosphere):", nrow(RH), "samples\n")
cat("RT (Root):", nrow(RT), "samples\n")
cat("NOD (Nodule):", nrow(NOD), "samples\n")

# =============================================================================
# Mantel analysis function
# =============================================================================
perform_mantel_analysis <- function(niche_name, micro_data, trait_data) {
  cat(paste("\n=== Mantel analysis for", niche_name, "===\n"))
  
  pattern_map <- list(
    "ORI" = "\\.O\\.", "BS" = "\\.Z\\.", "RH" = "\\.RH\\.",
    "RT" = "\\.RT\\.", "NOD" = "\\.N\\."
  )
  pattern <- pattern_map[[niche_name]]
  if (is.null(pattern)) {
    cat("Error: No pattern defined for niche", niche_name, "\n")
    return(NULL)
  }
  
  trait_niche <- trait_data[grepl(pattern, rownames(trait_data)), ]
  cat("Trait samples found:", nrow(trait_niche), "\n")
  cat("Microbial samples:", nrow(micro_data), "\n")
  
  common_samples <- intersect(rownames(micro_data), rownames(trait_niche))
  cat("Common samples:", length(common_samples), "\n")
  if (length(common_samples) == 0) return(NULL)
  
  micro_data <- micro_data[common_samples, ]
  trait_niche <- trait_niche[common_samples, ]
  if (nrow(trait_niche) < 2) return(NULL)
  
  cat("Calculating Mantel correlations...\n")
  mantel_result <- mantel_test(
    spec = micro_data,
    env = trait_niche,
    spec_select = list(
      AMF = 1:ncol(TAMF),
      Rhizobia = (ncol(TAMF) + 1):(ncol(TAMF) + ncol(TRhizobia))
    ),
    mantel_fun = 'mantel'
  )
  return(mantel_result)
}

# =============================================================================
# Run Mantel for all niches EXCEPT ORI (Original)
# =============================================================================
cat("\n", strrep("=", 60), "\n")
cat("PERFORMING MANTEL ANALYSES (uncorrected p-values) - EXCLUDING ORI\n")
cat(strrep("=", 60), "\n")

niches <- list("BS" = BS, "RH" = RH, "RT" = RT, "NOD" = NOD)
all_results_list <- list()

for (niche_name in names(niches)) {
  if (nrow(niches[[niche_name]]) > 0) {
    res <- perform_mantel_analysis(niche_name, niches[[niche_name]], trait)
    if (!is.null(res)) {
      res$niche <- niche_name
      all_results_list[[niche_name]] <- res
    }
  } else {
    cat(paste("\nNo microbial data for", niche_name, "niche\n"))
  }
}

# =============================================================================
# FDR correction + combine results
# =============================================================================
cat("\n", strrep("=", 60), "\n")
cat("COMBINING ALL RESULTS AND APPLYING FDR CORRECTION\n")
cat(strrep("=", 60), "\n")

if (length(all_results_list) > 0) {
  total <- bind_rows(all_results_list, .id = "niche_raw")
  
  niche_abbrev <- c("ORI" = "MFS", "BS" = "RZS", "RH" = "RS", "RT" = "RE", "NOD" = "NE")
  total$niche <- niche_abbrev[total$niche_raw]
  total$id <- paste0(total$spec, "_", total$niche)
  
  total$p_adj <- p.adjust(total$p, method = "fdr")
  total$p_sig <- case_when(
    total$p_adj < 0.001 ~ "***",
    total$p_adj < 0.01  ~ "**",
    total$p_adj < 0.05  ~ "*",
    TRUE                ~ ""
  )
  
  total_r <- total[, c("id", "niche", "env", "r")]
  total_p <- total[, c("id", "niche", "env", "p_sig")]
  
  r_width <- total_r %>% pivot_wider(names_from = env, values_from = r)
  p_width <- total_p %>% pivot_wider(names_from = env, values_from = p_sig)
  
  r_width <- as.data.frame(r_width)
  p_width <- as.data.frame(p_width)
  rownames(r_width) <- r_width$id
  rownames(p_width) <- p_width$id
  
  order_rows <- c(
    rownames(r_width)[grepl("Rhizobia", rownames(r_width))],
    rownames(r_width)[grepl("AMF", rownames(r_width))]
  )
  r_width <- r_width[order_rows, ]
  p_width <- p_width[order_rows, ]
  
  env_cols <- setdiff(names(r_width), c("id", "niche"))
  r_matrix <- r_width[, env_cols]
  p_matrix <- p_width[, env_cols]   # 存储星号，用于可能的展示，但我们不再使用
  
  r_matrix <- t(r_matrix)
  p_matrix <- t(p_matrix)
  
  write.csv(r_matrix, file.path(results_dir, "AMF_Rhizobia_mantel_R_FDR.csv"))
  write.csv(p_matrix, file.path(results_dir, "AMF_Rhizobia_mantel_p_FDR.csv"))  # 仍保存星号，但可视化不再读取
  cat("\nFDR-corrected results saved\n")
  
  summary_stats <- total %>%
    filter(p_adj < 0.05) %>%
    group_by(niche, spec) %>%
    summarise(n_significant = n(), mean_r = round(mean(r), 3),
              min_p_adj = min(p_adj), max_r = max(r), .groups = 'drop')
  write.csv(summary_stats, file.path(results_dir, "Mantel_significant_summary_FDR.csv"), row.names = FALSE)
  cat("\nSignificant Mantel correlations (FDR < 0.05):\n")
  print(as.data.frame(summary_stats))
  
  # 保存完整结果（含数值 p_adj），用于后续可视化
  write.csv(total, file.path(results_dir, "Fig.2C_Mantel_all_results_FDR.csv"), row.names = FALSE)
}

# =============================================================================
# PART 2: Plotting – using RZS for environmental correlation
# =============================================================================
rm(list = ls())
library(reshape2)
library(ggplot2)
library(dplyr)
library(RColorBrewer)
library(patchwork)
library(tidyr)
library(Hmisc)

setwd("E:/Github/Soil legacy effect/")

data_dir <- "RawData/SoilProperties/"
results_dir <- "Fig.2/"

cat("\n========== CREATING MANTEL PLOTS ==========\n")

# ---- Environment correlation heatmap (RZS only) ----
trait_raw <- read.csv(file.path(data_dir, "Mantel_env_all_sample.csv"), header = TRUE)
trait <- trait_raw[, c(1, 5:25)]
rownames(trait) <- trait$sample
trait$sample <- NULL

# CHANGED: Use RZS (.Z.) instead of Original (.O.)
trait_rzs <- trait[grep("\\.Z\\.", rownames(trait)), ]
trait_rzs <- as.matrix(trait_rzs)

cor_result <- rcorr(trait_rzs, type = "spearman")
r_orig <- cor_result$r
p_orig <- cor_result$P

p_upper <- p_orig[upper.tri(p_orig, diag = FALSE)]
valid <- !is.na(p_upper)
if (sum(valid) > 0) {
  p_adj_upper <- p.adjust(p_upper[valid], method = "fdr")
  p_upper[valid] <- p_adj_upper
}
p_adj <- p_orig
p_adj[upper.tri(p_adj, diag = FALSE)] <- p_upper
p_adj[lower.tri(p_adj, diag = FALSE)] <- t(p_adj)[lower.tri(p_adj, diag = FALSE)]
diag(p_adj) <- 0

r_plot <- r_orig
r_plot[lower.tri(r_plot)] <- NA
p_plot <- p_adj
p_plot[lower.tri(p_plot)] <- NA

long_cor <- melt(r_plot, na.rm = TRUE, varnames = c("Var1", "Var2"), value.name = "r")
long_p <- melt(p_plot, na.rm = TRUE, varnames = c("Var1", "Var2"), value.name = "p")
long_p <- long_p %>%
  mutate(stars = case_when(
    p < 0.001 ~ "***", p < 0.01 ~ "**", p < 0.05 ~ "*", TRUE ~ "ns"
  ))

p1 <- ggplot() +
  geom_tile(data = long_cor, aes(Var2, Var1), fill = "white", color = "grey") +
  geom_point(data = long_cor, aes(Var2, Var1, size = abs(r), color = r), shape = 15) +
  theme_minimal() +
  theme(panel.grid = element_blank(),
        legend.position = "bottom",
        axis.text.x = element_text(angle = -135, hjust = 1),
        axis.text.y = element_text(angle = -135, hjust = 1)) +
  scale_x_discrete(position = "bottom") +
  scale_y_discrete(position = "right") +
  labs(x = NULL, y = NULL) +
  scale_color_gradientn(colors = rev(brewer.pal(9, "RdYlBu")), limits = c(-1, 1)) +
  geom_text(data = long_p, aes(x = Var2, y = Var1, label = stars),
            size = 3, color = "black", angle = -135) +
  coord_fixed(ratio = 1)
p1
# ---- Load Mantel results from full table (numeric p_adj) ----
cat("Loading Mantel results and line coordinates...\n")

total_results <- read.csv(file.path(results_dir, "Fig.2C_Mantel_all_results_FDR.csv"), header = TRUE)

# Extract long format for r and p_adj (numeric)
bio_r_long <- total_results %>%
  dplyr::select(spec, niche, env, r) %>%
  mutate(bio = paste0(spec, "_", niche)) %>%
  dplyr::select(bio, env, r)

bio_p_long <- total_results %>%
  dplyr::select(spec, niche, env, p_adj) %>%
  mutate(bio = paste0(spec, "_", niche)) %>%
  dplyr::select(bio, env, p = p_adj)   # 'p' now contains numeric FDR-adjusted p-values

# Load line site coordinates
AMF_line_site <- read.csv(file.path(data_dir, "AMF_line_site.csv"))
Rhizobia_line_site <- read.csv(file.path(data_dir, "Rhizobia_line_site.csv"))

# ---- Create Mantel link tables with categorical variables ----
create_mantel_line <- function(line_site, bio_r_long, bio_p_long) {
  line_data <- merge(line_site, bio_r_long, by = c("bio", "env"), all.x = TRUE)
  line_data <- merge(line_data, bio_p_long, by = c("bio", "env"), all.x = TRUE)
  line_data <- line_data %>%
    mutate(
      p_cat = case_when(
        p < 0.01 ~ "< 0.01",
        p < 0.05 ~ "0.01 - 0.05",
        TRUE     ~ ">= 0.05"
      ),
      r_abs_cat = case_when(
        abs(r) < 0.2   ~ "< 0.2",
        abs(r) < 0.4   ~ "0.2-0.4",
        TRUE           ~ ">= 0.4"
      ),
      r_sign = ifelse(r > 0, "> 0", "< 0")
    ) %>%
    mutate(
      p_cat = factor(p_cat, levels = c("< 0.01", "0.01 - 0.05", ">= 0.05")),
      r_abs_cat = factor(r_abs_cat, levels = c("< 0.2", "0.2-0.4", ">= 0.4")),
      r_sign = factor(r_sign, levels = c("< 0", "> 0"))
    ) %>%
    dplyr::select(bio, env, ymin, xmin, xmax, ymax, r, p, p_cat, r_abs_cat, r_sign)
  return(line_data)
}

AMF_mantel_line <- create_mantel_line(AMF_line_site, bio_r_long, bio_p_long)
Rhizobia_mantel_line <- create_mantel_line(Rhizobia_line_site, bio_r_long, bio_p_long)

write.csv(AMF_mantel_line, file.path(results_dir, "Fig.2C_AMF_mantel_line_FDR.csv"), row.names = FALSE)
write.csv(Rhizobia_mantel_line, file.path(results_dir, "Fig.2C_Rhizobia_mantel_line_FDR.csv"), row.names = FALSE)

# ---- Filter out any MFS (Original) lines if present ----
AMF_line_plot <- AMF_mantel_line[grepl("AMF", AMF_mantel_line$bio), ]
AMF_line_plot <- AMF_line_plot[!grepl("MFS", AMF_line_plot$bio), ]

Rhi_line_plot <- Rhizobia_mantel_line[grepl("Rhizobia", Rhizobia_mantel_line$bio), ]
Rhi_line_plot <- Rhi_line_plot[!grepl("MFS", Rhi_line_plot$bio), ]

# ---- AMF plot (curvature 0.2) ----
plot_line_AMF <- ggplot() +
  geom_curve(data = AMF_line_plot,
             aes(x = xmin, y = ymin, xend = xmax, yend = ymax,
                 colour = p_cat, linewidth = r_abs_cat, linetype = r_sign),
             curvature = 0.2, alpha = 1) +
  geom_point(data = AMF_line_plot, aes(x = xmin, y = ymin)) +
  geom_point(data = AMF_line_plot, aes(x = xmax, y = ymax)) +
  theme_void() +
  geom_text(data = AMF_line_plot,
            aes(x = xmin, y = ymin, label = env),
            hjust = 1.2, vjust = -0.5, size = 3,
            color = "black", angle = -135) +
  geom_text(data = AMF_line_plot,
            aes(x = xmax, y = ymax, label = bio),
            hjust = -0.2, vjust = -0.5, size = 3,
            color = "black", angle = -135) +
  scale_colour_manual(
    values = c("< 0.01" = '#E4837C', "0.01 - 0.05" = '#3F68A1', ">= 0.05" = '#CFCECC'),
    name = "Mantel's p"
  ) +
  scale_linewidth_manual(
    values = c("< 0.2" = 0.05, "0.2-0.4" = 0.2, ">= 0.4" = 0.4),
    name = "Mantel's |r|"
  ) +
  scale_linetype_manual(
    values = c("< 0" = "dashed", "> 0" = "solid"),
    name = "Mantel's r"
  ) +
  labs(title = "AMF")

# ---- Rhizobia plot (curvature -0.2) ----
plot_line_Rhi <- ggplot() +
  geom_curve(data = Rhi_line_plot,
             aes(x = xmin, y = ymin, xend = xmax, yend = ymax,
                 colour = p_cat, linewidth = r_abs_cat, linetype = r_sign),
             curvature = -0.2, alpha = 1) +
  geom_point(data = Rhi_line_plot, aes(x = xmin, y = ymin)) +
  geom_point(data = Rhi_line_plot, aes(x = xmax, y = ymax)) +
  theme_void() +
  geom_text(data = Rhi_line_plot,
            aes(x = xmin, y = ymin, label = env),
            hjust = 1.2, vjust = -0.5, size = 3,
            color = "black", angle = -45) +
  geom_text(data = Rhi_line_plot,
            aes(x = xmax, y = ymax, label = bio),
            hjust = -0.2, vjust = -0.5, size = 3,
            color = "black", angle = -45) +
  scale_colour_manual(
    values = c("< 0.01" = '#E4837C', "0.01 - 0.05" = '#3F68A1', ">= 0.05" = '#CFCECC'),
    name = "Mantel's p"
  ) +
  scale_linewidth_manual(
    values = c("< 0.2" = 0.05, "0.2-0.4" = 0.2, ">= 0.4" = 0.4),
    name = "Mantel's |r|"
  ) +
  scale_linetype_manual(
    values = c("< 0" = "dashed", "> 0" = "solid"),
    name = "Mantel's r"
  ) +
  labs(title = "Rhizobia")

# ---- Combine and save ----
p_total_AMF <- p1 | plot_line_AMF
p_total_AMF
ggsave(file.path(results_dir, "Fig.2C_AMF_mantel_FDR.pdf"),
       plot = p_total_AMF, device = "pdf", width = 10, height = 7, dpi = 300)
cat("Saved: AMF_mantel_FDR.pdf\n")

p_total_Rhi <- p1 | plot_line_Rhi
p_total_Rhi
ggsave(file.path(results_dir, "Fig.2C_Rhizobia_mantel_FDR.pdf"),
       plot = p_total_Rhi, device = "pdf", width = 10, height = 7, dpi = 300)
cat("Saved: Rhizobia_mantel_FDR.pdf\n")

p_all <- (p1 | plot_line_AMF | plot_line_Rhi) +
  plot_layout(widths = c(1, 0.8, 0.8))
p_all
ggsave(file.path(results_dir, "Fig.2C_All_mantel_combined_FDR.pdf"),
       plot = p_all, device = "pdf", width = 15, height = 7, dpi = 300)
cat("Saved: All_mantel_combined_FDR.pdf\n")

cat("\n========== MANTEL PLOTS COMPLETE ==========\n")
write.csv(r_orig, file.path(results_dir, "Fig.2C_Env_Spearman_r_RZS.csv"))
write.csv(p_adj, file.path(results_dir, "Fig.2C_Env_Spearman_p_FDR_RZS.csv"))

#导出热图结果
# ----- 导出环境因子相关性长表（仅上三角，含r和校正p） -----
# 提取上三角索引（不含对角线）
upper_idx <- upper.tri(r_orig, diag = FALSE)

# 获取变量名对
var1 <- rownames(r_orig)[row(r_orig)[upper_idx]]
var2 <- colnames(r_orig)[col(r_orig)[upper_idx]]

# 提取对应的 r 和 p_adj 值
r_vals <- r_orig[upper_idx]
p_vals <- p_adj[upper_idx]

# 构建长表数据框
env_cor_long <- data.frame(
  Var1 = var1,
  Var2 = var2,
  r = r_vals,
  p_adj = p_vals,
  stringsAsFactors = FALSE
)

# 可选：添加显著性标记
env_cor_long <- env_cor_long %>%
  mutate(sig = case_when(
    p_adj < 0.001 ~ "***",
    p_adj < 0.01  ~ "**",
    p_adj < 0.05  ~ "*",
    TRUE          ~ "ns"
  ))

# 导出为CSV（一行一对变量，无重复）
write.csv(env_cor_long, 
          file.path(results_dir, "Fig.2C_Env_Spearman_cor_p_long_RZS.csv"), 
          row.names = FALSE)
