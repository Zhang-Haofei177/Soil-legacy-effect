# =============================================================================
# Fig S10 改版：PC1 vs PC2 × 微生物指标 热图（4 个 Niche 横向分面）
# Fig S12 改版：PC1 vs PC2 × 网络指标 热图（4 个 Niche 横向分面）
# =============================================================================

rm(list = ls())

library(readr)
library(dplyr)
library(tidyr)
library(ggplot2)

setwd("E:/施肥类型的遗留效应")

out_dir <- "08_Figures/Section3_Strategy/PC1_vs_PC2_contrast"
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

# ============================================================
# 1. 读取合并表（之前生成的两张表）
# ============================================================
merged_mic <- read_csv(file.path(out_dir, "TableS_PC1_vs_PC2_microbes.csv"),
                       show_col_types = FALSE)
merged_net <- read_csv(file.path(out_dir, "TableS_PC1_vs_PC2_network.csv"),
                       show_col_types = FALSE)

# ============================================================
# 2. 统一绘图函数
# ============================================================
make_heatmap <- function(df, label_levels, title_txt, out_pdf, out_w, out_h) {
  
  long_df <- df %>%
    pivot_longer(
      cols = c(PC1_r, PC2_r),
      names_to = "PC", values_to = "r"
    ) %>%
    mutate(
      PC  = sub("_r", "", PC),
      sig = ifelse(PC == "PC1", PC1_sig, PC2_sig),
      sig = ifelse(is.na(sig), "", sig),
      # 星号与 r 值一起显示，或独立一列
      label = ifelse(sig == "", "", sig)
    )
  
  long_df$Niche <- factor(long_df$Niche,
                          levels = c("Rootzone", "Rhizosphere", "Root", "Nodule"))
  long_df$Label <- factor(long_df$Label, levels = label_levels)
  long_df$PC    <- factor(long_df$PC, levels = c("PC1", "PC2"))
  
  ggplot(long_df, aes(x = PC, y = Label, fill = r)) +
    geom_tile(color = "white", linewidth = 0.3) +
    geom_text(aes(label = label),
              size = 6 / .pt, family = "sans", color = "black",
              vjust = 0.75) +
    scale_fill_gradient2(
      low = "#3162A0", mid = "white", high = "#F08080",
      midpoint = 0, limits = c(-1, 1),
      name = "Pearson r"
    ) +
    facet_grid(. ~ Niche, scales = "free_x") +
    labs(x = NULL, y = NULL, title = title_txt) +
    theme_bw(base_size = 6, base_family = "sans") +
    theme(
      text              = element_text(size = 6, family = "sans", color = "black"),
      axis.text.x       = element_text(size = 6, family = "sans", color = "black"),
      axis.text.y       = element_text(size = 6, family = "sans", color = "black"),
      plot.title        = element_text(size = 6.5, family = "sans",
                                       color = "black", hjust = 0.5,
                                       margin = margin(b = 3)),
      strip.text        = element_text(size = 6, family = "sans", color = "black"),
      strip.background  = element_rect(fill = "grey92", color = "black",
                                       linewidth = 0.2),
      legend.position   = "right",
      legend.title      = element_text(size = 6, family = "sans", color = "black"),
      legend.text       = element_text(size = 6, family = "sans", color = "black"),
      legend.key.size   = unit(3, "mm"),
      panel.grid        = element_blank(),
      panel.border      = element_rect(color = "black", fill = NA, linewidth = 0.3),
      axis.ticks        = element_line(color = "black", linewidth = 0.2),
      axis.ticks.length = unit(0.8, "mm"),
      plot.margin       = unit(c(2, 2, 2, 2), "mm")
    )
}

# ============================================================
# 3. 微生物指标热图
# ============================================================
micro_levels <- c(
  "AMF richness", "AMF Shannon", "AMF PCoA1", "AMF PCoA2",
  "Paraglomus", "Glomus",
  "Rhizobia richness", "Rhizobia Shannon",
  "Rhizobia PCoA1", "Rhizobia PCoA2",
  "Sinorhizobium", "Bradyrhizobium", "Pseudolabrys"
)

p_mic <- make_heatmap(
  df = merged_mic,
  label_levels = rev(micro_levels),
  title_txt = "PC1 and PC2 vs microbial community metrics across niches",
  out_pdf = file.path(out_dir, "Fig_Heatmap_PC1_PC2_microbes.pdf"),
  out_w = 200, out_h = 80
)

p_mic
ggsave(file.path(out_dir, "Fig_Heatmap_PC1_PC2_microbes.pdf"),
       p_mic, width = 100, height = 80, units = "mm", dpi = 300, device = "pdf")
write.csv(merged_mic,file = file.path(out_dir, "Fig_Heatmap_PC1_PC2_microbes.csv"))

# ============================================================
# 4. 网络指标热图
# ============================================================
net_levels <- c(
  "Node number", "Edge number", "Network density", "Average degree",
  "Positive cohesion", "Negative cohesion",
  "Cohesion ratio (pos/neg)", "Robustness"
)

p_net <- make_heatmap(
  df = merged_net,
  label_levels = rev(net_levels),
  title_txt = "PC1 and PC2 vs network topology across niches",
  out_pdf = file.path(out_dir, "Fig_Heatmap_PC1_PC2_network.pdf"),
  out_w = 200, out_h = 65
)

p_net
ggsave(file.path(out_dir, "Fig_Heatmap_PC1_PC2_network.pdf"),
       p_net, width = 100, height = 65, units = "mm", dpi = 300, device = "pdf")
write.csv(merged_net,file = file.path(out_dir, "Fig_Heatmap_PC1_PC2_network.csv"))
cat("\n完成：\n",
    "  ", file.path(out_dir, "Fig_Heatmap_PC1_PC2_microbes.pdf"), "\n",
    "  ", file.path(out_dir, "Fig_Heatmap_PC1_PC2_network.pdf"), "\n")
