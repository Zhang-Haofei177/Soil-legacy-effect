# =============================================================================
# PC1（保守梯度）vs PC2（协作梯度）与微生物群落、网络拓扑的相关性对照
# 输出：
#   - 分面对照条形图（PC1 = 蓝，PC2 = 红）
#   - 合并统计表 CSV
# =============================================================================

rm(list = ls())

library(readr)
library(dplyr)
library(tidyr)
library(ggplot2)
library(patchwork)

setwd("E:/Github/Soil-legacy-effect-figures/")

out_dir <- "Fig5_TableS7_TableS8_TableS9_FigS10_FigS14/"
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

# ============================================================
# 1. 读取 PC1 与 PC2 的分析结果
# ============================================================
pc1_mic <- read_csv("Fig5_TableS7_TableS8_TableS9_FigS10_FigS14/FigS14_support/FigS14_PC1_microbes/Tables/TableM_PC1_vs_microbes_4Niches.csv",
                    show_col_types = FALSE)
pc2_mic <- read_csv("Fig5_TableS7_TableS8_TableS9_FigS10_FigS14/FigS14_support/FigS14_PC2_microbes/Tables/TableM1_PC2_vs_microbes_4Niches.csv",
                    show_col_types = FALSE)

pc1_net <- read_csv("Fig5_TableS7_TableS8_TableS9_FigS10_FigS14/FigS14_support/FigS14_PC1_microbes/Tables/TableN_PC1_vs_network_4Niches.csv",
                    show_col_types = FALSE)
pc2_net <- read_csv("Fig5_TableS7_TableS8_TableS9_FigS10_FigS14/FigS14_support/FigS14_PC2_network/Tables/TableNet_PC2_vs_network_4Niches.csv",
                    show_col_types = FALSE)
colnames(pc1_mic)
colnames(pc1_net)
colnames(pc2_mic)
colnames(pc2_net)
# ============================================================
# 2. 统一列名
# ============================================================
rename_mic <- function(df) {
  df %>% dplyr::rename(Var = Microbe_var, Label = Microbe_label)
}

rename_net <- function(df) {
  df %>% dplyr::rename(Var = Network_var, Label = Network_label)
}

pc1_mic <- rename_mic(pc1_mic)
pc2_mic <- rename_mic(pc2_mic)
pc1_net <- rename_net(pc1_net)
pc2_net <- rename_net(pc2_net)

# ============================================================
# 3. 合并 PC1 与 PC2
# ============================================================
merge_pc <- function(df1, df2) {
  full_join(
    df1 %>% dplyr::select(Niche, Var, Label, r, p, p_adj, sig) %>%
      dplyr::rename(PC1_r = r, PC1_p = p, PC1_p_adj = p_adj, PC1_sig = sig),
    df2 %>% dplyr::select(Niche, Var, Label, r, p, p_adj, sig) %>%
      dplyr::rename(PC2_r = r, PC2_p = p, PC2_p_adj = p_adj, PC2_sig = sig),
    by = c("Niche", "Var", "Label")
  )
}

merged_mic <- merge_pc(pc1_mic, pc2_mic)
merged_net <- merge_pc(pc1_net, pc2_net)

# 保存合并表
write_csv(merged_mic,
          file.path(paste0(out_dir,"FigS14_support/"), "TableS_PC1_vs_PC2_microbes.csv"))
write_csv(merged_net,
          file.path(paste0(out_dir,"FigS14_support/"), "TableS_PC1_vs_PC2_network.csv"))

# ============================================================
# 4. 绘图函数：并排条形图（PC1 蓝 + PC2 红）
# ============================================================
plot_contrast <- function(df, title_txt, label_levels) {
  
  long_df <- df %>%
    pivot_longer(cols = c(PC1_r, PC2_r),
                 names_to = "PC", values_to = "r") %>%
    mutate(
      PC  = sub("_r", "", PC),
      sig = ifelse(PC == "PC1", PC1_sig, PC2_sig),
      sig = ifelse(is.na(sig), "", sig)
    )
  
  long_df$Niche <- factor(long_df$Niche,
                          levels = c("Rootzone", "Rhizosphere", "Root", "Nodule"))
  long_df$Label <- factor(long_df$Label, levels = label_levels)
  long_df$PC    <- factor(long_df$PC, levels = c("PC1", "PC2"))
  
  ggplot(long_df, aes(x = Label, y = r, fill = PC)) +
    geom_col(position = position_dodge(width = 0.8),
             width = 0.7, color = "black", linewidth = 0.2) +
    geom_hline(yintercept = 0, color = "black", linewidth = 0.3) +
    geom_text(aes(label = sig,
                  y = ifelse(r >= 0, r + 0.05, r - 0.05)),
              position = position_dodge(width = 0.8),
              size = 6 / .pt, family = "sans", color = "black") +
    scale_fill_manual(values = c("PC1" = "#4A7FB5", "PC2" = "#E27A7A"),
                      name = NULL) +
    facet_grid(Niche ~ ., scales = "free_y", space = "free_y") +
    coord_flip() +
    labs(x = NULL, y = "Pearson r", title = title_txt) +
    theme_bw(base_size = 6, base_family = "sans") +
    theme(
      text              = element_text(size = 6, family = "sans", color = "black"),
      axis.text         = element_text(size = 6, family = "sans", color = "black"),
      axis.title        = element_text(size = 6, family = "sans", color = "black"),
      plot.title        = element_text(size = 6, family = "sans", color = "black",
                                       hjust = 0.5),
      strip.text        = element_text(size = 6, family = "sans", color = "black"),
      strip.background  = element_rect(fill = "grey92", color = "black",
                                       linewidth = 0.2),
      legend.position   = "top",
      legend.text       = element_text(size = 6, family = "sans", color = "black"),
      legend.key.size   = unit(4, "mm"),
      panel.grid        = element_blank(),
      panel.border      = element_rect(color = "black", fill = NA, linewidth = 0.3),
      axis.ticks        = element_line(color = "black", linewidth = 0.2),
      axis.ticks.length = unit(0.8, "mm"),
      plot.margin       = unit(c(2, 2, 2, 2), "mm")
    )
}

# ============================================================
# 5. 微生物群落指标
# ============================================================
micro_levels <- c(
  "AMF richness", "AMF Shannon", "AMF PCoA1", "AMF PCoA2",
  "Paraglomus", "Glomus",
  "Rhizobia richness", "Rhizobia Shannon",
  "Rhizobia PCoA1", "Rhizobia PCoA2",
  "Sinorhizobium", "Bradyrhizobium", "Pseudolabrys"
)

p_mic <- plot_contrast(
  merged_mic,
  title_txt = "PC1 (blue) vs PC2 (red) — microbial community metrics",
  label_levels = rev(micro_levels)
)

p_mic
#ggsave(file.path(out_dir, "Fig_Contrast_PC1_PC2_microbes.pdf"),
#       p_mic, width = 100, height = 180, units = "mm", dpi = 300, device = "pdf")

# ============================================================
# 6. 网络拓扑指标
# ============================================================
net_levels <- c(
  "Node number", "Edge number", "Network density", "Average degree",
  "Positive cohesion", "Negative cohesion",
  "Cohesion ratio (pos/neg)", "Robustness"
)

p_net <- plot_contrast(
  merged_net,
  title_txt = "PC1 (blue) vs PC2 (red) — network topology",
  label_levels = rev(net_levels)
)

p_net
#ggsave(file.path(out_dir, "Fig_Contrast_PC1_PC2_network.pdf"),
#       p_net, width = 100, height = 140, units = "mm", dpi = 300, device = "pdf")

# ============================================================
# 7. 显著项计数汇总（辅助信息）
# ============================================================
summarise_sig <- function(df, type_name) {
  df %>%
    summarise(
      Type  = type_name,
      PC1_n_sig      = sum(PC1_p_adj < 0.05, na.rm = TRUE),
      PC1_n_nominal  = sum(PC1_p < 0.05, na.rm = TRUE),
      PC2_n_sig      = sum(PC2_p_adj < 0.05, na.rm = TRUE),
      PC2_n_nominal  = sum(PC2_p < 0.05, na.rm = TRUE),
      Total_tests    = n()
    )
}

sig_summary <- bind_rows(
  summarise_sig(merged_mic, "Microbial community"),
  summarise_sig(merged_net, "Network topology")
)

write_csv(sig_summary, file.path(paste0(out_dir,"FigS14_support/"), "TableS_PC1_vs_PC2_significance_counts.csv"))

cat("\n===== PC1 vs PC2 显著性计数 =====\n")
print(sig_summary, row.names = FALSE)

cat("\n===== 完成 =====\n")
cat("结果目录 :", out_dir, "\n")
cat("微生物对照图 : Fig_Contrast_PC1_PC2_microbes.pdf\n")
cat("网络对照图   : Fig_Contrast_PC1_PC2_network.pdf\n")
cat("合并表       : TableS_PC1_vs_PC2_microbes.csv / TableS_PC1_vs_PC2_network.csv\n")
cat("显著性计数   : TableS_PC1_vs_PC2_significance_counts.csv\n")

# =============================================================================
# Fig.4D:PC1 vs PC2 × 微生物指标 热图（4 个 Niche 横向分面）
# Fig.4E:改版：PC1 vs PC2 × 网络指标 热图（4 个 Niche 横向分面）
# =============================================================================

rm(list = ls())

library(readr)
library(dplyr)
library(tidyr)
library(ggplot2)

setwd("E:/Github/Soil-legacy-effect-figures/")

out_dir <- "Fig5_TableS7_TableS8_TableS9_FigS10_FigS14/FigS14_support/"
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
ggsave(file.path(out_dir, "FigS14_heatmap_microbes.pdf"),
       p_mic, width = 100, height = 80, units = "mm", dpi = 300, device = "pdf")
write.csv(merged_mic,file = file.path(out_dir, "FigS14_heatmap_microbes.csv"))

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
ggsave(file.path(out_dir, "FigS14_heatmap_network.pdf"),
       p_net, width = 100, height = 65, units = "mm", dpi = 300, device = "pdf")
write.csv(merged_net,file = file.path(out_dir, "FigS14_heatmap_network.csv"))
cat("\n完成：\n",
    "  ", file.path(out_dir, "Fig_Heatmap_PC1_PC2_microbes.pdf"), "\n",
    "  ", file.path(out_dir, "Fig_Heatmap_PC1_PC2_network.pdf"), "\n")
