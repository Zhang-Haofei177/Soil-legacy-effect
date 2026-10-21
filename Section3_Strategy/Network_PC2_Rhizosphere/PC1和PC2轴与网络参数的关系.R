# =============================================================================
# 用网络拓扑指标解释 RES PC2（协作梯度）
# 数据：All_SubNetwork_Topology_4Niches.csv
# 假设：网络合作强度越高，PC2（外包端）越正
# =============================================================================

rm(list = ls())

library(readr)
library(dplyr)
library(tidyr)
library(ggplot2)
library(patchwork)

setwd("E:/施肥类型的遗留效应")

treat_colors <- c("CK" = "#3162A0", "M" = "#3FBDA7", "NPK" = "#F08080")

# ============================================================
# 用户配置
# ============================================================
niche_target <- "Rhizosphere"   # 可选 "Rootzone", "Rhizosphere", "Root", "Nodule"

out_dir <- paste0("08_Figures/Section3_Strategy/Network_PC2_", niche_target)
tab_dir <- file.path(out_dir, "Tables")
dir.create(tab_dir, showWarnings = FALSE, recursive = TRUE)

# ============================================================
# 1. 读取 PC2 得分
# ============================================================
res_scores <- read_csv("08_Figures/Section3_Strategy/RES/RES_sample_scores.csv",
                       show_col_types = FALSE)

# ============================================================
# 2. 读取网络拓扑数据
# ============================================================
net_file <- "08_Figures/Fig4_network/Legacy effect (metacommunity cross-kingdom co-occurrence network)/All_SubNetwork_Topology_4Niches.csv"

net_raw <- read_csv(net_file, show_col_types = FALSE)

cat("\n=== 网络拓扑文件 ===\n")
cat("维度:", dim(net_raw), "\n")
cat("列名:\n"); print(colnames(net_raw))
cat("\nNiche 分布:\n"); print(table(net_raw$Niche))
cat("\nSample 示例:\n"); print(head(net_raw$Sample, 10))

# ============================================================
# 3. 筛选目标生态位
# ============================================================
net_sub <- net_raw %>%
  filter(Niche == niche_target)

cat(sprintf("\n=== 筛选 Niche = %s ===\n", niche_target))
cat("样本数:", nrow(net_sub), "\n")
cat("Sample 示例:\n"); print(head(net_sub$Sample, 10))

# ============================================================
# 4. 解析 key 后与 RES 合并
# ============================================================
# RES: "CK_1" → treatment=CK, rep=1
res_scores_key <- res_scores %>%
  mutate(
    treatment_key = sub("_.*", "", as.character(sample)),
    rep_key       = sub(".*_", "", as.character(sample))
  )

# 网络拓扑: "CK.Z.1" → treatment=CK, rep=1
net_sub_key <- net_sub %>%
  mutate(
    treatment_key = sub("\\..*", "", as.character(Sample)),
    rep_key       = sub(".*\\.", "", as.character(Sample))
  )

merged <- merge(
  res_scores_key[, c("sample", "treatment", "PC1", "PC2",
                     "treatment_key", "rep_key")],
  net_sub_key[, c("treatment_key", "rep_key",
                  "Node", "Edge", "Density", "Degree",
                  "Modularity",
                  "Cohesion_Positive", "Cohesion_Negative", "Cohesion_Ratio",
                  "Robustness_NaturalConn")],
  by = c("treatment_key", "rep_key")
)

cat("\n合并后样本数:", nrow(merged), "\n")
print(table(merged$treatment))

# ============================================================
# 5. Pearson 相关 + BH 校正（PC2 vs 网络指标）
# ============================================================
net_vars <- c(
  "Node", "Edge", "Density", "Degree", "Modularity",
  "Cohesion_Positive", "Cohesion_Negative", "Cohesion_Ratio",
  "Robustness_NaturalConn"
)

net_labels <- c(
  "Node"                   = "Node number",
  "Edge"                   = "Edge number",
  "Density"                = "Network density",
  "Degree"                 = "Average degree",
  "Modularity"             = "Modularity",
  "Cohesion_Positive"      = "Positive cohesion",
  "Cohesion_Negative"      = "Negative cohesion",
  "Cohesion_Ratio"         = "Cohesion ratio (pos/neg)",
  "Robustness_NaturalConn" = "Robustness"
)

# 过滤掉零方差的指标（如 Modularity 全为 0）
net_vars_valid <- net_vars[sapply(merged[, net_vars], function(x) length(unique(x)) >= 3)]
cat("\n有效指标:", paste(net_vars_valid, collapse = ", "), "\n")

# PC2 相关
cor_pc2 <- data.frame()
for (mv in net_vars_valid) {
  x <- merged[[mv]]
  ct <- suppressWarnings(cor.test(x, merged$PC2, method = "pearson"))
  cor_pc2 <- rbind(cor_pc2, data.frame(
    Network_var = net_labels[mv],
    Network_key = mv,
    r = round(ct$estimate, 3),
    p = ct$p.value,
    n = nrow(merged),
    stringsAsFactors = FALSE
  ))
}
cor_pc2$p_adj <- p.adjust(cor_pc2$p, method = "BH")
cor_pc2$sig <- ifelse(cor_pc2$p_adj < 0.001, "***",
                      ifelse(cor_pc2$p_adj < 0.01, "**",
                             ifelse(cor_pc2$p_adj < 0.05, "*", "")))
cor_pc2 <- cor_pc2[order(cor_pc2$p_adj), ]
write_csv(cor_pc2, file.path(tab_dir, "TableNet1_PC2_vs_network.csv"))

cat("\n=== PC2 vs 网络拓扑指标（Pearson + BH）===\n")
print(cor_pc2[, c("Network_var", "r", "p", "p_adj", "sig")], row.names = FALSE)

# PC1 相关（作为对照）
cor_pc1 <- data.frame()
for (mv in net_vars_valid) {
  x <- merged[[mv]]
  ct <- suppressWarnings(cor.test(x, merged$PC1, method = "pearson"))
  cor_pc1 <- rbind(cor_pc1, data.frame(
    Network_var = net_labels[mv],
    r = round(ct$estimate, 3),
    p = ct$p.value,
    stringsAsFactors = FALSE
  ))
}
cor_pc1$p_adj <- p.adjust(cor_pc1$p, method = "BH")
cor_pc1$sig <- ifelse(cor_pc1$p_adj < 0.001, "***",
                      ifelse(cor_pc1$p_adj < 0.01, "**",
                             ifelse(cor_pc1$p_adj < 0.05, "*", "")))
write_csv(cor_pc1, file.path(tab_dir, "TableNet2_PC1_vs_network.csv"))

cat("\n=== PC1 vs 网络拓扑指标（对照）===\n")
print(cor_pc1[, c("Network_var", "r", "p", "p_adj", "sig")], row.names = FALSE)

# ============================================================
# 6. 条形图：PC2 vs 所有网络指标
# ============================================================
cor_bar <- cor_pc2
cor_bar$Network_var <- factor(cor_bar$Network_var,
                              levels = cor_bar$Network_var[order(cor_bar$r)])
cor_bar$direction <- ifelse(cor_bar$r >= 0, "Positive", "Negative")

p_bar_pc2 <- ggplot(cor_bar, aes(x = Network_var, y = r, fill = direction)) +
  geom_col(width = 0.7, color = "black", linewidth = 0.2) +
  geom_hline(yintercept = 0, color = "black", linewidth = 0.3) +
  geom_text(aes(label = sig,
                y = ifelse(r >= 0, r + 0.02, r - 0.02)),
            size = 6 / .pt, family = "sans", color = "black") +
  scale_fill_manual(values = c("Positive" = "#F08080", "Negative" = "#3162A0"),
                    guide = "none") +
  coord_flip() +
  labs(x = NULL, y = "Pearson r (PC2 vs network metric)",
       title = paste0("PC2 vs network topology (", niche_target, ")")) +
  theme_bw(base_size = 6, base_family = "sans") +
  theme(
    text = element_text(size = 6, family = "sans", color = "black", face = "plain"),
    axis.text = element_text(size = 6, family = "sans", color = "black", face = "plain"),
    axis.title = element_text(size = 6, family = "sans", color = "black", face = "plain"),
    plot.title = element_text(size = 6, family = "sans", color = "black",
                              face = "plain", hjust = 0.5),
    panel.grid = element_blank(),
    panel.border = element_rect(color = "black", fill = NA, linewidth = 0.3),
    axis.ticks = element_line(color = "black", linewidth = 0.2),
    axis.ticks.length = unit(0.8, "mm"),
    plot.margin = unit(c(2, 2, 2, 2), "mm")
  )
p_bar_pc2
ggsave(file.path(out_dir, "Fig_Net_PC2_bar.pdf"),
       p_bar_pc2, width = 90, height = 70, units = "mm", dpi = 300)

# ============================================================
# 7. 散点图：PC2 vs Cohesion_Ratio（假设最相关的指标）
# ============================================================
if ("Cohesion_Ratio" %in% net_vars_valid) {
  ct_cr <- cor.test(merged$Cohesion_Ratio, merged$PC2, method = "pearson")
  label_cr <- sprintf("r = %.3f, p = %.3f, p_adj = %.3f",
                      ct_cr$estimate, ct_cr$p.value,
                      cor_pc2$p_adj[cor_pc2$Network_key == "Cohesion_Ratio"])
  
  p_cr <- ggplot(merged, aes(x = Cohesion_Ratio, y = PC2)) +
    geom_smooth(method = "lm", se = TRUE, color = "grey40",
                linewidth = 0.3, alpha = 0.15) +
    geom_point(aes(fill = treatment), shape = 21, size = 2.2,
               color = "black", stroke = 0.3) +
    scale_fill_manual(values = treat_colors) +
    annotate("text",
             x = min(merged$Cohesion_Ratio),
             y = max(merged$PC2),
             label = label_cr, hjust = 0, vjust = 1,
             size = 6 / .pt, family = "sans", color = "black") +
    labs(x = "Cohesion ratio (positive/negative)",
         y = "PC2 (Collaboration gradient)") +
    theme_bw(base_size = 6, base_family = "sans") +
    theme(
      text = element_text(size = 6, family = "sans", color = "black", face = "plain"),
      axis.text = element_text(size = 6, family = "sans", color = "black", face = "plain"),
      axis.title = element_text(size = 6, family = "sans", color = "black", face = "plain"),
      legend.position = "right",
      legend.title = element_blank(),
      legend.text = element_text(size = 6, family = "sans", color = "black", face = "plain"),
      legend.key.size = unit(3, "mm"),
      panel.grid = element_blank(),
      panel.border = element_rect(color = "black", fill = NA, linewidth = 0.3),
      axis.ticks = element_line(color = "black", linewidth = 0.2),
      axis.ticks.length = unit(0.8, "mm"),
      plot.margin = unit(c(2, 2, 2, 2), "mm")
    )
  ggsave(file.path(out_dir, "Fig_Net_PC2_vs_CohesionRatio.pdf"),
         p_cr, width = 90, height = 70, units = "mm", dpi = 300)
}

# ============================================================
# 8. 散点图：PC2 vs Degree 和 Density（补充）
# ============================================================
plot_scatter_net <- function(var, label) {
  ct <- cor.test(merged[[var]], merged$PC2, method = "pearson")
  lab <- sprintf("r = %.3f, p = %.3f", ct$estimate, ct$p.value)
  
  ggplot(merged, aes(x = .data[[var]], y = PC2)) +
    geom_smooth(method = "lm", se = TRUE, color = "grey40",
                linewidth = 0.3, alpha = 0.15) +
    geom_point(aes(fill = treatment), shape = 21, size = 2.2,
               color = "black", stroke = 0.3) +
    scale_fill_manual(values = treat_colors) +
    annotate("text",
             x = min(merged[[var]]), y = max(merged$PC2),
             label = lab, hjust = 0, vjust = 1,
             size = 6 / .pt, family = "sans", color = "black") +
    labs(x = label, y = "PC2 (Collaboration gradient)") +
    theme_bw(base_size = 6, base_family = "sans") +
    theme(
      text = element_text(size = 6, family = "sans", color = "black", face = "plain"),
      axis.text = element_text(size = 6, family = "sans", color = "black", face = "plain"),
      axis.title = element_text(size = 6, family = "sans", color = "black", face = "plain"),
      legend.position = "none",
      panel.grid = element_blank(),
      panel.border = element_rect(color = "black", fill = NA, linewidth = 0.3),
      axis.ticks = element_line(color = "black", linewidth = 0.2),
      axis.ticks.length = unit(0.8, "mm"),
      plot.margin = unit(c(2, 2, 2, 2), "mm")
    )
}

plot_list <- list()
if ("Degree" %in% net_vars_valid)
  plot_list[["Degree"]] <- plot_scatter_net("Degree", "Average degree")
if ("Density" %in% net_vars_valid)
  plot_list[["Density"]] <- plot_scatter_net("Density", "Network density")
if ("Robustness_NaturalConn" %in% net_vars_valid)
  plot_list[["Robustness"]] <- plot_scatter_net("Robustness_NaturalConn", "Robustness")

if (length(plot_list) > 0) {
  p_scatter <- wrap_plots(plot_list, ncol = min(3, length(plot_list)))
  ggsave(file.path(out_dir, "Fig_Net_PC2_scatter_supp.pdf"),
         p_scatter,
         width  = 55 * min(3, length(plot_list)),
         height = 55,
         units = "mm", dpi = 300)
}

cat("\n========== 分析完成 ==========\n")
cat("结果保存在:", out_dir, "\n")
# ============================================================
# 9. 双联图：PC1 和 PC2 vs 网络指标
# ============================================================
plot_both <- function(var, label) {
  # PC1
  ct1 <- cor.test(merged[[var]], merged$PC1, method = "pearson")
  p1 <- ggplot(merged, aes(x = .data[[var]], y = PC1)) +
    geom_smooth(method = "lm", se = TRUE, color = "#3162A0",
                linewidth = 0.4, alpha = 0.15) +
    geom_point(aes(fill = treatment), shape = 21, size = 2.2,
               color = "black", stroke = 0.3) +
    scale_fill_manual(values = treat_colors, guide = "none") +
    annotate("text", x = min(merged[[var]]), y = max(merged$PC1),
             label = sprintf("r = %.3f, p_adj = %.3f",
                             ct1$estimate,
                             cor_pc1$p_adj[cor_pc1$Network_var == label]),
             hjust = 0, vjust = 1,
             size = 6 / .pt, family = "sans", color = "#3162A0") +
    labs(x = label, y = "PC1 (Conservation)") +
    theme_bw(base_size = 6, base_family = "sans") +
    theme(text = element_text(size = 6, family = "sans", color = "black", face = "plain"),
          axis.text = element_text(size = 6, family = "sans", color = "black", face = "plain"),
          axis.title = element_text(size = 6, family = "sans", color = "black", face = "plain"),
          legend.position = "none",
          panel.grid = element_blank(),
          panel.border = element_rect(color = "black", fill = NA, linewidth = 0.3),
          axis.ticks = element_line(color = "black", linewidth = 0.2),
          axis.ticks.length = unit(0.8, "mm"),
          plot.margin = unit(c(2, 2, 2, 2), "mm"))
  
  # PC2
  ct2 <- cor.test(merged[[var]], merged$PC2, method = "pearson")
  p2 <- ggplot(merged, aes(x = .data[[var]], y = PC2)) +
    geom_smooth(method = "lm", se = TRUE, color = "#F08080",
                linewidth = 0.4, alpha = 0.15) +
    geom_point(aes(fill = treatment), shape = 21, size = 2.2,
               color = "black", stroke = 0.3) +
    scale_fill_manual(values = treat_colors, guide = "none") +
    annotate("text", x = min(merged[[var]]), y = max(merged$PC2),
             label = sprintf("r = %.3f, p_adj = %.3f",
                             ct2$estimate,
                             cor_pc2$p_adj[cor_pc2$Network_key == var]),
             hjust = 0, vjust = 1,
             size = 6 / .pt, family = "sans", color = "#F08080") +
    labs(x = label, y = "PC2 (Collaboration)") +
    theme_bw(base_size = 6, base_family = "sans") +
    theme(text = element_text(size = 6, family = "sans", color = "black", face = "plain"),
          axis.text = element_text(size = 6, family = "sans", color = "black", face = "plain"),
          axis.title = element_text(size = 6, family = "sans", color = "black", face = "plain"),
          legend.position = "none",
          panel.grid = element_blank(),
          panel.border = element_rect(color = "black", fill = NA, linewidth = 0.3),
          axis.ticks = element_line(color = "black", linewidth = 0.2),
          axis.ticks.length = unit(0.8, "mm"),
          plot.margin = unit(c(2, 2, 2, 2), "mm"))
  
  list(p1 = p1, p2 = p2)
}

# Robustness 双联
rb <- plot_both("Robustness_NaturalConn", "Network robustness")
p_dual <- rb$p1 | rb$p2
p_dual
ggsave(file.path(out_dir, "Fig_Net_PC1PC2_Robustness_dual.pdf"),
       p_dual, width = 120, height = 60, units = "mm", dpi = 300)

# Edge number 双联
ed <- plot_both("Edge", "Edge number")
p_dual_edge <- ed$p1 | ed$p2
ggsave(file.path(out_dir, "Fig_Net_PC1PC2_Edge_dual.pdf"),
       p_dual_edge, width = 120, height = 60, units = "mm", dpi = 300)