# =============================================================================
# 用网络拓扑指标解释 RES PC2（协作梯度）—— 4 生态位
# 数据：All_SubNetwork_Topology_4Niches.csv
# 输出：分面条形图（BH 校正后星号）+ 探索性散点图（未校正 P < 0.05）+ CSV
# =============================================================================

rm(list = ls())

library(readr)
library(dplyr)
library(tidyr)
library(ggplot2)
library(patchwork)

setwd("E:/Github/Soil-legacy-effect-figures/")

treat_colors <- c("CK" = "#3162A0", "M" = "#3FBDA7", "NPK" = "#F08080")

out_dir <- "Fig5_TableS7_TableS8_TableS9_FigS10_FigS14/FigS14_support/FigS14_PC2_network"
tab_dir <- file.path(out_dir, "Tables")
dir.create(tab_dir, showWarnings = FALSE, recursive = TRUE)

# ============================================================
# 1. 读取 PC2 得分
# ============================================================
res_scores <- read_csv("Fig5_TableS7_TableS8_TableS9_FigS10_FigS14/RES_sample_scores.csv",
                       show_col_types = FALSE)

# ============================================================
# 2. 读取网络拓扑数据
# ============================================================
net_file <- "Fig4_FigS9_TableS3_TableS4/All_SubNetwork_Topology_4Niches.csv"

net_raw <- read_csv(net_file, show_col_types = FALSE)

cat("\n=== 网络拓扑文件 ===\n")
cat("维度:", dim(net_raw), "\n")
cat("列名:\n"); print(colnames(net_raw))
cat("\nNiche 分布:\n"); print(table(net_raw$Niche))

# ============================================================
# 3. 生态位定义
# ============================================================
niche_levels <- c("Rootzone", "Rhizosphere", "Root", "Nodule")

# 网络指标（保留在数据里的列，注意 Modularity 可能全为 0，后续按需过滤）
net_vars <- c(
  "Node", "Edge", "Density", "Degree",
  "Cohesion_Positive", "Cohesion_Negative", "Cohesion_Ratio",
  "Robustness_NaturalConn"
)

net_labels <- c(
  "Node"                   = "Node number",
  "Edge"                   = "Edge number",
  "Density"                = "Network density",
  "Degree"                 = "Average degree",
  "Cohesion_Positive"      = "Positive cohesion",
  "Cohesion_Negative"      = "Negative cohesion",
  "Cohesion_Ratio"         = "Cohesion ratio (pos/neg)",
  "Robustness_NaturalConn" = "Robustness"
)

# ============================================================
# 4. 解析 PC2 侧 key
# ============================================================
res_scores_key <- res_scores %>%
  mutate(
    treatment_key = sub("_.*", "", as.character(sample)),
    rep_key       = sub(".*_", "", as.character(sample))
  )

pc2_key <- res_scores_key %>%
  dplyr::select(sample, treatment, PC1, PC2, treatment_key, rep_key)

# ============================================================
# 5. 逐生态位处理：合并 + Pearson + BH
# ============================================================
all_cor <- data.frame()
merged_by_niche <- list()   # 保存每个生态位的合并数据，供散点图使用

for (nc in niche_levels) {
  cat("\n========== Niche =", nc, "==========\n")
  
  net_sub <- net_raw %>% filter(Niche == nc)
  if (nrow(net_sub) == 0) {
    cat("  该生态位无数据，跳过\n"); next
  }
  
  # Sample 格式 "CK.Z.1"
  net_sub_key <- net_sub %>%
    mutate(
      treatment_key = sub("\\..*", "", as.character(Sample)),
      rep_key       = sub(".*\\.", "", as.character(Sample))
    )
  
  merged <- merge(
    pc2_key,
    net_sub_key[, c("treatment_key", "rep_key", net_vars)],
    by = c("treatment_key", "rep_key")
  )
  
  cat("  合并后样本数:", nrow(merged), "\n")
  print(table(merged$treatment))
  
  merged_by_niche[[nc]] <- merged
  
  # 过滤掉零方差 / 几乎无变异的指标
  net_vars_valid <- net_vars[sapply(merged[, net_vars], function(x)
    length(unique(na.omit(x))) >= 3)]
  
  cat("  有效指标:", paste(net_vars_valid, collapse = ", "), "\n")
  
  tmp <- data.frame()
  for (mv in net_vars_valid) {
    x <- merged[[mv]]
    if (all(is.na(x)) || sd(x, na.rm = TRUE) == 0) next
    
    ct <- suppressWarnings(cor.test(x, merged$PC2, method = "pearson"))
    tmp <- rbind(tmp, data.frame(
      Niche         = nc,
      Network_var   = mv,
      Network_label = net_labels[mv],
      r             = round(ct$estimate, 3),
      p             = ct$p.value,
      n             = sum(complete.cases(x, merged$PC2)),
      stringsAsFactors = FALSE
    ))
  }
  
  if (nrow(tmp) > 0) {
    tmp$p_adj <- p.adjust(tmp$p, method = "BH")
    tmp$sig <- ifelse(tmp$p_adj < 0.001, "***",
                      ifelse(tmp$p_adj < 0.01, "**",
                             ifelse(tmp$p_adj < 0.05, "*", "")))
    all_cor <- rbind(all_cor, tmp)
  }
}

# ============================================================
# 6. 汇总输出
# ============================================================
write_csv(all_cor, file.path(tab_dir, "TableNet_PC2_vs_network_4Niches.csv"))

cat("\n=== PC2 vs 网络拓扑指标（4 生态位，Pearson + BH 分生态位校正）===\n")
print(all_cor[, c("Niche", "Network_label", "r", "p", "p_adj", "sig", "n")],
      row.names = FALSE)

# ============================================================
# 7. 分面条形图（BH 校正后显著星号）
# ============================================================
if (nrow(all_cor) > 0) {
  
  bar_df <- all_cor
  bar_df$Niche <- factor(bar_df$Niche, levels = niche_levels)
  bar_df$Network_label <- factor(bar_df$Network_label,
                                 levels = rev(unname(net_labels)))
  bar_df$direction <- ifelse(bar_df$r >= 0, "Positive", "Negative")
  
  p_bar <- ggplot(bar_df, aes(x = Network_label, y = r, fill = direction)) +
    geom_col(width = 0.7, color = "black", linewidth = 0.2) +
    geom_hline(yintercept = 0, color = "black", linewidth = 0.3) +
    geom_text(aes(label = sig,
                  y = ifelse(r >= 0, r + 0.02, r - 0.02)),
              size = 6 / .pt, family = "sans", color = "black") +
    scale_fill_manual(values = c("Positive" = "#F08080",
                                 "Negative" = "#3162A0"),
                      guide = "none") +
    facet_grid(Niche ~ ., scales = "free_y", space = "free_y") +
    coord_flip() +
    labs(x = NULL,
         y = "Pearson r (PC2 vs network metric)",
         title = "PC2 vs network topology across four niches (Pearson + BH)") +
    theme_bw(base_size = 6, base_family = "sans") +
    theme(
      text              = element_text(size = 6, family = "sans", color = "black"),
      axis.text         = element_text(size = 6, family = "sans", color = "black"),
      axis.title        = element_text(size = 6, family = "sans", color = "black"),
      plot.title        = element_text(size = 6, family = "sans",
                                       color = "black", hjust = 0.5),
      strip.text        = element_text(size = 6, family = "sans", color = "black"),
      strip.background  = element_rect(fill = "grey92", color = "black",
                                       linewidth = 0.2),
      panel.grid        = element_blank(),
      panel.border      = element_rect(color = "black", fill = NA, linewidth = 0.3),
      axis.ticks        = element_line(color = "black", linewidth = 0.2),
      axis.ticks.length = unit(0.8, "mm"),
      plot.margin       = unit(c(2, 2, 2, 2), "mm")
    )
  p_bar
  ggsave(file.path(out_dir, "FigS14_PC2_network_bar.pdf"),
         p_bar, width = 100, height = 130, units = "mm", dpi = 300, device = "pdf")
  cat("\n条形图已保存\n")
  
  # ============================================================
  # 8. 探索性散点图（未校正 P < 0.05）
  # ============================================================
  sig_df <- all_cor %>% filter(p < 0.05)
  sig_df <- sig_df[order(sig_df$p), ]
  
  cat("\n未校正 P < 0.05 的网络指标数：", nrow(sig_df), "\n")
  if (nrow(sig_df) > 0) {
    print(sig_df[, c("Niche", "Network_label", "r", "p", "p_adj")],
          row.names = FALSE)
  }
  
  if (nrow(sig_df) > 0) {
    scatter_list <- list()
    for (i in seq_len(nrow(sig_df))) {
      nc        <- sig_df$Niche[i]
      mv        <- sig_df$Network_var[i]
      lbl       <- sig_df$Network_label[i]
      r_val     <- sig_df$r[i]
      p_val     <- sig_df$p[i]
      
      merged <- merged_by_niche[[nc]]
      
      annot_txt <- sprintf("r = %.2f\nP = %.3f (uncorrected)", r_val, p_val)
      
      x_range <- range(merged[[mv]], na.rm = TRUE)
      y_range <- range(merged$PC2, na.rm = TRUE)
      
      p <- ggplot(merged, aes(x = .data[[mv]], y = PC2)) +
        geom_smooth(method = "lm", se = TRUE, color = "grey40",
                    linewidth = 0.35, alpha = 0.15, fullrange = TRUE) +
        geom_point(aes(fill = treatment), shape = 21, size = 2,
                   color = "black", stroke = 0.3) +
        scale_fill_manual(values = treat_colors, name = NULL) +
        annotate("text",
                 x = x_range[1], y = y_range[2],
                 label = annot_txt,
                 hjust = 0, vjust = 1,
                 size = 6 / .pt, family = "sans", color = "black") +
        labs(
          x = paste0(lbl, " (", nc, ")"),
          y = "PC2 (Collaboration gradient)",
          title = sprintf("%s — %s", nc, lbl)
        ) +
        theme_bw(base_size = 6, base_family = "sans") +
        theme(
          text              = element_text(size = 6, family = "sans", color = "black"),
          axis.text         = element_text(size = 6, family = "sans", color = "black"),
          axis.title        = element_text(size = 6, family = "sans", color = "black"),
          plot.title        = element_text(size = 6, family = "sans",
                                           color = "black", hjust = 0.5),
          legend.position   = "bottom",
          legend.text       = element_text(size = 6, family = "sans", color = "black"),
          legend.key.size   = unit(3, "mm"),
          panel.grid        = element_blank(),
          panel.border      = element_rect(color = "black", fill = NA, linewidth = 0.3),
          axis.ticks        = element_line(color = "black", linewidth = 0.2),
          axis.ticks.length = unit(0.8, "mm"),
          plot.margin       = unit(c(2, 2, 2, 2), "mm")
        )
      scatter_list[[i]] <- p
    }
    
    n_col <- min(3, length(scatter_list))
    p_scatter <- wrap_plots(scatter_list, ncol = n_col) +
      plot_annotation(
        caption = paste0(
          "Exploratory analysis; P values are uncorrected for multiple comparisons ",
          "(n = 15 per niche). Results should be considered hypothesis-generating."
        ),
        theme = theme(
          plot.caption = element_text(size = 5, family = "sans",
                                      color = "grey30", hjust = 0)
        )
      )
    p_scatter
    
    ggsave(file.path(out_dir, "Fig_Net_PC2_scatter_exploratory.pdf"),
           p_scatter,
           width  = 55 * n_col,
           height = 55 * ceiling(length(scatter_list) / n_col) + 12,
           units  = "mm", dpi = 300, device = "pdf")
    
    ggsave(file.path(out_dir, "Fig_Net_PC2_scatter_exploratory.png"),
           p_scatter,
           width  = 55 * n_col,
           height = 55 * ceiling(length(scatter_list) / n_col) + 12,
           units  = "mm", dpi = 300, bg = "white")
    
    cat("探索性散点图已保存（", length(scatter_list), "个指标）\n")
    
    write_csv(
      sig_df[, c("Niche", "Network_var", "Network_label", "r", "p", "p_adj", "n")],
      file.path(tab_dir, "TableNet_PC2_exploratory_nominal.csv")
    )
    cat("探索性结果表：TableNet_PC2_exploratory_nominal.csv\n")
    
  } else {
    cat("未校正 P < 0.05 的网络指标为 0，跳过探索性散点图。\n")
  }
} else {
  cat("\nall_cor 为空，无相关结果，跳过绘图。\n")
}

# ============================================================
# 9. 完成提示
# ============================================================
cat("\n===== 网络拓扑 × PC2（4 生态位）分析完成 =====\n")
cat("结果目录 :", out_dir, "\n")
cat("统计总表 : TableNet_PC2_vs_network_4Niches.csv\n")
cat("条形图   : FigS14_PC2_network_bar.pdf\n")
if (exists("sig_df") && nrow(sig_df) > 0) {
  cat("散点图   : Fig_Net_PC2_scatter_exploratory.pdf\n")
}

