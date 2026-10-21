# =============================================================================
# Section 3.2 经典 RES 分析（不含根瘤性状）
# 性状：SRL, RTD, RD, RN, RS
# 输出：PCA 主图 + 所有关键三线表 + pearson/BH 校正热图
# =============================================================================

rm(list = ls())

library(readr)
library(dplyr)
library(tidyr)
library(ggplot2)
library(vegan)
library(agricolae)

setwd("E:/施肥类型的遗留效应")

treat_colors <- c("CK" = "#3162A0", "M" = "#3FBDA7", "NPK" = "#F08080")

out_dir <- "08_Figures/Section3_Strategy/RES"
tab_dir <- file.path(out_dir, "Tables")
dir.create(tab_dir, showWarnings = FALSE, recursive = TRUE)

# 便捷函数
print_section <- function(title) {
  cat("\n"); cat(strrep("=", 70), "\n"); cat(title, "\n"); cat(strrep("=", 70), "\n")
}
print_table <- function(df, title = NULL) {
  if (!is.null(title)) print_section(title)
  print(as.data.frame(df), row.names = FALSE); cat("\n")
}

# ============================================================
# 通用函数：pearson 相关 + BH 校正 + 热图
# ============================================================
make_cor_heatmap <- function(df, row_vars, col_vars,
                             row_labels, col_labels,
                             title = NULL,
                             out_pdf = NULL, out_csv = NULL) {
  
  result <- expand.grid(Row = row_vars, Col = col_vars, stringsAsFactors = FALSE)
  result$r <- NA; result$p <- NA
  
  for (i in 1:nrow(result)) {
    ct <- suppressWarnings(cor.test(df[[result$Row[i]]], df[[result$Col[i]]],
                                    method = "pearson"))
    result$r[i] <- ct$estimate
    result$p[i] <- ct$p.value
  }
  result$p_adj <- p.adjust(result$p, method = "BH")
  result$sig <- ifelse(result$p_adj < 0.001, "***",
                       ifelse(result$p_adj < 0.01, "**",
                              ifelse(result$p_adj < 0.05, "*", "")))
  
  result$Row_label <- factor(row_labels[result$Row], levels = row_labels[row_vars])
  result$Col_label <- factor(col_labels[result$Col], levels = col_labels[col_vars])
  
  if (!is.null(out_csv)) write_csv(result, out_csv)
  
  p <- ggplot(result, aes(x =Row_label , y = Col_label, fill = r)) +
    geom_tile(color = "white", linewidth = 0.3) +
    geom_text(aes(label = sig), size = 6 / .pt, family = "sans", color = "black") +
    scale_fill_gradient2(low = "#3162A0", mid = "white", high = "#F08080",
                         midpoint = 0, limits = c(-1, 1), name = "Pearson r") +
    labs(x = NULL, y = NULL, title = title) +
    theme_bw(base_size = 6, base_family = "sans") +
    theme(
      text              = element_text(size = 6, family = "sans", color = "black", face = "plain"),
      axis.text.x       = element_text(size = 6, family = "sans", color = "black",
                                       face = "plain", angle = 45, hjust = 1),
      axis.text.y       = element_text(size = 6, family = "sans", color = "black", face = "plain"),
      plot.title        = element_text(size = 6, family = "sans", color = "black",
                                       face = "plain", hjust = 0.5),
      legend.text       = element_text(size = 6, family = "sans", color = "black", face = "plain"),
      legend.title      = element_text(size = 6, family = "sans", color = "black", face = "plain"),
      legend.key.size   = unit(3, "mm"),
      panel.grid        = element_blank(),
      panel.border      = element_rect(color = "black", fill = NA, linewidth = 0.3),
      axis.ticks        = element_line(color = "black", linewidth = 0.2),
      axis.ticks.length = unit(0.8, "mm"),
      plot.margin       = unit(c(2, 2, 2, 2), "mm")
    )
  
  if (!is.null(out_pdf)) ggsave(out_pdf, p, width = 40, height = 65, units = "mm", dpi = 300,device = "pdf")
  return(list(plot = p, table = result))
}

# ============================================================
# 1. 数据读取与性状计算
# ============================================================
pheno_raw <- read_csv("00_RawData/大豆表型结果汇总.csv", show_col_types = FALSE)

pheno <- pheno_raw %>%
  filter(group %in% c("CK", "M", "NPK")) %>%
  mutate(
    treatment = factor(group, levels = c("CK", "M", "NPK")),
    SRL = (`Length(cm)` / 100) / `Root dry weight(g)`,
    RTD = `Root dry weight(g)` / `RootVolume(cm3)`,
    RD  = `AvgDiam(mm)`,
    RN  = `Total Nitrogen(mg/g)`,
    RS  = `Root dry weight(g)` / `Aboveground dry weight(g)`
  )

res_traits <- c("SRL", "RTD", "RD", "RN", "RS")
res_labels <- c(
  "SRL" = "Specific root length (m/g)",
  "RTD" = "Root tissue density (g/cm3)",
  "RD"  = "Root diameter (mm)",
  "RN"  = "Root nitrogen (mg/g)",
  "RS"  = "Root:shoot ratio"
)

pheno_res <- pheno[, c("sample", "treatment", res_traits)]
for (t in res_traits) pheno_res[[t]] <- log10(pheno_res[[t]])
pheno_res <- pheno_res[complete.cases(pheno_res), ]

print_section("样本信息")
cat("样本数:", nrow(pheno_res), "\n")
print(table(pheno_res$treatment))

# ============================================================
# 2. 性状描述统计 + Tukey（Table S1）
# ============================================================
table_traits_list <- list()
for (v in res_traits) {
  sub <- pheno[, c("treatment", v)]
  colnames(sub)[2] <- "Value"
  sub <- sub[complete.cases(sub), ]
  aov_m <- aov(Value ~ treatment, data = sub)
  tuk <- HSD.test(aov_m, "treatment", group = TRUE)$groups
  
  stats_df <- sub %>%
    group_by(treatment) %>%
    summarise(mean = mean(Value, na.rm = TRUE),
              se   = sd(Value, na.rm = TRUE) / sqrt(n()),
              .groups = "drop")
  stats_df$letter <- tuk$groups[match(stats_df$treatment, rownames(tuk))]
  stats_df$Trait <- v
  table_traits_list[[v]] <- stats_df
}
traits_long <- bind_rows(table_traits_list)
traits_long$Trait_label <- res_labels[traits_long$Trait]

traits_long$cell <- sprintf("%.3f \u00B1 %.3f %s",
                            traits_long$mean, traits_long$se, traits_long$letter)
table_S1 <- reshape(
  as.data.frame(traits_long[, c("Trait_label", "treatment", "cell")]),
  idvar = "Trait_label", timevar = "treatment", direction = "wide"
)
colnames(table_S1) <- sub("^cell\\.", "", colnames(table_S1))
write_csv(table_S1, file.path(tab_dir, "TableS1_RES_traits_summary.csv"))
print_table(table_S1, "Table S1. RES 性状描述统计")

# ============================================================
# 3. 性状相关矩阵（Table S2）
# ============================================================
cor_mat <- cor(pheno_res[, res_traits], use = "pairwise.complete.obs")
cor_df <- as.data.frame(round(cor_mat, 3))
cor_df$Trait <- rownames(cor_df)
cor_df <- cor_df[, c("Trait", res_traits)]
write_csv(cor_df, file.path(tab_dir, "TableS2_RES_trait_correlations.csv"))
print_table(cor_df, "Table S2. RES 性状相关矩阵")

# ============================================================
# 4. PCA（Table S3 方差，Table S4 载荷）
# ============================================================
res_pca <- prcomp(pheno_res[, res_traits], center = TRUE, scale. = TRUE)
pca_var <- summary(res_pca)$importance

table_S3 <- data.frame(
  Component = colnames(pca_var),
  SD = round(pca_var["Standard deviation", ], 4),
  Proportion = round(pca_var["Proportion of Variance", ], 4),
  Cumulative = round(pca_var["Cumulative Proportion", ], 4),
  row.names = NULL
)
write_csv(table_S3, file.path(tab_dir, "TableS3_RES_PCA_variance.csv"))
print_table(table_S3, "Table S3. PCA 方差解释")

loadings_all <- as.data.frame(round(res_pca$rotation, 4))
loadings_all$Trait <- rownames(loadings_all)
loadings_all$Trait_label <- res_labels[loadings_all$Trait]
loadings_out <- loadings_all[, c("Trait_label", colnames(res_pca$rotation))]
write_csv(loadings_out, file.path(tab_dir, "TableS4_RES_PCA_loadings.csv"))
print_table(loadings_out, "Table S4. PCA 载荷")

# 梯度识别
loadings <- as.data.frame(res_pca$rotation[, 1:2])
loadings$trait <- rownames(loadings)

identify_gradient <- function(load, pc) {
  pc_load <- load[[pc]]; names(pc_load) <- load$trait
  is_collab  <- sign(pc_load["SRL"]) != sign(pc_load["RD"])
  is_conserv <- sign(pc_load["RTD"]) != sign(pc_load["RN"])
  if (is_collab && !is_conserv) return("Collaboration gradient")
  if (is_conserv && !is_collab) return("Conservation gradient")
  if (is_collab && is_conserv)  return("Mixed gradient")
  return("Unclear")
}
print_section("梯度识别")
for (pc in c("PC1", "PC2")) {
  cat(sprintf("  %s (%.1f%%): %s\n", pc, pca_var[2, pc] * 100,
              identify_gradient(loadings, pc)))
}

# ============================================================
# 5. PERMANOVA（Table S5）
# ============================================================
res_dist <- dist(scale(pheno_res[, res_traits]))
res_permanova <- adonis2(res_dist ~ treatment,
                         data = data.frame(treatment = pheno_res$treatment),
                         permutations = 999)

table_S5 <- data.frame(
  Source = c("Treatment", "Residual", "Total"),
  Df = res_permanova$Df,
  SumOfSqs = round(res_permanova$SumOfSqs, 3),
  R2 = round(res_permanova$R2, 4),
  F = round(res_permanova$F, 3),
  p = c(res_permanova$`Pr(>F)`[1], NA, NA),
  row.names = NULL
)
write_csv(table_S5, file.path(tab_dir, "TableS5_RES_PERMANOVA.csv"))
print_table(table_S5, "Table S5. PERMANOVA")

# ============================================================
# 6. 处理中心点（Table S6）
# ============================================================
res_scores <- as.data.frame(res_pca$x)
res_scores$sample    <- pheno_res$sample
res_scores$treatment <- pheno_res$treatment

table_S6 <- res_scores %>%
  group_by(treatment) %>%
  summarise(
    PC1_mean = round(mean(PC1), 3), PC1_se = round(sd(PC1)/sqrt(n()), 3),
    PC2_mean = round(mean(PC2), 3), PC2_se = round(sd(PC2)/sqrt(n()), 3),
    .groups = "drop"
  )
write_csv(table_S6, file.path(tab_dir, "TableS6_RES_centroids.csv"))
print_table(table_S6, "Table S6. 各处理 PCA 中心点")

# ============================================================
# 7. RES 梯度 vs Rootzone 土壤（Pearson + BH 校正 + 热图）
#    自动纳入所有数值型土壤指标
# ============================================================
soil_file <- "00_RawData/SoilProperties/土壤性质.csv"
if (file.exists(soil_file)) {
  soil <- read_csv(soil_file, show_col_types = FALSE)
  soil_Z <- soil %>%
    filter(Niche == "Root_zone", Treatment %in% c("CK", "M", "NPK"))
  
  # ---------- 自动识别所有数值型土壤指标 ----------
  id_cols <- c("sample", "Sample", "Niche", "Treatment", "treatment",
               "treatment_key", "rep_key", "group", "Group")
  
  soil_vars <- setdiff(colnames(soil_Z), id_cols)
  soil_vars <- soil_vars[sapply(soil_Z[soil_vars], is.numeric)]
  
  excluded <- setdiff(colnames(soil_Z), c(id_cols, soil_vars))
  if (length(excluded) > 0) {
    cat("已排除的非数值列：", paste(excluded, collapse = ", "), "\n")
  }
  cat("纳入分析的土壤变量（", length(soil_vars), " 个）：",
      paste(soil_vars, collapse = ", "), "\n", sep = "")
  
  # ---------- 拼接样本键 ----------
  ext_scores_key <- res_scores %>%
    mutate(treatment_key = sub("_.*", "", as.character(sample)),
           rep_key       = sub(".*_", "", as.character(sample)))
  soil_Z_key <- soil_Z %>%
    mutate(treatment_key = sub("\\..*", "", as.character(sample)),
           rep_key       = sub(".*\\.", "", as.character(sample)))
  
  merged <- merge(
    ext_scores_key[, c("sample", "treatment", "PC1", "PC2",
                       "treatment_key", "rep_key")],
    soil_Z_key[, c("treatment_key", "rep_key", soil_vars)],
    by = c("treatment_key", "rep_key")
  )
  
  # ---------- 变量显示标签（有映射用映射，否则用原名） ----------
  label_map <- c(
    "AP"     = "AP",   "TN"    = "TN",  "TP"    = "TP",  "pH"    = "pH",
    "NO3_N"  = "NO3-N", "NH4_N" = "NH4-N", "MBC" = "MBC", "AK"    = "AK",
    "SOC"    = "SOC",  "DOC"   = "DOC", "SWC"   = "SWC", "EC"    = "EC"
  )
  soil_vars_labels <- ifelse(soil_vars %in% names(label_map),
                             label_map[soil_vars],
                             soil_vars)
  names(soil_vars_labels) <- soil_vars
  
  gradient_labels <- c("PC1" = "PC1 (Conservation)",
                       "PC2" = "PC2 (Collaboration)")
  
  res_S7 <- make_cor_heatmap(
    df         = merged,
    row_vars   = c("PC1", "PC2"),
    col_vars   = soil_vars,
    row_labels = gradient_labels,
    col_labels = soil_vars_labels,
    title      = "RES gradients vs Rootzone soil",
    out_pdf    = file.path(out_dir, "Fig_RES_soil_heatmap.pdf"),
    out_csv    = file.path(tab_dir, "TableS7_RES_soil_correlations_BH.csv")
  )
  print_table(res_S7$table[, c("Row_label", "Col_label", "r", "p", "p_adj", "sig")],
              "Table S7. RES 梯度 vs 根区土壤（Pearson + BH）")
} else {
  print_section("Table S7")
  cat("未找到土壤数据文件：", soil_file, "\n")
}
# ============================================================
# 8. PCA 主图
# ============================================================
perm_label <- sprintf("PERMANOVA: R\u00B2 = %.3f, p = %.3f",
                      round(res_permanova$R2[1], 3),
                      res_permanova$`Pr(>F)`[1])

arrow_scale <- 0.8 * min(
  (max(res_scores$PC1) - min(res_scores$PC1)) / max(abs(loadings$PC1)),
  (max(res_scores$PC2) - min(res_scores$PC2)) / max(abs(loadings$PC2))
)
loadings$PC1_arrow <- loadings$PC1 * arrow_scale
loadings$PC2_arrow <- loadings$PC2 * arrow_scale

p_res_pca <- ggplot(res_scores, aes(x = PC1, y = PC2)) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "grey70", linewidth = 0.2) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "grey70", linewidth = 0.2) +
  stat_ellipse(aes(fill = treatment, color = treatment),
               geom = "polygon", alpha = 0.15, linewidth = 0.25, level = 0.95) +
  geom_point(aes(fill = treatment), shape = 21, size = 2,
             color = "black", stroke = 0.3) +
  geom_segment(data = loadings,
               aes(x = 0, y = 0, xend = PC1_arrow, yend = PC2_arrow),
               arrow = arrow(length = unit(1.2, "mm")),
               color = "grey30", linewidth = 0.3) +
  geom_text(data = loadings,
            aes(x = PC1_arrow * 1.15, y = PC2_arrow * 1.15, label = trait),
            size = 6 / .pt, family = "sans", color = "black") +
  annotate("text",
           x = min(res_scores$PC1), y = max(res_scores$PC2),
           label = perm_label, hjust = 0, vjust = 1,
           size = 6 / .pt, family = "sans", color = "black") +
  scale_fill_manual(values = treat_colors) +
  scale_color_manual(values = treat_colors) +
  labs(x = paste0("PC1 (", round(pca_var[2, "PC1"] * 100, 1), "%)"),
       y = paste0("PC2 (", round(pca_var[2, "PC2"] * 100, 1), "%)"),
       title = "Root Economics Space") +
  coord_fixed(ratio = 1) +
  theme_bw(base_size = 6, base_family = "sans") +
  theme(
    text              = element_text(size = 6, family = "sans", color = "black", face = "plain"),
    axis.text         = element_text(size = 6, family = "sans", color = "black", face = "plain"),
    axis.title        = element_text(size = 6, family = "sans", color = "black", face = "plain"),
    plot.title        = element_text(size = 6, family = "sans", color = "black",
                                     face = "plain", hjust = 0.5),
    legend.position   = "right",
    legend.text       = element_text(size = 6, family = "sans", color = "black", face = "plain"),
    legend.title      = element_blank(),
    legend.key.size   = unit(3, "mm"),
    panel.grid        = element_blank(),
    panel.border      = element_rect(color = "black", fill = NA, linewidth = 0.3),
    axis.ticks        = element_line(color = "black", linewidth = 0.2),
    axis.ticks.length = unit(0.8, "mm"),
    plot.margin       = unit(c(2, 2, 2, 2), "mm")
  )
p_res_pca
ggsave(file.path(out_dir, "Fig_RES_PCA.pdf"),
       p_res_pca, width = 80, height = 70, units = "mm", dpi = 300,device = "pdf")

# 保存逐样本得分，供脚本 2 使用
write_csv(res_scores[, c("sample", "treatment", "PC1", "PC2", "PC3")],
          file.path(out_dir, "RES_sample_scores.csv"))

print_section("RES 分析完成")
cat("主图:", file.path(out_dir, "Fig_RES_PCA.pdf"), "\n")
cat("三线表:", tab_dir, "\n")

# ============================================================
# 9. RES 性状间 Pearson 相关矩阵（corrplot）
#    上三角 = 椭圆（填充随 r 变化）
#    下三角 = 数字 + 显著性星号（第二行，颜色随 r 变化）
# ============================================================
cor_vars <- c("RD", "RTD", "RS", "SRL", "RN")
mat_data <- pheno_res[, cor_vars]

# ---------- Pearson r + p 值 ----------
cor_mat <- cor(mat_data, use = "pairwise.complete.obs")
p_mat   <- cor.mtest(mat_data, conf.level = 0.95)$p

# ---------- 相关系数矩阵表（CSV + 终端） ----------
cor_out <- as.data.frame(round(cor_mat, 3))
cor_out$Trait <- rownames(cor_out)
cor_out <- cor_out[, c("Trait", cor_vars)]
write_csv(cor_out, file.path(tab_dir, "TableS8_RES_trait_correlation_matrix.csv"))
print_table(cor_out, "Table S8. RES 性状间 Pearson 相关矩阵")

# ---------- p 值矩阵表（CSV + 终端） ----------
p_out <- as.data.frame(round(p_mat, 4))
p_out$Trait <- rownames(p_out)
p_out <- p_out[, c("Trait", cor_vars)]
write_csv(p_out, file.path(tab_dir, "TableS9_RES_trait_correlation_pvalues.csv"))
print_table(p_out, "Table S9. RES 性状间相关 p 值矩阵")

# ---------- 显著性星号函数 ----------
sig_star <- function(p) {
  if (is.na(p)) return("")
  if (p < 0.001) return("***")
  if (p < 0.01)  return("**")
  if (p < 0.05)  return("*")
  return("")
}

# ---------- 配色（Spectral 11 色 → 200 级） ----------
my_col <- colorRampPalette(brewer.pal(11, "Spectral"))(200)

# ---------- 绘图 ----------
pdf(file.path(out_dir, "Fig_RES_trait_correlation_matrix.pdf"),
    width = 100 / 25.4, height = 100 / 25.4)

# ① 主体：corrplot.mixed，上三角椭圆 + 下三角数字，颜色均随 r 变化
corrplot.mixed(
  corr       = cor_mat,
  lower      = "number",
  upper      = "ellipse",
  lower.col  = my_col,
  upper.col  = my_col,
  tl.col     = "black",
  tl.cex     = 0.7,
  number.cex = 0.7,
  outline    = TRUE,
  cl.lim     = c(-1, 1)
)

# ② 叠加显著性星号（下三角：数字下面一行）
n <- ncol(cor_mat)
for (i in seq_len(n)) {
  for (j in seq_len(n)) {
    if (j < i) {                       # 仅下三角
      s <- sig_star(p_mat[i, j])
      if (nzchar(s)) {
        text(j, i + 0.3, s, cex = 0.7, col = "black")
      }
    }
  }
}

dev.off()

cat("\n相关矩阵图:", file.path(out_dir, "Fig_RES_trait_correlation_matrix.pdf"), "\n")
