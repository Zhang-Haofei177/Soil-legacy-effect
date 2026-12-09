# =============================================================================
# Section 3.3 根瘤性状独立分析
# 性状：根瘤数、根瘤鲜重、单瘤重、瘤/根质量比、单位根长根瘤数（共 5 个）
# 输出：三线表 + pearson/BH 校正热图 + 箱线图（附件）
# =============================================================================

rm(list = ls())

library(readr)
library(dplyr)
library(tidyr)
library(ggplot2)
library(agricolae)
library(patchwork)

setwd("E:/Github/Soil-legacy-effect-figures/")

treat_colors <- c("CK" = "#3162A0", "M" = "#3FBDA7", "NPK" = "#F08080")

out_dir <- "Fig5_TableS7_TableS8_TableS9_FigS10_FigS14/"
tab_dir <- file.path(out_dir, "Tables")
dir.create(tab_dir, showWarnings = FALSE, recursive = TRUE)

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
  
  p <- ggplot(result, aes(x = Col_label, y = Row_label, fill = r)) +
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
  
  if (!is.null(out_pdf)) ggsave(out_pdf, p, width = 100, height = 60, units = "mm", dpi = 300,device = "pdf")
  return(list(plot = p, table = result))
}

# ============================================================
# 1. 数据读取与根瘤性状计算（全部 5 个）
# ============================================================
pheno_raw <- read_csv("RawData/SoybeanProperties.csv", show_col_types = FALSE)

pheno <- pheno_raw %>%
  filter(group %in% c("CK", "M", "NPK")) %>%
  mutate(
    treatment = factor(group, levels = c("CK", "M", "NPK")),
    Nodule_FW  = `Fresh weight of nodules(g)`,
    Nodule_num = `Number of nodules`,
    Root_DW    = `Root dry weight(g)`,
    Root_L     = `Length(cm)`,
    
    # ---------- 5 个根瘤性状 ----------
    Nodule_number       = Nodule_num,                       # 根瘤数
    Nodule_fresh_weight = Nodule_FW,                        # 根瘤鲜重 g
    Nodule_single_mg    = Nodule_FW * 1000 / Nodule_num,    # 单瘤重 mg
    Nodule_to_root      = Nodule_FW / Root_DW,              # 瘤/根质量比 g/g
    Nodule_per_length   = Nodule_num / Root_L               # 单位根长根瘤数 n/cm
  )

nodule_traits <- c(
  "Nodule_number",
  "Nodule_fresh_weight",
  "Nodule_single_mg",
  "Nodule_to_root",
  "Nodule_per_length"
)
nodule_labels <- c(
  "Nodule_number"       = "Nodule number",
  "Nodule_fresh_weight" = "Nodule fresh weight (g)",
  "Nodule_single_mg"    = "Single nodule weight (mg)",
  "Nodule_to_root"      = "Nodule:root mass ratio (g/g)",
  "Nodule_per_length"   = "Nodule density (n/cm root)"
)

print_section("样本信息")
cat("样本数:", nrow(pheno), "\n")
print(table(pheno$treatment))

# ============================================================
# 2. 单变量 ANOVA + Tukey（Table N1）
# ============================================================
table_nodule_summary <- list()
for (v in nodule_traits) {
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
  table_nodule_summary[[v]] <- stats_df
}
nodule_long <- bind_rows(table_nodule_summary)
nodule_long$Trait_label <- nodule_labels[nodule_long$Trait]

nodule_long$cell <- sprintf("%.3f \u00B1 %.3f %s",
                            nodule_long$mean, nodule_long$se, nodule_long$letter)
table_N1 <- reshape(
  as.data.frame(nodule_long[, c("Trait_label", "treatment", "cell")]),
  idvar = "Trait_label", timevar = "treatment", direction = "wide"
)
colnames(table_N1) <- sub("^cell\\.", "", colnames(table_N1))
write_csv(table_N1, file.path(tab_dir, "Table_nodule_traits_summary.csv"))
print_table(table_N1, "Table 根瘤性状描述统计")

# ANOVA 表（Table N2）
table_N2 <- data.frame()
for (v in nodule_traits) {
  sub <- pheno[, c("treatment", v)]
  colnames(sub)[2] <- "Value"
  sub <- sub[complete.cases(sub), ]
  aov_m <- aov(Value ~ treatment, data = sub)
  aov_s <- summary(aov_m)[[1]]
  table_N2 <- rbind(table_N2, data.frame(
    Trait = nodule_labels[v],
    F = round(aov_s[["F value"]][1], 3),
    p = format(aov_s[["Pr(>F)"]][1], scientific = TRUE, digits = 3),
    df_between = aov_s[["Df"]][1],
    df_within  = aov_s[["Df"]][2],
    row.names = NULL
  ))
}
write_csv(table_N2, file.path(tab_dir, "Table nodule_traits_ANOVA.csv"))
print_table(table_N2, "Table N2. 根瘤性状 ANOVA")

# ============================================================
# 3. 与 RES 梯度得分相关（Table N3 + 热图）
# ============================================================
res_scores_path <- "Fig5_TableS7_TableS8_TableS9_FigS10_FigS14/RES_sample_scores.csv"
if (file.exists(res_scores_path)) {
  res_scores <- read_csv(res_scores_path, show_col_types = FALSE)
} else {
  # 兜底：重新计算
  library(vegan)
  pheno_res <- pheno %>% mutate(
    SRL = (Root_L / 100) / Root_DW,
    RTD = Root_DW / `RootVolume(cm3)`,
    RD  = `AvgDiam(mm)`,
    RN  = `Total Nitrogen(mg/g)`,
    RS  = Root_DW / `Aboveground dry weight(g)`
  )
  res_traits <- c("SRL", "RTD", "RD", "RN", "RS")
  pr <- pheno_res[, c("sample", "treatment", res_traits)]
  for (t in res_traits) pr[[t]] <- log10(pr[[t]])
  pr <- pr[complete.cases(pr), ]
  pca <- prcomp(pr[, res_traits], center = TRUE, scale. = TRUE)
  res_scores <- as.data.frame(pca$x)
  res_scores$sample    <- pr$sample
  res_scores$treatment <- pr$treatment
}

merged_nodule <- merge(
  pheno[, c("sample", "treatment", nodule_traits)],
  res_scores[, c("sample", "PC1", "PC2")],
  by = "sample"
)

gradient_labels <- c("PC1" = "PC1 (Conservation)",
                     "PC2" = "PC2 (Collaboration)")

res_N3 <- make_cor_heatmap(
  df         = merged_nodule,
  row_vars   = nodule_traits,
  col_vars   = c("PC1", "PC2"),
  row_labels = nodule_labels,
  col_labels = gradient_labels,
  title      = "Nodule traits vs RES gradients",
  out_pdf    = file.path(out_dir, "FigS10_nodule_RES_heatmap.pdf"),
  out_csv    = file.path(tab_dir, "FigS10_nodule_RES_correlations_BH.csv")
)
print_table(res_N3$table[, c("Row_label", "Col_label", "r", "p", "p_adj", "sig")],
            "Table N3. 根瘤性状 vs RES 梯度（pearson + BH）")

# ============================================================
# 4. 与 Rootzone 土壤因子相关（Table N4 + 热图）
#    自动纳入所有数值型土壤指标
# ============================================================
soil_file <- "RawData/SoilProperties/SoilProperties.csv"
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
  pheno_key <- pheno %>%
    mutate(treatment_key = sub("_.*", "", as.character(sample)),
           rep_key       = sub(".*_", "", as.character(sample)))
  soil_key <- soil_Z %>%
    mutate(treatment_key = sub("\\..*", "", as.character(sample)),
           rep_key       = sub(".*\\.", "", as.character(sample)))
  
  merged_soil <- merge(
    pheno_key[, c("sample", "treatment", nodule_traits, "treatment_key", "rep_key")],
    soil_key[, c("treatment_key", "rep_key", soil_vars)],
    by = c("treatment_key", "rep_key")
  )
  
  # ---------- 变量显示标签（有映射用映射，否则用原名） ----------
  label_map <- c(
    "NO3_N" = "NO3-N", "NH4_N" = "NH4-N",
    "AP" = "AP", "TN" = "TN", "TP" = "TP", "TK" = "TK",
    "AK" = "AK", "pH" = "pH",
    "MBC" = "MBC", "MBN" = "MBN", "TC" = "TC", "OM" = "OM",
    "APP" = "APP", "LAP" = "LAP", "NAG" = "NAG", "Urease" = "Urease",
    "BG" = "BG", "CBH" = "CBH", "BX" = "BX", "AKP" = "AKP", "EMF" = "EMF"
  )
  soil_vars_labels <- ifelse(soil_vars %in% names(label_map),
                             label_map[soil_vars],
                             soil_vars)
  names(soil_vars_labels) <- soil_vars
  
  res_N4 <- make_cor_heatmap(
    df         = merged_soil,
    row_vars   = nodule_traits,
    col_vars   = soil_vars,
    row_labels = nodule_labels,
    col_labels = soil_vars_labels,
    title      = "Nodule traits vs Rootzone soil",
    out_pdf    = file.path(out_dir, "FigS10_nodule_soil_heatmap.pdf"),
    out_csv    = file.path(tab_dir, "FigS10_nodule_soil_correlations_BH.csv")
  )
  print_table(res_N4$table[, c("Row_label", "Col_label", "r", "p", "p_adj", "sig")],
              "Table N4. 根瘤性状 vs 根区土壤（pearson + BH）")
} else {
  print_section("Table N4")
  cat("未找到土壤数据文件：", soil_file, "\n")
}
# ============================================================
# 5. 箱线图（附件图，5 个性状一行）
# ============================================================
get_letters <- function(data, var) {
  sub <- data[, c("treatment", var)]
  colnames(sub)[2] <- "Value"
  sub <- sub[complete.cases(sub), ]
  aov_m <- aov(Value ~ treatment, data = sub)
  tuk <- HSD.test(aov_m, "treatment", group = TRUE)$groups
  top <- sub %>% group_by(treatment) %>%
    summarise(ymax = max(Value), .groups = "drop")
  tuk$treatment <- rownames(tuk)
  tuk <- merge(tuk, top, by = "treatment")
  rng <- max(sub$Value) - min(sub$Value)
  tuk$ypos <- tuk$ymax + 0.08 * rng
  tuk
}

plot_one_nodule <- function(v) {
  sub <- pheno[, c("treatment", v)]
  colnames(sub)[2] <- "Value"
  sub <- sub[complete.cases(sub), ]
  letters_sub <- get_letters(pheno, v)
  
  ggplot(sub, aes(x = treatment, y = Value)) +
    geom_boxplot(aes(fill = treatment), width = 0.6,
                 outlier.shape = NA, linewidth = 0.2, color = "black") +
    geom_jitter(aes(fill = treatment), width = 0.15, size = 0.7,
                alpha = 0.55, shape = 21, color = "black", stroke = 0.1) +
    geom_text(data = letters_sub,
              aes(x = treatment, y = ypos, label = groups),
              size = 6 / .pt, family = "sans", color = "black") +
    scale_fill_manual(values = treat_colors) +
    labs(x = NULL, y = nodule_labels[v]) +
    theme_bw(base_size = 6, base_family = "sans") +
    theme(
      text = element_text(size = 6, family = "sans", color = "black", face = "plain"),
      axis.text = element_text(size = 6, family = "sans", color = "black", face = "plain"),
      axis.title = element_text(size = 6, family = "sans", color = "black", face = "plain"),
      legend.position = "none",
      panel.grid = element_blank(),
      panel.border = element_rect(color = "black", fill = NA, linewidth = 0.2),
      axis.ticks = element_line(color = "black", linewidth = 0.2),
      axis.ticks.length = unit(0.8, "mm"),
      plot.margin = unit(c(2, 2, 2, 2), "mm")
    )
}

nodule_plots <- lapply(nodule_traits, plot_one_nodule)
names(nodule_plots) <- nodule_traits

# ★ 5 个性状一行排列
p_nodule <- wrap_plots(nodule_plots, ncol = 5)
p_nodule
#ggsave(file.path(out_dir, "Fig_nodule_traits.pdf"),
#       p_nodule, width = 150, height = 60, units = "mm", dpi = 300,device = "pdf")

print_section("根瘤性状分析完成")
cat("性状数:", length(nodule_traits), "\n")
cat("附件图:", file.path(out_dir, "Fig_nodule_traits.pdf"), "\n")
cat("三线表:", tab_dir, "\n")

