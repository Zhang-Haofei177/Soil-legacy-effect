# =============================================================================
# Section 3.1 大豆表型全景：所有指标单变量 ANOVA + 箱线图
# 指标涵盖：生物量分配、根系形态、RES 指标、根瘤指标、根系磷
# 输出：一张总拼图（PDF）+ 三张 CSV（同时完整打印至终端）
# =============================================================================

rm(list = ls())

library(readr)
library(dplyr)
library(tidyr)
library(ggplot2)
library(agricolae)
library(patchwork)

setwd("E:/施肥类型的遗留效应")

treat_colors <- c("CK" = "#3162A0", "M" = "#3FBDA7", "NPK" = "#F08080")
out_dir <- "08_Figures/Section3_Strategy/Phenotype"
tab_dir <- file.path(out_dir, "Tables")
dir.create(tab_dir, showWarnings = FALSE, recursive = TRUE)

# ---------- 终端打印工具函数 ----------
print_section <- function(title) {
  cat("\n"); cat(strrep("=", 70), "\n"); cat(title, "\n"); cat(strrep("=", 70), "\n")
}
print_table <- function(df, title = NULL) {
  if (!is.null(title)) print_section(title)
  print(as.data.frame(df), row.names = FALSE)
  cat("\n")
}

# ============================================================
# 1. 数据读取与全部指标计算
# ============================================================
pheno_raw <- read_csv("00_RawData/大豆表型结果汇总.csv", show_col_types = FALSE)

pheno <- pheno_raw %>%
  filter(group %in% c("CK", "M", "NPK")) %>%
  mutate(
    treatment = factor(group, levels = c("CK", "M", "NPK"))
  )

# ---------- 原始变量提取 ----------
pheno <- pheno %>%
  mutate(
    Shoot_DW   = `Aboveground dry weight(g)`,
    Root_DW    = `Root dry weight(g)`,
    Plant_N    = `Total Nitrogen(mg/g)`,
    Plant_P    = `Total phosphorus(mg/g)`,
    Nodule_num = `Number of nodules`,
    Nodule_FW  = `Fresh weight of nodules(g)`,
    Root_L     = `Length(cm)`,
    Root_PA    = `ProjArea(cm2)`,
    Root_SA    = `SurfArea(cm2)`,
    Root_D     = `AvgDiam(mm)`,
    Root_V     = `RootVolume(cm3)`,
    LenPerVol  = `LenPerVol(cm/m3)`
  )

# ---------- 派生指标 ----------
pheno <- pheno %>%
  mutate(
    Total_DW       = Shoot_DW + Root_DW,
    Root_to_shoot  = Root_DW / Shoot_DW,
    Root_alloc     = Root_DW / Total_DW,
    
    Root_length_cm   = Root_L,
    Root_surface_cm2 = Root_SA,
    Root_volume_cm3  = Root_V,
    Root_diameter_mm = Root_D,
    Root_proj_area   = Root_PA,
    Specific_len_vol = LenPerVol,
    
    SRL = (Root_L / 100) / Root_DW,
    SRA = Root_SA / Root_DW,
    RTD = Root_DW / Root_V,
    RD  = Root_D,
    RN  = Plant_N,
    RS  = Root_DW / Shoot_DW,
    
    Nodule_number          = Nodule_num,
    Nodule_fresh_weight    = Nodule_FW,
    Nodule_single_mg       = Nodule_FW * 1000 / Nodule_num,
    Nodule_to_root         = Nodule_FW / Root_DW,
    Nodule_to_shoot        = Nodule_FW / Shoot_DW,
    Nodule_per_length      = Nodule_num / Root_L,
    Nodule_per_surface     = Nodule_num / Root_SA,
    Nodule_mass_per_length = Nodule_FW / Root_L,
    
    Plant_N_mg_g   = Plant_N,
    Plant_P_mg_g   = Plant_P,
    Plant_NP_ratio = Plant_N / Plant_P,
    Plant_N_total  = Plant_N * Shoot_DW / 1000,
    Plant_P_total  = Plant_P * Shoot_DW / 1000
  )

# ============================================================
# 2. 待分析指标（扁平命名向量，不再分组）
# ============================================================
trait_map <- c(
  # Biomass & allocation
  "Shoot_DW"      = "Shoot dry weight (g)",
  "Root_DW"       = "Root dry weight (g)",
  "Total_DW"      = "Total dry weight (g)",
  "Root_to_shoot" = "Root:shoot ratio (g/g)",
  
  # Root morphology
  "Root_length_cm"   = "Root length (cm)",
  "Root_surface_cm2" = "Root surface area (cm2)",
  "Root_volume_cm3"  = "Root volume (cm3)",
  "Root_diameter_mm" = "Root diameter (mm)",
  "Root_proj_area"   = "Root projected area (cm2)",
  "Specific_len_vol" = "Root length per volume (cm/m3)",
  
  # Root economics space
  "SRL" = "Specific root length (m/g)",
  "SRA" = "Specific root area (cm2/g)",
  "RTD" = "Root tissue density (g/cm3)",
  "RN"  = "Root nitrogen (mg/g)",
  
  # Nodulation（含加回的 Nodule_to_root，标签不凸显鲜/干重）
  "Nodule_number"       = "Nodule number",
  "Nodule_fresh_weight" = "Nodule fresh weight (g)",
  "Nodule_single_mg"    = "Single nodule weight (mg)",
  "Nodule_to_root"      = "Nodule:root mass ratio (g/g)",
  "Nodule_per_length"   = "Nodule density (n/cm root)",
  
  # Plant nutrients
  "Plant_P_mg_g" = "Root phosphorus (mg/g)"
)

trait_names <- names(trait_map)
cat("共", length(trait_names), "个指标\n")
print(trait_names)

# ============================================================
# 3. 单变量 ANOVA + Tukey 字母 + 描述统计
# ============================================================
get_letters <- function(data, var) {
  sub <- data[, c("treatment", var)]
  colnames(sub)[2] <- "Value"
  sub <- sub[complete.cases(sub), ]
  if (nrow(sub) < 6) return(NULL)
  aov_m <- tryCatch(aov(Value ~ treatment, data = sub), error = function(e) NULL)
  if (is.null(aov_m)) return(NULL)
  tuk <- tryCatch(HSD.test(aov_m, "treatment", group = TRUE)$groups,
                  error = function(e) NULL)
  if (is.null(tuk)) return(NULL)
  
  top <- aggregate(Value ~ treatment, data = sub, FUN = max)
  colnames(top)[2] <- "ymax"
  tuk$treatment <- rownames(tuk)
  tuk <- merge(tuk, top, by = "treatment")
  rng <- max(sub$Value, na.rm = TRUE) - min(sub$Value, na.rm = TRUE)
  tuk$ypos <- tuk$ymax + 0.08 * rng
  tuk
}

tukey_list   <- list()
anova_list   <- list()
summary_list <- list()

for (v in trait_names) {
  sub <- pheno[, c("treatment", v)]
  colnames(sub)[2] <- "Value"
  sub <- sub[complete.cases(sub), ]
  
  # ANOVA
  aov_m <- aov(Value ~ treatment, data = sub)
  aov_s <- summary(aov_m)[[1]]
  anova_list[[v]] <- data.frame(
    Trait      = trait_map[v],
    F          = round(aov_s[["F value"]][1], 3),
    p          = aov_s[["Pr(>F)"]][1],
    df_between = aov_s[["Df"]][1],
    df_within  = aov_s[["Df"]][2],
    row.names  = NULL
  )
  
  # Tukey 字母
  tuk <- get_letters(pheno, v)
  if (!is.null(tuk)) {
    tuk$Trait <- v
    tukey_list[[v]] <- tuk
  }
  
  # 描述统计
  stats_df <- sub %>%
    group_by(treatment) %>%
    summarise(mean = mean(Value, na.rm = TRUE),
              sd   = sd(Value, na.rm = TRUE),
              se   = sd / sqrt(n()),
              n    = n(),
              .groups = "drop")
  stats_df$Trait <- v
  summary_list[[v]] <- stats_df
}

tukey_all   <- bind_rows(tukey_list)
anova_all   <- bind_rows(anova_list)
summary_all <- bind_rows(summary_list)

# ============================================================
# 4. 三线表输出（写 CSV + 打印终端）
# ============================================================
# Table P1: 描述统计（mean ± SE + Tukey 字母，宽表）
summary_all$letter <- tukey_all$groups[match(
  paste(summary_all$Trait, summary_all$treatment),
  paste(tukey_all$Trait, tukey_all$treatment)
)]
summary_all$cell <- sprintf("%.3f \u00B1 %.3f %s",
                            summary_all$mean, summary_all$se,
                            ifelse(is.na(summary_all$letter), "", summary_all$letter))
summary_all$Trait_label <- trait_map[summary_all$Trait]

table_P1 <- reshape(
  as.data.frame(summary_all[, c("Trait_label", "treatment", "cell")]),
  idvar = "Trait_label", timevar = "treatment", direction = "wide"
)
colnames(table_P1) <- sub("^cell\\.", "", colnames(table_P1))
write_csv(table_P1, file.path(tab_dir, "TableP1_phenotype_summary.csv"))
print_table(table_P1, "Table P1. 表型描述统计（mean ± SE + Tukey 字母）")

# Table P2: ANOVA
anova_all$Trait_label <- anova_all$Trait
table_P2 <- anova_all[, c("Trait_label", "F", "p", "df_between", "df_within")]
write_csv(table_P2, file.path(tab_dir, "TableP2_phenotype_ANOVA.csv"))
print_table(table_P2, "Table P2. 单变量 ANOVA 汇总")

# Table P3: 每处理均值（长表）
table_P3 <- summary_all[, c("Trait_label", "treatment", "mean", "sd", "se", "n", "letter")]
write_csv(table_P3, file.path(tab_dir, "TableP3_phenotype_means_long.csv"))
print_table(table_P3, "Table P3. 各处理均值（长表，含 SD/SE/n/Tukey）")

# ============================================================
# 5. 逐个绘制箱线图
# ============================================================
plot_one_trait <- function(v) {
  sub <- pheno[, c("treatment", v)]
  colnames(sub)[2] <- "Value"
  sub <- sub[complete.cases(sub), ]
  
  letters_sub <- tukey_all[tukey_all$Trait == v, ]
  
  ggplot(sub, aes(x = treatment, y = Value)) +
    geom_boxplot(aes(fill = treatment), width = 0.6,
                 outlier.shape = NA, linewidth = 0.2, color = "black") +
    geom_jitter(aes(fill = treatment), width = 0.15, size = 0.7,
                alpha = 0.55, shape = 21, color = "black", stroke = 0.1) +
    geom_text(data = letters_sub,
              aes(x = treatment, y = ypos, label = groups),
              size = 6 / .pt, family = "sans", color = "black",
              inherit.aes = FALSE) +
    scale_fill_manual(values = treat_colors) +
    labs(x = NULL, y = trait_map[v]) +
    theme_bw(base_size = 6, base_family = "sans") +
    theme(
      text              = element_text(size = 6, family = "sans", color = "black", face = "plain"),
      axis.text         = element_text(size = 6, family = "sans", color = "black", face = "plain"),
      axis.title        = element_text(size = 6, family = "sans", color = "black", face = "plain"),
      legend.position   = "none",
      panel.grid        = element_blank(),
      panel.border      = element_rect(color = "black", fill = NA, linewidth = 0.2),
      axis.ticks        = element_line(color = "black", linewidth = 0.2),
      axis.ticks.length = unit(0.8, "mm"),
      plot.margin       = unit(c(2, 2, 2, 2), "mm")
    )
}

plot_list <- lapply(trait_names, plot_one_trait)
names(plot_list) <- trait_names

# ============================================================
# 6. 全部指标拼成一张大图（5 列）
# ============================================================
p_all <- wrap_plots(plot_list, ncol = 5) +
  plot_annotation(
    title = "Soybean phenotype across fertilization legacies",
    theme = theme(
      plot.title = element_text(size = 6, family = "sans",
                                color = "black", face = "plain", hjust = 0.5)
    )
  )

n_rows_all <- ceiling(length(plot_list) / 5)
p_all
ggsave(file.path(out_dir, "Fig_phenotype_all.pdf"),
       p_all, width = 180, height = 35 * n_rows_all + 10,
       units = "mm", dpi = 300,device = "pdf")

print_section("表型全景分析完成")
cat("总指标数:", length(trait_names), "\n")
cat("三线表:", tab_dir, "\n")
cat("拼图:", file.path(out_dir, "Fig_phenotype_all.pdf"), "\n")
# =============================================================================
# 6. RES 5 指标 + 根瘤 3 指标（共 8 个）雷达图，带显著性星号
#    RD / RTD / RS / SRL / RN
#    Nodule:root mass ratio / Single nodule weight / Nodule density
# =============================================================================
library(readr)
library(ggiraphExtra)
library(ggplot2)
library(dplyr)
library(patchwork)
# ---------- 6.0 防御性定义（若已在上文定义则跳过） ----------
if (!exists("treatment_levels")) treatment_levels <- c("CK", "M", "NPK")
if (!exists("trt_colors")) {
  trt_colors <- c("CK" = "#3162A0", "M" = "#3FBDA7", "NPK" = "#F08080")
}

# ---------- 6.1 读取表型数据并计算 8 个指标 ----------
pheno_raw_radar <- read_csv("00_RawData/大豆表型结果汇总.csv", show_col_types = FALSE)

pheno_radar <- pheno_raw_radar %>%
  filter(group %in% treatment_levels) %>%
  mutate(
    treatment  = factor(group, levels = treatment_levels),
    Root_DW    = `Root dry weight(g)`,
    Shoot_DW   = `Aboveground dry weight(g)`,
    Root_L     = `Length(cm)`,
    Root_V     = `RootVolume(cm3)`,
    Nodule_FW  = `Fresh weight of nodules(g)`,
    Nodule_num = `Number of nodules`,
    
    # RES 5 指标
    SRL = (Root_L / 100) / Root_DW,
    RTD = Root_DW / Root_V,
    RD  = `AvgDiam(mm)`,
    RN  = `Total Nitrogen(mg/g)`,
    RS  = Root_DW / Shoot_DW,
    
    # 根瘤 3 指标
    Nodule_to_root    = Nodule_FW / Root_DW,
    Nodule_single_mg  = Nodule_FW * 1000 / Nodule_num,
    Nodule_per_length = Nodule_num / Root_L
  )

radar_metrics <- c("RD", "RTD", "RS", "SRL", "RN",
                   "Nodule_to_root", "Nodule_single_mg", "Nodule_per_length")

radar_labels <- c(
  "RD"                = "Root diameter (mm)",
  "RTD"               = "Root tissue density (g/cm³)",
  "RS"                = "Root:shoot ratio (g/g)",
  "SRL"               = "Specific root length (m/g)",
  "RN"                = "Root nitrogen (mg/g)",
  "Nodule_to_root"    = "Nodule:root mass ratio (g/g)",
  "Nodule_single_mg"  = "Single nodule weight (mg)",
  "Nodule_per_length" = "Nodule density (n/cm root)"
)

# ---------- 6.2 各处理均值 ----------
radar_mean <- pheno_radar %>%
  group_by(treatment) %>%
  summarise(across(all_of(radar_metrics), ~ mean(.x, na.rm = TRUE)),
            .groups = "drop") %>%
  arrange(factor(treatment, levels = treatment_levels))

# ---------- 6.3 每个指标的处理间显著性检验 ----------
sig_p <- sapply(radar_metrics, function(v) {
  sub <- pheno_radar[, c("treatment", v)]
  colnames(sub)[2] <- "Value"
  sub <- sub[complete.cases(sub), ]
  if (nrow(sub) < 6 || length(unique(sub$treatment)) < 3) return(NA_real_)
  
  norm_p <- tryCatch(
    min(tapply(sub$Value, sub$treatment, function(x) shapiro.test(x)$p.value)),
    error = function(e) NA_real_)
  
  if (!is.na(norm_p) && norm_p > 0.05) {
    tryCatch(summary(aov(Value ~ treatment, data = sub))[[1]]$`Pr(>F)`[1],
             error = function(e) NA_real_)
  } else {
    tryCatch(kruskal.test(Value ~ treatment, data = sub)$p.value,
             error = function(e) NA_real_)
  }
})

# BH 校正
sig_p_adj <- p.adjust(sig_p, method = "BH")
sig_flag  <- !is.na(sig_p_adj) & sig_p_adj < 0.05

# ---------- 6.4 归一化到 [0, 1]（每个指标除以该指标 3 处理最大均值） ----------
val_mat <- as.matrix(radar_mean[, radar_metrics])
scaled_mat <- apply(val_mat, 2, function(x) {
  mx <- max(x, na.rm = TRUE)
  if (mx == 0) return(rep(0, length(x)))
  x / mx
})
scaled_df <- as.data.frame(scaled_mat)
scaled_df$treatment <- radar_mean$treatment

# ---------- 6.5 列名改为缩写；显著指标追加 " *" ----------
new_labels <- unname(radar_labels[radar_metrics])
star <- ifelse(is.na(sig_p_adj), "",
               ifelse(sig_p_adj < 0.001, " ***",
                      ifelse(sig_p_adj < 0.01,  " **",
                             ifelse(sig_p_adj < 0.05,  " *", ""))))
new_labels <- paste0(new_labels, star)
colnames(scaled_df)[seq_along(radar_metrics)] <- new_labels

# ---------- 6.6 绘图（沿用子网络雷达图样式） ----------
p_radar_res_nod <- ggRadar(
  data = scaled_df,
  aes(color = treatment, fill = treatment),
  rescale = FALSE,
  legend.position = "bottom",
  size = 0.1,
  alpha = 0.3
) +
  scale_fill_manual(values = trt_colors, breaks = treatment_levels) +
  scale_color_manual(values = trt_colors, breaks = treatment_levels) +
  scale_y_continuous(limits = c(0, 1), breaks = c(0.25, 0.5, 0.75, 1),
                     expand = c(0, 0)) +
  labs(title = "RES + Nodulation traits") +
  theme_bw(base_size = 6, base_family = "sans") +
  theme(
    panel.background = element_blank(),
    panel.border     = element_rect(linewidth = 0.1, color = "black", fill = NA),
    panel.grid.major = element_line(linewidth = 0.1, color = "grey75"),
    panel.grid.minor = element_blank(),
    axis.text        = element_text(size = 6, family = "sans", color = "grey30"),
    axis.text.y      = element_blank(),
    axis.title       = element_blank(),
    axis.ticks       = element_blank(),
    plot.title       = element_text(size = 6, family = "sans", hjust = 0.5,
                                    margin = margin(b = 2)),
    legend.position  = "bottom",
    legend.title     = element_blank(),
    legend.text      = element_text(size = 6, family = "sans"),
    legend.key.size  = unit(7, "pt"),
    text             = element_text(size = 6, family = "sans")
  )
p_radar_res_nod
# ---------- 6.7 输出 PDF / PNG ----------
out_dir_radar <- "08_Figures/Section3_Strategy/Phenotype/"

ggsave(file.path(out_dir_radar, "Radar_RES_Nodule_8traits.pdf"),
       plot = p_radar_res_nod, device = cairo_pdf,
       width = 80, height = 80, units = "mm")
ggsave(file.path(out_dir_radar, "Radar_RES_Nodule_8traits.png"),
       plot = p_radar_res_nod,
       width = 80, height = 80, units = "mm", dpi = 300, bg = "white")

print(p_radar_res_nod)

# ---------- 6.8 附带输出显著性表（CSV + 终端） ----------
sig_table <- data.frame(
  Trait    = unname(radar_labels[radar_metrics]),
  P_value  = round(sig_p, 4),
  P_adj_BH = round(sig_p_adj, 4),
  Sig      = ifelse(is.na(sig_p_adj), "",
                    ifelse(sig_p_adj < 0.001, "***",
                           ifelse(sig_p_adj < 0.01,  "**",
                                  ifelse(sig_p_adj < 0.05,  "*", "ns")))),
  row.names = NULL
)
write.csv(sig_table,
          file.path(out_dir_radar, "Radar_RES_Nodule_8traits_significance.csv"),
          row.names = FALSE)
cat("\n===== 8 指标处理间显著性检验 =====\n")
print(sig_table, row.names = FALSE)

cat("\nRES + 根瘤 8 指标雷达图输出完成：\n",
    "  - Radar_RES_Nodule_8traits.pdf\n",
    "  - Radar_RES_Nodule_8traits.png\n",
    "  - Radar_RES_Nodule_8traits_significance.csv\n")
sig_table
