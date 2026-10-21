## ============================================================
## Long-term fertilization legacy effects
## Soil response effect sizes + Rhizobia/AMF RDA
## ============================================================

setwd("E:/施肥类型的遗留效应")

## ------------------------------------------------------------
## 1. Packages
## ------------------------------------------------------------
pkgs <- c(
  "tidyverse", "vegan", "broom", "emmeans",
  "patchwork", "scales", "ggrepel"
)

need <- pkgs[!pkgs %in% rownames(installed.packages())]
if (length(need) > 0) {
  install.packages(need, repos = "https://cloud.r-project.org")
}

suppressPackageStartupMessages({
  library(tidyverse)
  library(vegan)
  library(broom)
  library(emmeans)
  library(patchwork)
  library(scales)
  library(ggrepel)
})

## ------------------------------------------------------------
## 2. Paths and plotting settings
## ------------------------------------------------------------
asv_files <- list(
  Bacteria  = "00_RawData/ASV_tables/Bacteria_ASV.csv",
  AMF       = "00_RawData/ASV_tables/AMF_ASV.csv",
  Rhizobia  = "00_RawData/ASV_tables/Rhizobia_ASV.csv"
)

metadata_file <- "00_RawData/Metadata/group.csv"
soil_file <- "00_RawData/SoilProperties/土壤性质.csv"
output_dir <- "08_Figures/Fig_1_soil_legacy"
rda_dir <- file.path(output_dir, "RDA")

dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(rda_dir, recursive = TRUE, showWarnings = FALSE)

base_font_family <- "sans"
base_font_size_pt <- 6
line_width_mm <- 0.1 / 2.83465

trt_levels <- c("CK", "M", "NPK")
trt_colors <- c(
  CK  = "#3162A0",
  M   = "#3FBDA7",
  NPK = "#F08080"
)

soil_vars <- c(
  "TN", "NH4_N", "NO3_N", "MBN", "TC", "OM", "MBC",
  "TP", "AP", "TK", "AK", "pH", "APP", "LAP", "NAG",
  "Urease", "BG", "CBH", "BX", "AKP"
)

## RDA 中的候选变量数量
## 每个生态位通常只有 15 个样品，不建议把 20 个变量全部放入 RDA
rda_candidate_n <- 6
rda_max_env_n <- 3
vif_threshold <- 5
n_perm <- 999

## ------------------------------------------------------------
## 3. Utility functions
## ------------------------------------------------------------
read_utf8_csv <- function(path, row.names = NULL) {
  if (!file.exists(path)) {
    stop("File does not exist: ", path)
  }
  
  read.csv(
    path,
    header = TRUE,
    row.names = row.names,
    check.names = FALSE,
    stringsAsFactors = FALSE,
    fileEncoding = "UTF-8-BOM"
  )
}

z_score <- function(x) {
  as.numeric(scale(x))
}

omega_squared <- function(y, treatment) {
  ok <- complete.cases(y, treatment)
  y <- y[ok]
  treatment <- droplevels(factor(treatment[ok], levels = trt_levels))
  
  if (length(unique(treatment)) < 2) {
    return(NA_real_)
  }
  
  fit <- lm(y ~ treatment)
  tab <- anova(fit)
  
  ss_between <- tab$`Sum Sq`[1]
  df_between <- tab$Df[1]
  ss_error <- tab$`Sum Sq`[2]
  ms_error <- tab$`Mean Sq`[2]
  ss_total <- ss_between + ss_error
  
  value <- (ss_between - df_between * ms_error) /
    (ss_total + ms_error)
  
  max(0, as.numeric(value))
}

base_theme <- theme_classic(
  base_family = base_font_family,
  base_size = base_font_size_pt
) +
  theme(
    plot.title = element_text(
      size = base_font_size_pt,
      face = "bold"
    ),
    axis.title = element_text(size = base_font_size_pt),
    axis.text = element_text(
      size = base_font_size_pt,
      colour = "black"
    ),
    legend.title = element_text(size = base_font_size_pt),
    legend.text = element_text(size = base_font_size_pt),
    strip.text = element_text(
      size = base_font_size_pt,
      face = "bold"
    ),
    panel.border = element_rect(
      colour = "black",
      fill = NA,
      linewidth = line_width_mm
    ),
    legend.key.size = unit(3, "mm")
  )

save_pdf <- function(plot, filename, width, height) {
  ggsave(
    filename = file.path(output_dir, filename),
    plot = plot,
    width = width,
    height = height,
    units = "mm",
    dpi = 600,
    device = cairo_pdf
  )
}

## ------------------------------------------------------------
## 4. Read metadata and retain Original samples only
## ------------------------------------------------------------
## group.csv 的行名就是样品编号，例如 CK.Z.1、NPK.O.1。
## 本研究所有分析均限定为 Original 田间土壤。

meta_raw <- read_utf8_csv(metadata_file, row.names = 1)
soil_raw <- read_utf8_csv(soil_file, row.names = 1)

## 检查 metadata 必需列
metadata_required <- c("Niche", "treatment", "group")
metadata_missing <- setdiff(metadata_required, names(meta_raw))
if (length(metadata_missing) > 0) {
  stop(
    "Metadata 缺少以下列：",
    paste(metadata_missing, collapse = ", ")
  )
}

meta_all <- meta_raw %>%
  rownames_to_column("SampleID") %>%
  transmute(
    SampleID = as.character(SampleID),
    Niche = as.character(Niche),
    Treatment = factor(
      as.character(treatment),
      levels = trt_levels
    ),
    group = as.character(group)
  )

if (anyNA(meta_all$Treatment)) {
  stop("Metadata 中存在不是 CK、M 或 NPK 的 treatment 值。")
}

if (!"Original" %in% unique(meta_all$Niche)) {
  stop(
    "Metadata 的 Niche 列中没有找到 Original。当前 Niche 值为：",
    paste(sort(unique(meta_all$Niche)), collapse = ", ")
  )
}

## 关键筛选：从这里开始，所有分析只使用 Original
meta <- meta_all %>%
  filter(Niche == "Original") %>%
  mutate(
    Treatment = droplevels(Treatment),
    Niche = factor(Niche, levels = "Original")
  )

if (nrow(meta) == 0) {
  stop("筛选 Original 后没有剩余样品。")
}

if (n_distinct(meta$Treatment) != 3) {
  stop(
    "Original 样本没有同时包含 CK、M 和 NPK。当前处理为：",
    paste(
      unique(as.character(meta$Treatment)),
      collapse = ", "
    )
  )
}

message("Original 样本数：", nrow(meta))
print(table(meta$Treatment))

## 土壤表中已经包含 Treatment、Niche 和 group，
## 因此这里不再 inner_join metadata，避免产生 .x/.y 重复列名。
soil_required <- c("Treatment", "Niche", "group", soil_vars)
soil_missing <- setdiff(soil_required, names(soil_raw))
if (length(soil_missing) > 0) {
  stop(
    "土壤表缺少以下列：",
    paste(soil_missing, collapse = ", ")
  )
}

soil <- soil_raw %>%
  rownames_to_column("SampleID") %>%
  mutate(SampleID = as.character(SampleID)) %>%
  filter(SampleID %in% meta$SampleID) %>%
  select(
    SampleID,
    group,
    Treatment,
    Niche,
    all_of(soil_vars)
  ) %>%
  mutate(
    Treatment = factor(
      as.character(Treatment),
      levels = trt_levels
    ),
    Niche = as.character(Niche),
    group = as.character(group),
    across(all_of(soil_vars), as.numeric)
  )

if (nrow(soil) != nrow(meta)) {
  stop(
    "土壤表与 Original metadata 匹配后的样品数不一致：",
    nrow(soil), " vs ", nrow(meta)
  )
}

if (!all(soil$SampleID %in% meta$SampleID)) {
  stop("soil 与 Original metadata 之间存在无法匹配的样品编号。")
}

if (!all(soil$Niche == "Original")) {
  stop("筛选后的土壤数据中仍存在非 Original 样品。")
}

if (anyNA(soil$Treatment)) {
  stop("土壤表的 Treatment 列中存在不是 CK、M 或 NPK 的值。")
}

message("用于土壤分析的样品数：", nrow(soil))
print(table(soil$Treatment))

## ------------------------------------------------------------
## 5. Soil ANOVA, omega squared and treatment means
## ------------------------------------------------------------
anova_results <- map_dfr(soil_vars, function(v) {
  dat <- soil %>%
    select(SampleID, Treatment, all_of(v)) %>%
    drop_na()
  
  if (nrow(dat) == 0) {
    return(tibble(
      Variable = v,
      n = 0,
      F_value = NA_real_,
      df_between = NA_real_,
      df_within = NA_real_,
      p_value = NA_real_,
      omega_squared = NA_real_
    ))
  }
  
  y <- dat[[v]]
  trt <- droplevels(dat$Treatment)
  
  if (length(unique(trt)) < 2) {
    return(tibble(
      Variable = v,
      n = nrow(dat),
      F_value = NA_real_,
      df_between = NA_real_,
      df_within = NA_real_,
      p_value = NA_real_,
      omega_squared = NA_real_
    ))
  }
  
  fit <- lm(y ~ trt)
  tab <- anova(fit)
  
  tibble(
    Variable = v,
    n = nrow(dat),
    F_value = tab$`F value`[1],
    df_between = tab$Df[1],
    df_within = tab$Df[2],
    p_value = tab$`Pr(>F)`[1],
    omega_squared = omega_squared(y, trt)
  )
}) %>%
  mutate(p_FDR = p.adjust(p_value, method = "BH")) %>%
  arrange(desc(omega_squared))

print(anova_results)


write.csv(
  anova_results,
  file.path(output_dir, "Soil_ANOVA_omega_squared.csv"),
  row.names = FALSE,
  fileEncoding = "UTF-8"
)

means_results <- soil %>%
  select(Treatment, all_of(soil_vars)) %>%
  pivot_longer(
    cols = all_of(soil_vars),
    names_to = "Variable",
    values_to = "Value"
  ) %>%
  group_by(Variable, Treatment) %>%
  summarise(
    n = sum(!is.na(Value)),
    mean = mean(Value, na.rm = TRUE),
    sd = sd(Value, na.rm = TRUE),
    SE = sd / sqrt(n),
    lower_CI = mean - qt(0.975, df = pmax(n - 1, 1)) * SE,
    upper_CI = mean + qt(0.975, df = pmax(n - 1, 1)) * SE,
    .groups = "drop"
  )

write.csv(
  means_results,
  file.path(output_dir, "Soil_treatment_means_CI.csv"),
  row.names = FALSE,
  fileEncoding = "UTF-8"
)

## ------------------------------------------------------------
## 6. Planned contrasts for all three treatments
## ------------------------------------------------------------
## 每个处理分别与另外两个处理均值比较：
## CK  - (M + NPK) / 2
## M   - (CK + NPK) / 2
## NPK - (CK + M) / 2
contrast_defs <- list(
  CK_vs_other_mean = c(1, -0.5, -0.5),
  M_vs_other_mean = c(-0.5, 1, -0.5),
  NPK_vs_other_mean = c(-0.5, -0.5, 1)
)

contrast_results <- map_dfr(soil_vars, function(v) {
  dat <- soil %>%
    select(Treatment, all_of(v)) %>%
    drop_na()
  names(dat)[2] <- "Response"
  dat$Response_z <- z_score(dat$Response)
  
  fit <- lm(Response_z ~ Treatment, data = dat)
  emm <- emmeans(fit, ~ Treatment)
  
  map_dfr(names(contrast_defs), function(nm) {
    x <- contrast(
      emm,
      method = setNames(list(contrast_defs[[nm]]), nm),
      adjust = "none"
    ) %>%
      as.data.frame()
    
    tibble(
      Variable = v,
      Contrast = nm,
      estimate_z = x$estimate,
      SE = x$SE,
      df = x$df,
      lower_CI = x$lower.CL,
      upper_CI = x$upper.CL,
      p_value = x$p.value
    )
  })
}) %>%
  group_by(Contrast) %>%
  mutate(
    p_FDR = p.adjust(p_value, method = "BH"),
    abs_effect = abs(estimate_z)
  ) %>%
  ungroup() %>%
  left_join(anova_results %>% select(Variable, omega_squared), by = "Variable")

write.csv(
  contrast_results,
  file.path(output_dir, "Soil_planned_contrasts_all_treatments.csv"),
  row.names = FALSE,
  fileEncoding = "UTF-8"
)

## 三种对比分别按绝对标准化效应量排序
contrast_ranked <- contrast_results %>%
  group_by(Contrast) %>%
  arrange(desc(abs_effect), .by_group = TRUE) %>%
  mutate(Rank = row_number()) %>%
  ungroup()

write.csv(
  contrast_ranked,
  file.path(output_dir, "Soil_planned_contrasts_ranked.csv"),
  row.names = FALSE,
  fileEncoding = "UTF-8"
)

## ------------------------------------------------------------
## 7. Main figure: overall effect-size plot
## ------------------------------------------------------------
omega_plot_dat <- anova_results %>%
  mutate(Variable = fct_reorder(Variable, omega_squared))

p_omega <- ggplot(omega_plot_dat,
                  aes(x = omega_squared, y = Variable)) +
  geom_col(fill = "#2F5E98", width = 0.65) +
  geom_text(
    aes(label = sprintf("%.2f", omega_squared)),
    hjust = -0.15,
    size = 1.8,
    family = base_font_family
  ) +
  scale_x_continuous(expand = expansion(mult = c(0, 0.12))) +
  labs(
    x = expression(omega^2),
    y = NULL,
    title = "Overall treatment effect on soil variables"
  ) +
  base_theme
p_omega
save_pdf(p_omega, "Fig_1a_soil_overall_effect_omega_squared.pdf", 60, 90)

## ------------------------------------------------------------
## 8. Main figure: planned-contrast heatmap
## ------------------------------------------------------------
heat_dat <- contrast_results %>%
  select(Variable, Contrast, estimate_z) %>%
  pivot_wider(names_from = Contrast, values_from = estimate_z) %>%
  left_join(anova_results %>% select(Variable, omega_squared), by = "Variable") %>%
  arrange(desc(omega_squared))

heat_long <- heat_dat %>%
  select(-omega_squared) %>%
  pivot_longer(-Variable, names_to = "Contrast", values_to = "estimate_z")

p_heat <- ggplot(heat_long, aes(Contrast, Variable, fill = estimate_z)) +
  geom_tile(colour = "white", linewidth = 0.1) +
  scale_fill_gradient2(
    low = "#3162A0", mid = "white", high = "#F08080",
    midpoint = 0, name = "Standardized\ncontrast"
  ) +
  scale_x_discrete(
    labels = c(
      CK_vs_other_mean = "CK vs\nothers",
      M_vs_other_mean = "M vs\nothers",
      NPK_vs_other_mean = "NPK vs\nothers"
    )
  ) +
  labs(x = NULL, y = NULL) +
  base_theme +
  theme(axis.text.x = element_text(angle = 0, hjust = 0.5))
p_heat
save_pdf(p_heat, "Fig_1b_soil_planned_contrasts_heatmap.pdf", 45, 90)

## ------------------------------------------------------------
## 9. Treatment means of the eight strongest variables
## ------------------------------------------------------------
top8 <- anova_results %>%
  slice_head(n = 8) %>%
  pull(Variable)

mean_plot_dat <- means_results %>%
  filter(Variable %in% top8) %>%
  mutate(Variable = factor(Variable, levels = rev(top8)))

p_means <- ggplot(mean_plot_dat,
                  aes(Treatment, mean, colour = Treatment)) +
  geom_point(size = 1.3) +
  geom_errorbar(
    aes(ymin = lower_CI, ymax = upper_CI),
    width = 0.08,
    linewidth = line_width_mm
  ) +
  facet_wrap(~ Variable, scales = "free_y", ncol = 4) +
  scale_colour_manual(values = trt_colors, drop = FALSE) +
  labs(x = NULL, y = "Mean with 95% CI", colour = NULL) +
  base_theme +
  theme(legend.position = "top")
p_means
save_pdf(p_means, "Fig_1c_top_soil_variables_by_treatment.pdf", 130, 90)

## ------------------------------------------------------------
## 10. PCA for supplementary material
## ------------------------------------------------------------
pca_dat <- soil %>%
  select(SampleID, Treatment, all_of(soil_vars)) %>%
  drop_na()

pca_fit <- prcomp(pca_dat[, soil_vars], center = TRUE, scale. = TRUE)
pca_var <- 100 * pca_fit$sdev^2 / sum(pca_fit$sdev^2)

pca_scores <- as.data.frame(pca_fit$x[, 1:2]) %>%
  rownames_to_column("SampleID") %>%
  left_join(pca_dat %>% select(SampleID, Treatment), by = "SampleID")

pca_loadings <- as.data.frame(pca_fit$rotation[, 1:2]) %>%
  rownames_to_column("Variable")

arrow_scale <- min(
  diff(range(pca_scores$PC1)) / diff(range(pca_loadings$PC1)),
  diff(range(pca_scores$PC2)) / diff(range(pca_loadings$PC2))
) * 0.65

pca_loadings <- pca_loadings %>%
  mutate(
    PC1_plot = PC1 * arrow_scale,
    PC2_plot = PC2 * arrow_scale
  )

p_pca <- ggplot(pca_scores, aes(PC1, PC2, colour = Treatment)) +
  stat_ellipse(
    linewidth = line_width_mm,
    linetype = 2,
    show.legend = FALSE
  ) +
  geom_point(size = 1.5) +
  geom_segment(
    data = pca_loadings,
    aes(x = 0, y = 0, xend = PC1_plot, yend = PC2_plot),
    inherit.aes = FALSE,
    colour = "grey25",
    linewidth = line_width_mm,
    arrow = arrow(length = unit(1, "mm"))
  ) +
  geom_text_repel(
    data = pca_loadings,
    aes(PC1_plot, PC2_plot, label = Variable),
    inherit.aes = FALSE,
    size = 1.5,
    family = base_font_family,
    colour = "grey15",
    box.padding = 0.15,
    point.padding = 0.05,
    max.overlaps = Inf
  ) +
  scale_colour_manual(values = trt_colors, drop = FALSE) +
  labs(
    x = sprintf("PC1 (%.2f%%)", pca_var[1]),
    y = sprintf("PC2 (%.2f%%)", pca_var[2]),
    colour = NULL
  ) +
  base_theme +
  theme(legend.position = "top")
p_pca
save_pdf(p_pca, "Fig_S1_soil_PCA.pdf", 95, 80)

write.csv(
  pca_loadings,
  file.path(output_dir, "Soil_PCA_loadings.csv"),
  row.names = FALSE,
  fileEncoding = "UTF-8"
)

write.csv(
  data.frame(
    Axis = paste0("PC", seq_along(pca_var)),
    variance_percent = pca_var,
    cumulative_percent = cumsum(pca_var)
  ),
  file.path(output_dir, "Soil_PCA_variance_explained.csv"),
  row.names = FALSE,
  fileEncoding = "UTF-8"
)

## ------------------------------------------------------------
## 11. Prepare ASV community matrices
## ------------------------------------------------------------

## 统一ASV矩阵格式：
## 行 = 样品，列 = ASV，行名 = SampleID
##
## 函数同时兼容以下常见格式：
## 1. 第一列为SampleID，后面各列为ASV；
## 2. 第一行为ASV，第一列为SampleID；
## 3. 第一列为ASV，后面各列为样品。
prepare_comm <- function(path, sample_ids) {
  if (!file.exists(path)) {
    stop("ASV文件不存在：", path)
  }
  
  raw <- read_utf8_csv(path, row.names = NULL)
  
  if (nrow(raw) == 0 || ncol(raw) < 2) {
    stop("ASV文件为空，或列数不足：", path)
  }
  
  raw <- raw %>%
    mutate(across(everything(), as.character))
  
  ## 默认第一列为样品或ASV名称
  id_col <- as.character(raw[[1]])
  sample_ids <- as.character(sample_ids)
  
  ## 情形1：第一列直接包含样品编号
  n_sample_rows <- sum(id_col %in% sample_ids)
  n_sample_cols <- sum(names(raw)[-1] %in% sample_ids)
  
  if (n_sample_rows > n_sample_cols && n_sample_rows > 0) {
    comm <- raw %>%
      filter(.data[[1]] %in% sample_ids) %>%
      select(-1)
    
    rownames(comm) <- raw[[1]][raw[[1]] %in% sample_ids]
  } else if (n_sample_cols > 0) {
    ## 情形2：第一列为ASV名称，列名为样品编号
    comm <- raw %>%
      select(all_of(sample_ids[sample_ids %in% names(raw)])) %>%
      t() %>%
      as.data.frame(check.names = FALSE)
    
    rownames(comm) <- colnames(raw)[
      colnames(raw) %in% sample_ids
    ]
  } else {
    ## 如果文件中的样品编号没有完全匹配，尝试判断方向
    ## 数值列比例较高的一侧通常是计数矩阵主体
    numeric_part <- raw %>%
      select(-1) %>%
      mutate(across(everything(), ~ suppressWarnings(as.numeric(.x))))
    
    numeric_fraction <- mean(!is.na(as.matrix(numeric_part)))
    
    if (numeric_fraction < 0.5) {
      stop(
        "无法识别ASV矩阵方向，也没有找到匹配的样品编号：",
        path
      )
    }
    
    ## 默认按“行 = 样品”处理，并仅保留匹配的样品
    keep <- id_col %in% sample_ids
    
    if (!any(keep)) {
      stop(
        "ASV文件中没有找到metadata中的样品编号：",
        path
      )
    }
    
    comm <- raw[keep, -1, drop = FALSE]
    rownames(comm) <- id_col[keep]
  }
  
  ## 所有ASV列转为数值
  comm <- comm %>%
    mutate(across(everything(), ~ suppressWarnings(as.numeric(.x))))
  
  comm <- as.data.frame(comm, check.names = FALSE)
  
  ## 删除全为NA的列
  keep_non_na <- vapply(
    comm,
    function(x) any(!is.na(x)),
    logical(1)
  )
  comm <- comm[, keep_non_na, drop = FALSE]
  
  ## NA按0处理；群落丰度矩阵不允许出现NA
  comm[is.na(comm)] <- 0
  
  ## 丰度不应为负值
  if (any(as.matrix(comm) < 0)) {
    stop("ASV矩阵中存在负值：", path)
  }
  
  ## 合并重复的ASV列名，避免后续模型出现重复列名
  if (anyDuplicated(colnames(comm)) > 0) {
    comm <- as.data.frame(
      rowsum(
        as.matrix(comm),
        group = colnames(comm),
        reorder = FALSE
      ),
      check.names = FALSE
    )
  }
  
  ## 确保样品顺序与metadata一致
  sample_order <- sample_ids[sample_ids %in% rownames(comm)]
  comm <- comm[sample_order, , drop = FALSE]
  
  if (nrow(comm) == 0) {
    stop("ASV矩阵与metadata没有匹配到任何样品：", path)
  }
  
  ## 删除总丰度为0的ASV
  keep_asv <- colSums(comm) > 0
  comm <- comm[, keep_asv, drop = FALSE]
  
  if (ncol(comm) == 0) {
    stop("ASV矩阵中没有总丰度大于0的ASV：", path)
  }
  
  comm
}


## 读取三个群落的ASV表
## prepare_comm会将矩阵统一为：行 = 样品，列 = ASV
asv_tables <- map(
  asv_files,
  ~ prepare_comm(.x, meta$SampleID)
)

## 检查ASV矩阵与Original metadata的匹配情况
for (community_name in names(asv_tables)) {
  matched_n <- sum(
    meta$SampleID %in% rownames(asv_tables[[community_name]])
  )
  
  message(
    community_name,
    "匹配到的Original样品数：",
    matched_n,
    "/",
    nrow(meta)
  )
}
## ------------------------------------------------------------
## 12. RDA helper functions
## Soil environmental variables only
## ------------------------------------------------------------

## 最终要求所有环境变量VIF严格小于10
rda_vif_threshold <- 10

## 成对相关性预筛选阈值
## 当两个变量的|r| >= 0.90时，删除整体相关性更高的变量
rda_cor_threshold <- 0.90


## ------------------------------------------------------------
## 12.1 Calculate VIF using linear models
## ------------------------------------------------------------

## 对每个环境变量，使用其他所有环境变量进行线性回归：
##
## VIF = 1 / (1 - R2)
##
## 注意：
## 当环境变量数量接近或超过样品数时，回归模型可能饱和，
## 此时R2接近1，VIF会变成Inf。
calculate_vif_lm <- function(env) {
  env <- as.data.frame(env)
  
  if (ncol(env) == 0) {
    return(numeric(0))
  }
  
  if (ncol(env) == 1) {
    vif_value <- 1
    names(vif_value) <- colnames(env)
    
    return(vif_value)
  }
  
  vif_values <- vapply(
    X = colnames(env),
    FUN = function(target_var) {
      other_vars <- setdiff(
        colnames(env),
        target_var
      )
      
      vif_formula <- reformulate(
        termlabels = other_vars,
        response = target_var
      )
      
      vif_fit <- lm(
        formula = vif_formula,
        data = env
      )
      
      r_squared <- summary(vif_fit)$r.squared
      
      ## 完全共线、近似完全共线或模型饱和时记为Inf
      if (
        !is.finite(r_squared) ||
        r_squared >= 1 - sqrt(.Machine$double.eps)
      ) {
        return(Inf)
      }
      
      1 / (1 - r_squared)
    },
    FUN.VALUE = numeric(1)
  )
  
  vif_values
}


## ------------------------------------------------------------
## 12.2 Correlation prefilter and iterative VIF selection
## ------------------------------------------------------------

## 两阶段筛选：
##
## 第一阶段：
##   删除高度相关的变量，并解决变量数相对于样品数过多的问题。
##
## 第二阶段：
##   逐步删除VIF最高的变量，直到所有变量VIF < 10。
select_vif <- function(
    env,
    threshold = 10,
    cor_threshold = 0.90,
    verbose = TRUE
) {
  env <- as.data.frame(env)
  
  if (ncol(env) == 0) {
    return(
      list(
        selected = character(0),
        final_vif = numeric(0),
        history = data.frame()
      )
    )
  }
  
  keep <- colnames(env)
  
  removal_history <- data.frame(
    Step = integer(0),
    Stage = character(0),
    Variable_removed = character(0),
    Statistic = numeric(0),
    Reason = character(0),
    stringsAsFactors = FALSE
  )
  
  step_number <- 0L
  
  
  ## ----------------------------------------------------------
  ## Stage 1: pairwise-correlation prefilter
  ## ----------------------------------------------------------
  
  repeat {
    if (length(keep) <= 1) {
      break
    }
    
    current_env <- env[
      ,
      keep,
      drop = FALSE
    ]
    
    cor_matrix <- abs(
      stats::cor(
        current_env,
        use = "pairwise.complete.obs",
        method = "pearson"
      )
    )
    
    diag(cor_matrix) <- NA_real_
    
    max_correlation <- suppressWarnings(
      max(
        cor_matrix,
        na.rm = TRUE
      )
    )
    
    ## 如果所有相关系数均无法计算
    if (!is.finite(max_correlation)) {
      max_correlation <- 0
    }
    
    ## VIF计算需要保证解释变量数量小于样品可支持的模型维度
    too_many_variables <-
      ncol(current_env) >= nrow(current_env) - 1
    
    high_pairwise_correlation <-
      max_correlation >= cor_threshold
    
    ## 变量数量已经合适，并且没有|r|达到阈值，则结束预筛选
    if (
      !too_many_variables &&
      !high_pairwise_correlation
    ) {
      break
    }
    
    ## 每个变量与其他变量的平均绝对相关系数
    mean_abs_correlation <- colMeans(
      cor_matrix,
      na.rm = TRUE
    )
    
    ## 找出相关性最高的一对变量
    max_pair_indices <- which(
      cor_matrix == max_correlation,
      arr.ind = TRUE
    )
    
    if (nrow(max_pair_indices) > 0) {
      max_pair_indices <- max_pair_indices[1, ]
      
      pair_variables <- unique(
        c(
          rownames(cor_matrix)[max_pair_indices[1]],
          colnames(cor_matrix)[max_pair_indices[2]]
        )
      )
      
      ## 从相关性最高的一对变量中，删除与其他所有变量
      ## 平均绝对相关性更高的一个
      remove_var <- pair_variables[
        which.max(
          mean_abs_correlation[pair_variables]
        )
      ]
    } else {
      ## 极端情况下无法找到最大相关变量对，
      ## 则删除整体平均相关性最高的变量
      remove_var <- names(
        which.max(mean_abs_correlation)
      )
    }
    
    step_number <- step_number + 1L
    
    if (too_many_variables) {
      removal_reason <- paste0(
        "变量数相对于样品数过多；当前最大|r|=",
        round(max_correlation, 3)
      )
    } else {
      removal_reason <- paste0(
        "最大成对相关性|r|达到",
        round(max_correlation, 3)
      )
    }
    
    removal_history <- dplyr::bind_rows(
      removal_history,
      data.frame(
        Step = step_number,
        Stage = "Correlation prefilter",
        Variable_removed = remove_var,
        Statistic = max_correlation,
        Reason = removal_reason,
        stringsAsFactors = FALSE
      )
    )
    
    if (verbose) {
      message(
        "相关性预筛选删除变量：",
        remove_var,
        "；最大|r| = ",
        round(max_correlation, 3),
        if (too_many_variables) {
          "；当前变量数量相对于样品数过多"
        } else {
          ""
        }
      )
    }
    
    keep <- setdiff(
      keep,
      remove_var
    )
  }
  
  
  ## ----------------------------------------------------------
  ## Stage 2: iterative VIF filtering
  ## ----------------------------------------------------------
  
  repeat {
    if (length(keep) == 0) {
      break
    }
    
    current_env <- env[
      ,
      keep,
      drop = FALSE
    ]
    
    current_vif <- calculate_vif_lm(
      current_env
    )
    
    if (length(current_vif) == 0) {
      break
    }
    
    max_vif <- max(
      current_vif,
      na.rm = TRUE
    )
    
    if (verbose) {
      message(
        "当前环境变量：",
        paste(keep, collapse = ", "),
        "；最大VIF = ",
        ifelse(
          is.finite(max_vif),
          round(max_vif, 3),
          "Inf"
        )
      )
    }
    
    ## 只有一个变量时，其VIF固定为1
    if (length(keep) <= 1) {
      break
    }
    
    ## 最终要求严格小于阈值
    if (
      is.finite(max_vif) &&
      max_vif < threshold
    ) {
      break
    }
    
    infinite_variables <- names(
      current_vif
    )[!is.finite(current_vif)]
    
    if (length(infinite_variables) > 0) {
      ## 如果仍存在Inf，不直接按变量排列顺序删除
      ## 而是删除Inf变量中平均绝对相关性最高的变量
      cor_matrix <- abs(
        stats::cor(
          current_env,
          use = "pairwise.complete.obs",
          method = "pearson"
        )
      )
      
      diag(cor_matrix) <- NA_real_
      
      mean_abs_correlation <- colMeans(
        cor_matrix,
        na.rm = TRUE
      )
      
      remove_var <- infinite_variables[
        which.max(
          mean_abs_correlation[infinite_variables]
        )
      ]
    } else {
      ## 删除VIF最高的变量
      remove_var <- names(
        which.max(current_vif)
      )
    }
    
    step_number <- step_number + 1L
    
    removal_history <- dplyr::bind_rows(
      removal_history,
      data.frame(
        Step = step_number,
        Stage = "VIF filtering",
        Variable_removed = remove_var,
        Statistic = unname(
          current_vif[remove_var]
        ),
        Reason = paste0(
          "VIF不低于",
          threshold
        ),
        stringsAsFactors = FALSE
      )
    )
    
    if (verbose) {
      message(
        "VIF筛选删除变量：",
        remove_var,
        "；VIF = ",
        ifelse(
          is.finite(current_vif[remove_var]),
          round(current_vif[remove_var], 3),
          "Inf"
        )
      )
    }
    
    keep <- setdiff(
      keep,
      remove_var
    )
  }
  
  final_env <- env[
    ,
    keep,
    drop = FALSE
  ]
  
  final_vif <- calculate_vif_lm(
    final_env
  )
  
  list(
    selected = keep,
    final_vif = final_vif,
    history = removal_history
  )
}


## ------------------------------------------------------------
## 12.3 Run one soil-environment RDA
## ------------------------------------------------------------

run_one_rda <- function(
    community_name,
    niche_name,
    asv_mat,
    meta,
    soil_dat
) {
  message(
    "\n--------------------------------------------------"
  )
  
  message(
    "开始RDA：",
    community_name,
    " - ",
    niche_name
  )
  
  message(
    "RDA模型只包含土壤环境变量；Treatment仅用于绘图着色。"
  )
  
  
  ## ----------------------------------------------------------
  ## A. Select and match samples
  ## ----------------------------------------------------------
  
  meta_sub <- meta %>%
    dplyr::filter(
      as.character(Niche) == niche_name
    )
  
  common_ids <- Reduce(
    intersect,
    list(
      as.character(meta_sub$SampleID),
      rownames(asv_mat),
      as.character(soil_dat$SampleID)
    )
  )
  
  ## 按metadata中的样品顺序排列
  common_ids <- as.character(meta_sub$SampleID)[
    as.character(meta_sub$SampleID) %in% common_ids
  ]
  
  if (length(common_ids) < 9) {
    message(
      "Skip ",
      community_name,
      " - ",
      niche_name,
      "：匹配样品数少于9。"
    )
    
    return(NULL)
  }
  
  meta_sub <- meta_sub %>%
    dplyr::filter(
      SampleID %in% common_ids
    ) %>%
    dplyr::arrange(
      match(SampleID, common_ids)
    )
  
  soil_sub <- soil_dat %>%
    dplyr::filter(
      SampleID %in% common_ids
    ) %>%
    dplyr::arrange(
      match(SampleID, common_ids)
    )
  
  comm <- asv_mat[
    common_ids,
    ,
    drop = FALSE
  ]
  
  ## 检查metadata、土壤数据和ASV矩阵顺序
  stopifnot(
    identical(
      as.character(meta_sub$SampleID),
      common_ids
    )
  )
  
  stopifnot(
    identical(
      as.character(soil_sub$SampleID),
      common_ids
    )
  )
  
  stopifnot(
    identical(
      rownames(comm),
      common_ids
    )
  )
  
  
  ## ----------------------------------------------------------
  ## B. Prepare environmental variables
  ## ----------------------------------------------------------
  
  ## 使用soil_vars中存在于土壤数据表的全部变量
  ## 不再根据Treatment ANOVA或omega squared筛选变量
  candidate_vars <- intersect(
    soil_vars,
    colnames(soil_sub)
  )
  
  if (length(candidate_vars) == 0) {
    message(
      "Skip ",
      community_name,
      " - ",
      niche_name,
      "：没有可用的土壤环境变量。"
    )
    
    return(NULL)
  }
  
  env_raw <- soil_sub %>%
    dplyr::select(
      dplyr::all_of(candidate_vars)
    ) %>%
    dplyr::mutate(
      dplyr::across(
        dplyr::everything(),
        ~ suppressWarnings(
          as.numeric(.x)
        )
      )
    )
  
  ## 删除任何候选环境变量存在缺失值的样品
  complete_samples <- complete.cases(
    env_raw
  )
  
  if (any(!complete_samples)) {
    message(
      "因环境变量缺失删除样品数：",
      sum(!complete_samples)
    )
  }
  
  meta_sub <- meta_sub[
    complete_samples,
    ,
    drop = FALSE
  ]
  
  soil_sub <- soil_sub[
    complete_samples,
    ,
    drop = FALSE
  ]
  
  env_raw <- env_raw[
    complete_samples,
    ,
    drop = FALSE
  ]
  
  comm <- comm[
    complete_samples,
    ,
    drop = FALSE
  ]
  
  
  ## ----------------------------------------------------------
  ## C. Remove zero-abundance samples and ASVs
  ## ----------------------------------------------------------
  
  nonzero_samples <- rowSums(
    comm,
    na.rm = TRUE
  ) > 0
  
  if (any(!nonzero_samples)) {
    message(
      "删除群落总丰度为0的样品数：",
      sum(!nonzero_samples)
    )
  }
  
  meta_sub <- meta_sub[
    nonzero_samples,
    ,
    drop = FALSE
  ]
  
  soil_sub <- soil_sub[
    nonzero_samples,
    ,
    drop = FALSE
  ]
  
  env_raw <- env_raw[
    nonzero_samples,
    ,
    drop = FALSE
  ]
  
  comm <- comm[
    nonzero_samples,
    ,
    drop = FALSE
  ]
  
  if (nrow(meta_sub) < 9) {
    message(
      "Skip ",
      community_name,
      " - ",
      niche_name,
      "：删除缺失值或零丰度样品后，样品数少于9。"
    )
    
    return(NULL)
  }
  
  ## 删除总丰度为0的ASV
  keep_asv <- colSums(
    comm,
    na.rm = TRUE
  ) > 0
  
  comm <- comm[
    ,
    keep_asv,
    drop = FALSE
  ]
  
  if (ncol(comm) == 0) {
    message(
      "Skip ",
      community_name,
      " - ",
      niche_name,
      "：没有总丰度大于0的ASV。"
    )
    
    return(NULL)
  }
  
  
  ## ----------------------------------------------------------
  ## D. Remove constant environmental variables
  ## ----------------------------------------------------------
  
  keep_variable <- vapply(
    env_raw,
    function(x) {
      current_sd <- stats::sd(
        x,
        na.rm = TRUE
      )
      
      is.finite(current_sd) &&
        current_sd > 0
    },
    logical(1)
  )
  
  removed_constant_variables <- names(
    keep_variable
  )[!keep_variable]
  
  if (length(removed_constant_variables) > 0) {
    message(
      "删除无变异环境变量：",
      paste(
        removed_constant_variables,
        collapse = ", "
      )
    )
  }
  
  env_raw <- env_raw[
    ,
    keep_variable,
    drop = FALSE
  ]
  
  if (ncol(env_raw) == 0) {
    message(
      "Skip ",
      community_name,
      " - ",
      niche_name,
      "：没有具有样品间变异的环境变量。"
    )
    
    return(NULL)
  }
  
  
  ## ----------------------------------------------------------
  ## E. Standardize environmental variables
  ## ----------------------------------------------------------
  
  ## Z-score标准化，消除不同土壤指标量纲差异
  env_scaled <- env_raw %>%
    dplyr::mutate(
      dplyr::across(
        dplyr::everything(),
        ~ as.numeric(
          scale(.x)
        )
      )
    )
  
  
  ## ----------------------------------------------------------
  ## F. Correlation and VIF selection
  ## ----------------------------------------------------------
  
  vif_result <- select_vif(
    env = env_scaled,
    threshold = rda_vif_threshold,
    cor_threshold = rda_cor_threshold,
    verbose = TRUE
  )
  
  selected_vars <- vif_result$selected
  
  if (length(selected_vars) == 0) {
    message(
      "Skip ",
      community_name,
      " - ",
      niche_name,
      "：相关性和VIF筛选后没有保留环境变量。"
    )
    
    return(NULL)
  }
  
  env_selected <- env_scaled[
    ,
    selected_vars,
    drop = FALSE
  ]
  
  final_vif <- vif_result$final_vif
  
  message(
    "最终保留环境变量：",
    paste(
      selected_vars,
      collapse = ", "
    )
  )
  
  message(
    "最终最大VIF：",
    round(
      max(final_vif),
      3
    )
  )
  
  ## 检查最终VIF
  if (
    any(!is.finite(final_vif)) ||
    any(final_vif >= rda_vif_threshold)
  ) {
    stop(
      community_name,
      " - ",
      niche_name,
      "：最终环境变量中仍存在VIF >= ",
      rda_vif_threshold,
      "的变量。"
    )
  }
  
  ## 避免RDA模型完全饱和
  if (
    ncol(env_selected) >=
    nrow(env_selected) - 1
  ) {
    message(
      "Skip ",
      community_name,
      " - ",
      niche_name,
      "：环境变量数量相对于样品数过多，RDA模型可能完全饱和。"
    )
    
    return(NULL)
  }
  
  
  ## ----------------------------------------------------------
  ## G. Hellinger transformation and RDA
  ## ----------------------------------------------------------
  
  comm_hel <- vegan::decostand(
    comm,
    method = "hellinger"
  )
  
  ## RDA模型只包含土壤环境变量
  ## Treatment不进入模型
  rda_fit <- vegan::rda(
    comm_hel ~ .,
    data = env_selected
  )
  
  ## 检查至少存在两个RDA轴，以便绘制二维RDA图
  constrained_eigenvalues <- vegan::eigenvals(
    rda_fit,
    model = "constrained"
  )
  
  if (length(constrained_eigenvalues) < 2) {
    message(
      "Skip ",
      community_name,
      " - ",
      niche_name,
      "：模型少于两个有效RDA轴，无法绘制二维RDA图。"
    )
    
    return(NULL)
  }
  
  
  ## ----------------------------------------------------------
  ## H. Permutation tests
  ## ----------------------------------------------------------
  
  ## 整体RDA模型检验
  set.seed(123)
  
  overall_test <- vegan::anova.cca(
    rda_fit,
    permutations = n_perm
  )
  
  ## 各RDA轴显著性检验
  set.seed(123)
  
  axis_test <- vegan::anova.cca(
    rda_fit,
    by = "axis",
    permutations = n_perm
  )
  
  ## 环境变量边际检验
  ## 表示在控制模型中其他环境变量后，该变量的独立关联
  set.seed(123)
  
  marginal_test <- vegan::anova.cca(
    rda_fit,
    by = "margin",
    permutations = n_perm
  )
  
  ## 环境变量顺序检验
  ## 结果会受到变量进入模型顺序的影响，作为补充结果
  set.seed(123)
  
  sequential_test <- vegan::anova.cca(
    rda_fit,
    by = "terms",
    permutations = n_perm
  )
  
  r2_result <- vegan::RsquareAdj(
    rda_fit
  )
  
  
  ## ----------------------------------------------------------
  ## I. Output prefix
  ## ----------------------------------------------------------
  
  prefix <- paste(
    community_name,
    niche_name,
    sep = "_"
  )
  
  prefix <- gsub(
    "[^A-Za-z0-9_]+",
    "_",
    prefix
  )
  
  
  ## ----------------------------------------------------------
  ## J. Save permutation-test results
  ## ----------------------------------------------------------
  
  write.csv(
    as.data.frame(overall_test),
    file = file.path(
      rda_dir,
      paste0(
        prefix,
        "_soil_RDA_overall_test.csv"
      )
    ),
    row.names = TRUE
  )
  
  write.csv(
    as.data.frame(axis_test),
    file = file.path(
      rda_dir,
      paste0(
        prefix,
        "_soil_RDA_axis_test.csv"
      )
    ),
    row.names = TRUE
  )
  
  write.csv(
    as.data.frame(marginal_test),
    file = file.path(
      rda_dir,
      paste0(
        prefix,
        "_soil_RDA_marginal_test.csv"
      )
    ),
    row.names = TRUE
  )
  
  write.csv(
    as.data.frame(sequential_test),
    file = file.path(
      rda_dir,
      paste0(
        prefix,
        "_soil_RDA_sequential_test.csv"
      )
    ),
    row.names = TRUE
  )
  
  
  ## ----------------------------------------------------------
  ## K. Save correlation/VIF results
  ## ----------------------------------------------------------
  
  final_vif_table <- data.frame(
    Variable = names(final_vif),
    VIF = unname(final_vif),
    stringsAsFactors = FALSE
  )
  
  write.csv(
    final_vif_table,
    file = file.path(
      rda_dir,
      paste0(
        prefix,
        "_soil_RDA_final_VIF.csv"
      )
    ),
    row.names = FALSE
  )
  
  write.csv(
    vif_result$history,
    file = file.path(
      rda_dir,
      paste0(
        prefix,
        "_soil_RDA_variable_removal_history.csv"
      )
    ),
    row.names = FALSE
  )
  
  
  ## ----------------------------------------------------------
  ## L. Save RDA summary
  ## ----------------------------------------------------------
  
  overall_table <- as.data.frame(
    overall_test
  )
  
  r2_summary <- data.frame(
    Community = community_name,
    Niche = niche_name,
    n_samples = nrow(meta_sub),
    n_ASVs = ncol(comm),
    n_environmental_variables = ncol(env_selected),
    R2 = unname(
      r2_result$r.squared
    ),
    adjusted_R2 = unname(
      r2_result$adj.r.squared
    ),
    overall_F = overall_table$F[1],
    overall_P = overall_table$`Pr(>F)`[1],
    selected_variables = paste(
      selected_vars,
      collapse = ";"
    ),
    maximum_final_VIF = max(final_vif),
    VIF_threshold = rda_vif_threshold,
    correlation_threshold = rda_cor_threshold,
    stringsAsFactors = FALSE
  )
  
  write.csv(
    r2_summary,
    file = file.path(
      rda_dir,
      paste0(
        prefix,
        "_soil_RDA_summary.csv"
      )
    ),
    row.names = FALSE
  )
  
  
  ## ----------------------------------------------------------
  ## M. Extract site and environmental scores
  ## ----------------------------------------------------------
  
  site_scores <- vegan::scores(
    rda_fit,
    display = "sites",
    choices = 1:2,
    scaling = 2
  ) %>%
    as.data.frame() %>%
    tibble::rownames_to_column(
      "SampleID"
    ) %>%
    dplyr::left_join(
      meta_sub %>%
        dplyr::transmute(
          SampleID = as.character(SampleID),
          Treatment = Treatment
        ),
      by = "SampleID"
    )
  
  env_scores <- vegan::scores(
    rda_fit,
    display = "bp",
    choices = 1:2,
    scaling = 2
  ) %>%
    as.data.frame() %>%
    tibble::rownames_to_column(
      "Variable"
    )
  
  write.csv(
    site_scores,
    file = file.path(
      rda_dir,
      paste0(
        prefix,
        "_soil_RDA_site_scores.csv"
      )
    ),
    row.names = FALSE
  )
  
  write.csv(
    env_scores,
    file = file.path(
      rda_dir,
      paste0(
        prefix,
        "_soil_RDA_environment_scores.csv"
      )
    ),
    row.names = FALSE
  )
  
  
  ## ----------------------------------------------------------
  ## N. Axis percentages
  ## ----------------------------------------------------------
  
  rda_importance <- summary(
    rda_fit
  )$cont$importance
  
  x_pct <- 100 * rda_importance[
    "Proportion Explained",
    1
  ]
  
  y_pct <- 100 * rda_importance[
    "Proportion Explained",
    2
  ]
  
  overall_p <- overall_table$`Pr(>F)`[1]
  
  overall_p_label <- ifelse(
    is.na(overall_p),
    "NA",
    ifelse(
      overall_p < 0.001,
      "< 0.001",
      sprintf(
        "= %.3f",
        overall_p
      )
    )
  )
  
  adjusted_r2_label <- ifelse(
    is.na(r2_result$adj.r.squared),
    "NA",
    sprintf(
      "%.3f",
      r2_result$adj.r.squared
    )
  )
  
  
  ## ----------------------------------------------------------
  ## O. Draw RDA plot
  ## ----------------------------------------------------------
  
  ## Treatment仅用于样品点着色和椭圆分组
  ## Treatment没有进入RDA模型
  rda_plot <- ggplot2::ggplot(
    site_scores,
    ggplot2::aes(
      x = RDA1,
      y = RDA2,
      colour = Treatment
    )
  ) +
    ggplot2::geom_hline(
      yintercept = 0,
      colour = "grey75",
      linewidth = line_width_mm
    ) +
    ggplot2::geom_vline(
      xintercept = 0,
      colour = "grey75",
      linewidth = line_width_mm
    ) +
    ggplot2::stat_ellipse(
      ggplot2::aes(
        group = Treatment
      ),
      linewidth = line_width_mm,
      linetype = 2,
      type = "t",
      level = 0.95,
      show.legend = FALSE
    ) +
    ggplot2::geom_point(
      size = 1.7,
      alpha = 0.9
    ) +
    ggplot2::geom_segment(
      data = env_scores,
      ggplot2::aes(
        x = 0,
        y = 0,
        xend = RDA1,
        yend = RDA2
      ),
      inherit.aes = FALSE,
      arrow = grid::arrow(
        length = grid::unit(
          1.5,
          "mm"
        ),
        type = "closed"
      ),
      colour = "black",
      linewidth = line_width_mm
    ) +
    ggrepel::geom_text_repel(
      data = env_scores,
      ggplot2::aes(
        x = RDA1,
        y = RDA2,
        label = Variable
      ),
      inherit.aes = FALSE,
      size = 2.0,
      family = base_font_family,
      colour = "black",
      box.padding = 0.20,
      point.padding = 0.08,
      segment.colour = "grey50",
      segment.size = line_width_mm,
      max.overlaps = Inf
    ) +
    ggplot2::scale_colour_manual(
      values = trt_colors,
      breaks = trt_levels,
      drop = FALSE
    ) +
    ggplot2::labs(
      x = sprintf(
        "RDA1 (%.2f%%)",
        x_pct
      ),
      y = sprintf(
        "RDA2 (%.2f%%)",
        y_pct
      ),
      colour = NULL,
      title = paste(
        community_name,
        niche_name,
        "soil RDA"
      ),
      subtitle = paste0(
        "Adjusted R² = ",
        adjusted_r2_label,
        "; overall P ",
        overall_p_label
      )
    ) +
    base_theme +
    ggplot2::theme(
      legend.position = "top",
      plot.title = ggplot2::element_text(
        hjust = 0.5
      ),
      plot.subtitle = ggplot2::element_text(
        hjust = 0.5
      ),
      panel.grid = ggplot2::element_blank()
    )
  
  print(rda_plot)
  
  
  ## ----------------------------------------------------------
  ## P. Save plot and model
  ## ----------------------------------------------------------
  
  ggplot2::ggsave(
    filename = file.path(
      rda_dir,
      paste0(
        prefix,
        "_soil_RDA.pdf"
      )
    ),
    plot = rda_plot,
    width = 100,
    height = 85,
    units = "mm",
    dpi = 600,
    device = grDevices::cairo_pdf
  )
  
  ggplot2::ggsave(
    filename = file.path(
      rda_dir,
      paste0(
        prefix,
        "_soil_RDA.png"
      )
    ),
    plot = rda_plot,
    width = 100,
    height = 85,
    units = "mm",
    dpi = 600,
    bg = "white"
  )
  
  saveRDS(
    rda_fit,
    file = file.path(
      rda_dir,
      paste0(
        prefix,
        "_soil_RDA_model.rds"
      )
    )
  )
  
  
  ## ----------------------------------------------------------
  ## Q. Console summary
  ## ----------------------------------------------------------
  
  message(
    "完成RDA：",
    community_name,
    " - ",
    niche_name
  )
  
  message(
    "样品数：",
    nrow(meta_sub),
    "；ASV数：",
    ncol(comm),
    "；环境变量数：",
    ncol(env_selected)
  )
  
  message(
    "保留环境变量：",
    paste(
      selected_vars,
      collapse = ", "
    )
  )
  
  message(
    "R2 = ",
    round(
      r2_result$r.squared,
      4
    ),
    "；adjusted R2 = ",
    round(
      r2_result$adj.r.squared,
      4
    ),
    "；overall P = ",
    overall_p
  )
  
  invisible(
    list(
      fit = rda_fit,
      plot = rda_plot,
      community = community_name,
      niche = niche_name,
      selected_variables = selected_vars,
      final_vif = final_vif_table,
      vif_history = vif_result$history,
      overall_test = overall_test,
      axis_test = axis_test,
      marginal_test = marginal_test,
      sequential_test = sequential_test,
      R2 = r2_result,
      site_scores = site_scores,
      environment_scores = env_scores,
      summary = r2_summary
    )
  )
}
## ------------------------------------------------------------
## 13. Run soil-environment RDA
## ------------------------------------------------------------

## RDA模型：
##   群落矩阵 ~ 土壤环境变量
##
## Treatment不进入RDA模型，仅用于RDA图中样品点的颜色和分组显示。


## ------------------------------------------------------------
## 13.1 Basic checks
## ------------------------------------------------------------

## 检查RDA函数是否已经成功定义
if (!exists("run_one_rda")) {
  stop(
    "未找到run_one_rda()函数。请先完整运行第12节脚本。"
  )
}

## 检查新版环境变量筛选函数是否已经成功定义
if (!exists("select_vif")) {
  stop(
    "未找到select_vif()函数。请先运行第12节中的新版VIF筛选函数。"
  )
}

## 检查主要数据对象
required_objects <- c(
  "meta",
  "soil",
  "soil_vars",
  "rda_dir"
)

missing_objects <- required_objects[
  !vapply(
    required_objects,
    exists,
    logical(1)
  )
]

if (length(missing_objects) > 0) {
  stop(
    "缺少以下对象：",
    paste(
      missing_objects,
      collapse = ", "
    )
  )
}


## ------------------------------------------------------------
## 13.2 Create output directory
## ------------------------------------------------------------

if (!dir.exists(rda_dir)) {
  dir.create(
    rda_dir,
    recursive = TRUE
  )
}


## ------------------------------------------------------------
## 13.3 Prepare ASV tables
## ------------------------------------------------------------

## 如果第11节已经生成asv_tables，则直接使用。
## 如果没有生成，则根据asv_files重新读取。
if (!exists("asv_tables")) {
  if (!exists("asv_files")) {
    stop(
      "未找到asv_tables或asv_files对象。请先运行第11节。"
    )
  }
  
  asv_tables <- purrr::map(
    asv_files,
    ~ prepare_comm(
      .x,
      meta$SampleID
    )
  )
}

if (length(asv_tables) == 0) {
  stop(
    "asv_tables为空，无法进行RDA分析。"
  )
}


## ------------------------------------------------------------
## 13.4 Check ASV table and sample matching
## ------------------------------------------------------------

message(
  "\nASV表和metadata样品匹配情况："
)

for (community_name in names(asv_tables)) {
  asv_sample_ids <- rownames(
    asv_tables[[community_name]]
  )
  
  matched_n <- sum(
    as.character(meta$SampleID) %in%
      as.character(asv_sample_ids)
  )
  
  message(
    community_name,
    "匹配到的样品数：",
    matched_n,
    "/",
    nrow(meta)
  )
}


## ------------------------------------------------------------
## 13.5 Define RDA analysis plan
## ------------------------------------------------------------

## 当前分析Rhizobia和AMF的Original样品
rda_plan <- list(
  Rhizobia = "Original",
  AMF = "Original"
)

## 如果还需要分析Bacteria，可改为：
##
## rda_plan <- list(
##   Bacteria = "Original",
##   Rhizobia = "Original",
##   AMF = "Original"
## )


## 检查RDA计划中的群落是否存在
plan_communities <- names(rda_plan)

missing_communities <- setdiff(
  plan_communities,
  names(asv_tables)
)

if (length(missing_communities) > 0) {
  message(
    "以下群落不在asv_tables中，将跳过：",
    paste(
      missing_communities,
      collapse = ", "
    )
  )
}


## 检查RDA计划中的Niche是否存在
available_niches <- unique(
  as.character(meta$Niche)
)

plan_niches <- unique(
  unlist(
    rda_plan,
    use.names = FALSE
  )
)

missing_niches <- setdiff(
  plan_niches,
  available_niches
)

if (length(missing_niches) > 0) {
  message(
    "以下Niche不在metadata中，将跳过：",
    paste(
      missing_niches,
      collapse = ", "
    )
  )
}


## ------------------------------------------------------------
## 13.6 Run RDA
## ------------------------------------------------------------

## 初始化新的RDA结果对象。
## 由于已经清空环境，不需要先rm(rda_results)。
rda_results <- list()

for (community_name in names(rda_plan)) {
  for (niche_name in rda_plan[[community_name]]) {
    
    ## 检查群落ASV表是否存在
    if (
      !community_name %in%
      names(asv_tables)
    ) {
      message(
        "Skip missing community table: ",
        community_name
      )
      
      next
    }
    
    ## 检查Niche是否存在
    if (
      !niche_name %in%
      unique(
        as.character(meta$Niche)
      )
    ) {
      message(
        "Skip missing niche: ",
        niche_name
      )
      
      next
    }
    
    result_name <- paste(
      community_name,
      niche_name,
      sep = "_"
    )
    
    message(
      "\n准备运行分析：",
      result_name
    )
    
    rda_results[[result_name]] <- run_one_rda(
      community_name = community_name,
      niche_name = niche_name,
      asv_mat = asv_tables[[community_name]],
      meta = meta,
      soil_dat = soil
    )
  }
}


## ------------------------------------------------------------
## 13.7 Remove unsuccessful analyses
## ------------------------------------------------------------

## run_one_rda()在样品不足、变量不足或RDA轴不足时会返回NULL
rda_results <- rda_results[
  !vapply(
    rda_results,
    is.null,
    logical(1)
  )
]

message(
  "\n成功完成的RDA数量：",
  length(rda_results)
)

if (length(rda_results) > 0) {
  print(
    names(rda_results)
  )
} else {
  message(
    "没有成功完成的RDA分析。"
  )
}


## ------------------------------------------------------------
## 13.8 Combine and save RDA summary
## ------------------------------------------------------------

if (length(rda_results) > 0) {
  
  rda_summary_all <- purrr::imap_dfr(
    rda_results,
    function(result, result_name) {
      
      overall_table <- as.data.frame(
        result$overall_test
      )
      
      data.frame(
        Analysis = result_name,
        Community = result$community,
        Niche = result$niche,
        n_samples = nrow(
          result$site_scores
        ),
        n_ASVs = nrow(
          result$environment_scores
        ),
        n_environmental_variables = length(
          result$selected_variables
        ),
        selected_variables = paste(
          result$selected_variables,
          collapse = ";"
        ),
        maximum_VIF = max(
          result$final_vif$VIF
        ),
        R2 = unname(
          result$R2$r.squared
        ),
        adjusted_R2 = unname(
          result$R2$adj.r.squared
        ),
        overall_F = overall_table$F[1],
        overall_P = overall_table$`Pr(>F)`[1],
        stringsAsFactors = FALSE
      )
    }
  )
  
  write.csv(
    rda_summary_all,
    file = file.path(
      rda_dir,
      "All_communities_soil_RDA_summary.csv"
    ),
    row.names = FALSE
  )
  
  message(
    "\n所有RDA汇总结果："
  )
  
  print(
    rda_summary_all
  )
}


## ------------------------------------------------------------
## 13.9 Combine and save marginal permutation tests
## ------------------------------------------------------------

## 汇总每个土壤变量的边际置换检验结果
## 该检验反映控制其他入选土壤变量后，
## 每个环境变量对群落组成的独立关联。
if (length(rda_results) > 0) {
  
  rda_marginal_all <- purrr::imap_dfr(
    rda_results,
    function(result, result_name) {
      
      marginal_table <- as.data.frame(
        result$marginal_test
      )
      
      marginal_table$Variable <- rownames(
        marginal_table
      )
      
      rownames(
        marginal_table
      ) <- NULL
      
      marginal_table <- marginal_table[
        ,
        c(
          "Variable",
          setdiff(
            colnames(marginal_table),
            "Variable"
          )
        ),
        drop = FALSE
      ]
      
      marginal_table$Analysis <- result_name
      marginal_table$Community <- result$community
      marginal_table$Niche <- result$niche
      
      marginal_table[
        ,
        c(
          "Analysis",
          "Community",
          "Niche",
          setdiff(
            colnames(marginal_table),
            c(
              "Analysis",
              "Community",
              "Niche"
            )
          )
        ),
        drop = FALSE
      ]
    }
  )
  
  write.csv(
    rda_marginal_all,
    file = file.path(
      rda_dir,
      "All_communities_soil_RDA_marginal_test.csv"
    ),
    row.names = FALSE
  )
}


## ------------------------------------------------------------
## 13.10 Combine and save final VIF results
## ------------------------------------------------------------

if (length(rda_results) > 0) {
  
  rda_vif_all <- purrr::imap_dfr(
    rda_results,
    function(result, result_name) {
      
      vif_table <- result$final_vif
      
      vif_table$Analysis <- result_name
      vif_table$Community <- result$community
      vif_table$Niche <- result$niche
      
      vif_table[
        ,
        c(
          "Analysis",
          "Community",
          "Niche",
          "Variable",
          "VIF"
        ),
        drop = FALSE
      ]
    }
  )
  
  write.csv(
    rda_vif_all,
    file = file.path(
      rda_dir,
      "All_communities_soil_RDA_final_VIF.csv"
    ),
    row.names = FALSE
  )
}


## ------------------------------------------------------------
## 13.11 Display all RDA plots
## ------------------------------------------------------------

## 正确的列表元素提取方式是：
##
## rda_results[["Rhizobia_Original"]]$plot
##
## 这里使用循环自动显示所有成功完成的RDA图，
## 不再重复单独打印Rhizobia和AMF图。
if (length(rda_results) > 0) {
  
  for (result_name in names(rda_results)) {
    
    message(
      "显示RDA图：",
      result_name
    )
    
    print(
      rda_results[[result_name]]$plot
    )
  }
}


## ------------------------------------------------------------
## 13.12 Print final model results
## ------------------------------------------------------------

if (length(rda_results) > 0) {
  
  for (result_name in names(rda_results)) {
    
    result <- rda_results[[result_name]]
    
    cat(
      "\n========================================\n"
    )
    
    cat(
      "RDA分析：",
      result_name,
      "\n"
    )
    
    cat(
      "保留环境变量：",
      paste(
        result$selected_variables,
        collapse = ", "
      ),
      "\n"
    )
    
    cat(
      "最终VIF：\n"
    )
    
    print(
      result$final_vif
    )
    
    cat(
      "R2：",
      round(
        result$R2$r.squared,
        4
      ),
      "\n"
    )
    
    cat(
      "Adjusted R2：",
      round(
        result$R2$adj.r.squared,
        4
      ),
      "\n"
    )
    
    cat(
      "整体RDA置换检验：\n"
    )
    
    print(
      result$overall_test
    )
    
    cat(
      "环境变量边际置换检验：\n"
    )
    
    print(
      result$marginal_test
    )
  }
}


## ------------------------------------------------------------
## 13.13 Check final VIF threshold
## ------------------------------------------------------------

if (length(rda_results) > 0) {
  
  final_vif_check <- vapply(
    rda_results,
    function(result) {
      all(
        is.finite(
          result$final_vif$VIF
        ) &
          result$final_vif$VIF < 10
      )
    },
    logical(1)
  )
  
  message(
    "\n最终VIF检查结果："
  )
  
  print(
    final_vif_check
  )
  
  if (!all(final_vif_check)) {
    warning(
      "至少有一个RDA结果未满足所有VIF < 10。"
    )
  } else {
    message(
      "所有成功完成的RDA均满足VIF < 10。"
    )
  }
}





## ------------------------------------------------------------
## 14. Save session information
## ------------------------------------------------------------
writeLines(
  capture.output(sessionInfo()),
  file.path(output_dir, "sessionInfo.txt")
)

message("Analysis completed: ", normalizePath(output_dir))
