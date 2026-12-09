# =============================================================================
# Soil environmental variables: Treatment effects (only Original samples)
# =============================================================================

rm(list = ls())
options(stringsAsFactors = FALSE, scipen = 999)

library(dplyr)
library(tidyr)
library(broom)
library(car)

# ------------------------------ 2. Settings ----------------------------------
setwd("E:/Github/Soil-legacy-effect-figures/")

soil_file <- "RawData/SoilProperties/SoilProperties.csv"
# 不再需要 metadata_file

sample_id_col <- "sample"
treatment_col <- "Treatment"
niche_col     <- "Niche"

treatment_levels <- c("CK", "M", "NPK")

soil_variables <- c(
  "TN", "NH4_N", "NO3_N", "MBN", "TC", "OM", "MBC", "TP", "AP",
  "TK", "AK", "pH", "APP", "LAP", "NAG", "Urease", "BG", "CBH", "BX", "AKP", "EMF"
)

planned_contrasts <- list(
  "M - CK"    = c(CK = -1, M = 1, NPK = 0),
  "NPK - CK"  = c(CK = -1, M = 0, NPK = 1),
  "M - NPK"   = c(CK = 0, M = 1, NPK = -1)
)

conf_level <- 0.95
alpha      <- 0.05
p_adjust_method <- "BH"

omega_small  <- 0.01
omega_medium <- 0.06
omega_large  <- 0.14
g_small  <- 0.20
g_medium <- 0.50
g_large  <- 0.80

output_dir <- "TableS2/"
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

# ------------------------------ 3. Helper functions --------------------------
sig_symbol <- function(p) {
  ifelse(is.na(p), NA,
         ifelse(p < 0.001, "***",
                ifelse(p < 0.01, "**",
                       ifelse(p < 0.05, "*", "ns"))))
}

omega_level <- function(x) {
  if (is.na(x)) return(NA)
  if (x < omega_small)  return("Negligible")
  if (x < omega_medium) return("Small")
  if (x < omega_large)  return("Medium")
  return("Large")
}

g_level <- function(x) {
  x <- abs(x)
  if (is.na(x)) return(NA)
  if (x < g_small)  return("Negligible")
  if (x < g_medium) return("Small")
  if (x < g_large)  return("Medium")
  return("Large")
}

# ------------------------------ 4. Read data and filter Original ------------
soil <- read.csv(soil_file, check.names = FALSE, stringsAsFactors = FALSE)
# 确保列名一致（根据 head 输出，列名正确）

# ---------- 筛选 Original 样本 ----------
soil <- soil[grepl("Original", soil[[niche_col]], ignore.case = TRUE), ]

if (nrow(soil) == 0) {
  stop("No 'Original' samples found. Check the values in ", niche_col, " column.")
}

# 确保 Treatment 列存在且有效
soil <- soil[!is.na(soil[[treatment_col]]) & soil[[treatment_col]] != "", ]
soil[[treatment_col]] <- factor(soil[[treatment_col]], levels = treatment_levels)
soil[[treatment_col]] <- droplevels(soil[[treatment_col]])

# 确认各处理样本量
print(table(soil[[treatment_col]]))

# 识别数值型土壤变量（排除 ID、Treatment、Niche 等非数值列）
exclude_cols <- c(sample_id_col, treatment_col, niche_col, "group", "Community", "Group", "Block", "Replicate")
candidate_cols <- setdiff(colnames(soil), exclude_cols)
is_numeric <- sapply(soil[, candidate_cols], function(x) is.numeric(x) || is.integer(x))
# 只保留用户指定的变量且为数值型
soil_variables <- intersect(soil_variables, candidate_cols[is_numeric])
stopifnot(length(soil_variables) > 0)

# 确保数值型（如果某些变量被读为字符，转换）
for (v in soil_variables) {
  soil[[v]] <- as.numeric(as.character(soil[[v]]))
}

# ------------------------------ 5. Analysis per variable ---------------------
descriptive_list <- list()
overall_list     <- list()
contrast_list    <- list()
diagnostic_list  <- list()

for (var in soil_variables) {
  message("Processing: ", var)
  
  d <- soil[, c(sample_id_col, treatment_col, var)]
  d <- d[complete.cases(d), ]
  d[[treatment_col]] <- droplevels(d[[treatment_col]])
  
  if (nlevels(d[[treatment_col]]) < 2 || any(table(d[[treatment_col]]) < 2)) {
    message("  Skipped: insufficient observations per treatment.")
    next
  }
  
  # Descriptive statistics
  desc <- d %>%
    group_by(!!sym(treatment_col)) %>%
    summarise(
      n    = n(),
      Mean = mean(.data[[var]], na.rm = TRUE),
      SD   = sd(.data[[var]], na.rm = TRUE),
      SE   = SD / sqrt(n),
      CI_lower = Mean - qt(1 - (1 - conf_level)/2, df = n - 1) * SE,
      CI_upper = Mean + qt(1 - (1 - conf_level)/2, df = n - 1) * SE,
      .groups = "drop"
    ) %>%
    mutate(Variable = var, .before = 1)
  descriptive_list[[var]] <- desc
  
  # One-way ANOVA
  mod <- lm(as.formula(paste(var, "~", treatment_col)), data = d)
  anova_tab <- anova(mod)
  SS_trt  <- anova_tab$`Sum Sq`[1]
  SS_res  <- anova_tab$`Sum Sq`[2]
  DF_trt  <- anova_tab$Df[1]
  DF_res  <- anova_tab$Df[2]
  MS_res  <- anova_tab$`Mean Sq`[2]
  F_val   <- anova_tab$`F value`[1]
  P_raw   <- anova_tab$`Pr(>F)`[1]
  SS_total <- SS_trt + SS_res
  
  omega_raw <- (SS_trt - DF_trt * MS_res) / (SS_total + MS_res)
  omega <- max(0, omega_raw)
  
  welch <- oneway.test(as.formula(paste(var, "~", treatment_col)), data = d, var.equal = FALSE)
  
  # Diagnostics
  res <- residuals(mod)
  shapiro <- shapiro.test(res)
  levene <- leveneTest(as.formula(paste(var, "~", treatment_col)), data = d, center = "median")
  
  diag_row <- data.frame(
    Variable = var,
    Shapiro_W = shapiro$statistic,
    Shapiro_P = shapiro$p.value,
    Shapiro_Conclusion = ifelse(shapiro$p.value < alpha,
                                "Residual normality potentially violated",
                                "No evidence against residual normality"),
    Levene_F = levene$`F value`[1],
    Levene_df1 = levene$Df[1],
    Levene_df2 = levene$Df[2],
    Levene_P = levene$`Pr(>F)`[1],
    Variance_Conclusion = ifelse(levene$`Pr(>F)`[1] < alpha,
                                 "Evidence of unequal variances",
                                 "No evidence of unequal variances")
  )
  diagnostic_list[[var]] <- diag_row
  
  # Overall result
  overall_row <- data.frame(
    Variable = var,
    Total_n   = nrow(d),
    ANOVA_F   = F_val,
    ANOVA_df1 = DF_trt,
    ANOVA_df2 = DF_res,
    ANOVA_P_raw = P_raw,
    Omega_squared = omega,
    Omega_level   = omega_level(omega),
    Welch_F   = welch$statistic,
    Welch_df1 = welch$parameter[1],
    Welch_df2 = welch$parameter[2],
    Welch_P_raw = welch$p.value
  )
  overall_list[[var]] <- overall_row
  
  # Planned contrasts
  trt_levels <- levels(d[[treatment_col]])
  means <- tapply(d[[var]], d[[treatment_col]], mean)
  ns    <- tapply(d[[var]], d[[treatment_col]], length)
  
  for (cname in names(planned_contrasts)) {
    coefs <- planned_contrasts[[cname]]
    required <- names(coefs)[abs(coefs) > 0]
    if (!all(required %in% trt_levels)) next
    
    full_coef <- setNames(rep(0, length(trt_levels)), trt_levels)
    full_coef[names(coefs)] <- coefs[names(coefs)]
    
    est <- sum(full_coef * means[trt_levels])
    se <- sqrt(MS_res * sum(full_coef^2 / ns[trt_levels]))
    t_val <- est / se
    p_val <- 2 * pt(abs(t_val), df = DF_res, lower.tail = FALSE)
    
    t_crit <- qt(1 - (1 - conf_level)/2, df = DF_res)
    ci_lower <- est - t_crit * se
    ci_upper <- est + t_crit * se
    
    correction <- 1 - 3 / (4 * DF_res - 1)
    g <- (est / sqrt(MS_res)) * correction
    g_ci_lower <- (ci_lower / sqrt(MS_res)) * correction
    g_ci_upper <- (ci_upper / sqrt(MS_res)) * correction
    
    contrast_row <- data.frame(
      Variable = var,
      Contrast = cname,
      Estimate = est,
      SE = se,
      CI_lower = ci_lower,
      CI_upper = ci_upper,
      t_value = t_val,
      df = DF_res,
      P_raw = p_val,
      Hedges_g = g,
      Hedges_g_CI_lower = g_ci_lower,
      Hedges_g_CI_upper = g_ci_upper,
      Hedges_g_level = g_level(g),
      Direction = ifelse(est > 0, "Positive", ifelse(est < 0, "Negative", "No difference"))
    )
    contrast_list[[paste(var, cname, sep = "_")]] <- contrast_row
  }
}

# ------------------------------ 6. Combine results ---------------------------
desc_table <- bind_rows(descriptive_list)
overall_table <- bind_rows(overall_list)
contrast_table <- bind_rows(contrast_list)
diag_table <- bind_rows(diagnostic_list)

# Check if any results
if (nrow(overall_table) == 0) {
  stop("No variables were successfully analyzed. Check data quality.")
}

# ------------------------------ 7. P-value adjustment ------------------------
overall_table <- overall_table %>%
  mutate(
    ANOVA_P_adj = p.adjust(ANOVA_P_raw, method = p_adjust_method),
    ANOVA_sig_adj = sig_symbol(ANOVA_P_adj),
    Welch_P_adj = p.adjust(Welch_P_raw, method = p_adjust_method),
    Welch_sig_adj = sig_symbol(Welch_P_adj)
  )

if (nrow(contrast_table) > 0) {
  contrast_table <- contrast_table %>%
    group_by(Variable) %>%
    mutate(P_within_var = p.adjust(P_raw, method = p_adjust_method)) %>%
    ungroup() %>%
    mutate(
      P_global = p.adjust(P_raw, method = p_adjust_method),
      sig_raw = sig_symbol(P_raw),
      sig_within = sig_symbol(P_within_var),
      sig_global = sig_symbol(P_global)
    )
} else {
  warning("No contrast results available.")
}

# ------------------------------ 8. Add descriptive stats to overall ----------
desc_wide <- desc_table %>%
  pivot_wider(
    id_cols = Variable,
    names_from = Treatment,
    values_from = c(n, Mean, SD, SE, CI_lower, CI_upper),
    names_sep = "_"
  )

overall_summary <- overall_table %>%
  left_join(desc_wide, by = "Variable")

# ------------------------------ 9. Export CSV files --------------------------
#write.csv(desc_table, file.path(output_dir, "Descriptive_statistics.csv"),
#          row.names = FALSE, fileEncoding = "UTF-8")
#write.csv(overall_table, file.path(output_dir, "Overall_tests.csv"),
#          row.names = FALSE, fileEncoding = "UTF-8")
#write.csv(overall_summary, file.path(output_dir, "Overall_tests_with_stats.csv"),
#          row.names = FALSE, fileEncoding = "UTF-8")
#write.csv(contrast_table, file.path(output_dir, "Planned_contrasts.csv"),
#          row.names = FALSE, fileEncoding = "UTF-8")
#write.csv(diag_table, file.path(output_dir, "Diagnostics.csv"),
#          row.names = FALSE, fileEncoding = "UTF-8")

# Publication versions
#pub_overall <- overall_summary %>%
#  select(Variable, starts_with("n_"), starts_with("Mean_"), starts_with("CI_"),
#         ANOVA_F, ANOVA_df1, ANOVA_df2, ANOVA_P_adj, ANOVA_sig_adj,
#         Omega_squared, Omega_level, Welch_F, Welch_P_adj, Welch_sig_adj)
#write.csv(pub_overall, file.path(output_dir, "Publication_overall.csv"),
#          row.names = FALSE, fileEncoding = "UTF-8")

# =============================================================================
# Final Supplementary Table S1: Overall tests + diagnostic statistics
# =============================================================================

final_table <- overall_table %>%
  left_join(
    diag_table %>% select(
      Variable,
      Shapiro_W,
      Shapiro_P,
      Levene_F,
      Levene_P
    ),
    by = "Variable"
  ) %>%
  select(
    Variable,
    F_value = ANOVA_F,
    df1 = ANOVA_df1,
    df2 = ANOVA_df2,
    P_value = ANOVA_P_adj,
    Omega_sq = Omega_squared,
    Shapiro_W,
    Shapiro_P,
    Levene_F,
    Levene_P
  )

write.csv(
  final_table,
  file.path(output_dir, "Supplementary_Table_S2.csv"),
  row.names = FALSE,
  fileEncoding = "UTF-8"
)

message("\nSupplementary Table S2 saved to: ", file.path(output_dir, "Supplementary_Table_S1.csv"))

#if (nrow(contrast_table) > 0) {
#  pub_contrast <- contrast_table %>%
#    select(Variable, Contrast, Estimate, SE, CI_lower, CI_upper,
#           t_value, df, P_global, sig_global, Hedges_g, Hedges_g_CI_lower,
#           Hedges_g_CI_upper, Hedges_g_level, Direction)
#  write.csv(pub_contrast, file.path(output_dir, "Publication_contrasts.csv"),
#            row.names = FALSE, fileEncoding = "UTF-8")
#}

# Session info
writeLines(capture.output(sessionInfo()),
           file.path(output_dir, "sessionInfo.txt"))

message("\nAnalysis completed (only Original samples). Outputs saved in: ", output_dir)

