# =============================================================================
# SourceTracker 堆叠柱形图（仅 SSC 四个生态位为汇）
# 排除 OFS 作为汇的结果
# =============================================================================
rm(list = ls())
library(ggplot2)
library(dplyr)
library(tidyr)
library(stringr)

setwd("E:/Github/Soil-legacy-effect-figures/")

source_dir <- "Fig3_FigS6_TableS5_TableS6/Fig3FG_TableS5_TableS6/Rhizobia/"
output_dir <- "Fig3_FigS6_TableS5_TableS6/Fig3FG_TableS5_TableS6/"
targets      <- c("RZ", "RH", "RT", "Nod")
target_names <- c("RZS", "RS", "RE", "NE")

# ----------------------------- 读取并合并 -----------------------------
all_data <- list()
for (i in seq_along(targets)) {
  fp <- file.path(source_dir, paste0("sourceTracker_", targets[i], ".txt"))
  if (!file.exists(fp)) next
  dat <- read.table(fp, header = TRUE, row.names = 1, quote = "\t", check.names = FALSE)
  dat$Sample    <- rownames(dat)
  dat$Treatment <- str_extract(dat$Sample, "CK|M|NPK")
  dat$Target    <- target_names[i]
  
  cols <- setdiff(names(dat), c("Sample", "Treatment", "Target"))
  mean_dat <- dat %>%
    group_by(Treatment) %>%
    summarise(across(all_of(cols), mean, na.rm = TRUE)) %>%
    mutate(Target = target_names[i])
  
  all_data[[targets[i]]] <- mean_dat
}

combined <- bind_rows(all_data) %>%
  pivot_longer(cols = -c(Treatment, Target), names_to = "Source", values_to = "Proportion")

# 源顺序（未出现的源自动忽略）
source_levels <- c("Original", "Rootzone", "Rhizosphere", "Root", "Nodule", "Unknown")
combined$Source <- factor(combined$Source, levels = source_levels)
combined$Treatment <- factor(combined$Treatment, levels = c("CK", "M", "NPK"))
combined$Target <- factor(combined$Target, levels = target_names)

# ----------------------------- 绘图 -----------------------------
p <- ggplot(combined, aes(x = Treatment, y = Proportion, fill = Source)) +
  geom_col(position = "stack", width = 0.7) +
  facet_wrap(~ Target, ncol = 4, scales = "fixed") +
  scale_fill_manual(values = c("#A6CEE3", "#B2DF8A", "#FDBF6F",
                               "#FB9A99", "#CAB2D6", "#D9D9D9")) +
  labs(x = "Treatment", y = "Proportion of sources",
       title = "SourceTracker results (SSC sinks only)") +
  theme_minimal(base_family = "sans", base_size = 9) +
  theme(
    axis.text.x  = element_text(angle = 0, hjust = 0.5, size = 7),
    axis.text.y  = element_text(size = 7),
    axis.title   = element_text(size = 8),
    strip.text   = element_text(size = 9, face = "bold"),
    legend.position = "bottom",
    legend.title = element_text(size = 8),
    legend.text  = element_text(size = 7),
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    panel.border = element_rect(fill = NA, color = "black", linewidth = 0.3),
    plot.title = element_text(size = 10, hjust = 0.5),
    axis.ticks       = element_line(color = "black", linewidth = 0.3),
    axis.ticks.length = unit(3, "pt")
  ) +
  guides(fill = guide_legend(nrow = 1, title = "Source"))
p
ggsave(file.path(output_dir, "Fig3F_source_tracker_rhizobia.pdf"),
       plot = p, width = 80, height = 60, units = "mm", dpi = 300)

write.csv(combined,
          file.path(output_dir, "Fig3F_source_tracker_rhizobia_proportions.csv"),
          row.names = FALSE)

cat("\n===== 绘图完成 =====\n")
# =============================================================================
# SourceTracker 三线表（仅 SSC 生态位为汇，带 Tukey HSD 字母）
# 排除 OFS 作为汇的结果
# =============================================================================
rm(list = ls())
library(dplyr)
library(tidyr)
library(stringr)
library(car)
library(multcomp)
library(multcompView)

setwd("E:/Github/Soil-legacy-effect-figures/")

source_dir <- "Fig3_FigS6_TableS5_TableS6/Fig3FG_TableS5_TableS6/Rhizobia/"
output_dir <- "Fig3_FigS6_TableS5_TableS6/Fig3FG_TableS5_TableS6/"

# 只保留 SSC 四个汇，OFS 作为汇排除
targets      <- c("RZ", "RH", "RT", "Nod")
target_names <- c("RZS", "RS", "RE", "NE")

# ----------------------------- 读取并合并 -----------------------------
all_raw <- list()
for (i in seq_along(targets)) {
  fp <- file.path(source_dir, paste0("sourceTracker_", targets[i], ".txt"))
  if (!file.exists(fp)) next
  dat <- read.table(fp, header = TRUE, row.names = 1, quote = "\t", check.names = FALSE)
  dat$Sample    <- rownames(dat)
  dat$Treatment <- str_extract(dat$Sample, "CK|M|NPK")
  dat$Target    <- target_names[i]
  all_raw[[targets[i]]] <- dat
}
all_raw <- bind_rows(all_raw)
all_raw$Treatment <- factor(all_raw$Treatment, levels = c("CK", "M", "NPK"))

source_cols <- setdiff(names(all_raw), c("Sample", "Treatment", "Target"))

# ----------------------------- 逐 Niche × Source 统计 -----------------------------
res_list <- list()

for (tgt in target_names) {
  dat_tgt <- all_raw %>% filter(Target == tgt)
  if (nrow(dat_tgt) == 0) next
  
  for (src in source_cols) {
    vals <- dat_tgt[[src]]
    trt  <- dat_tgt$Treatment
    
    mean_by_trt <- tapply(vals, trt, mean)
    if (all(mean_by_trt < 0.005, na.rm = TRUE)) next
    
    # 方差分析
    fit     <- aov(vals ~ trt)
    anova_p <- summary(fit)[[1]][["Pr(>F)"]][1]
    
    # Tukey HSD 两两比较 + 字母
    tuk <- TukeyHSD(fit)$trt
    pval_vec <- tuk[, "p adj"]
    names(pval_vec) <- rownames(tuk)
    
    letters_vec <- tryCatch({
      multcompLetters(pval_vec)$Letters
    }, error = function(e) {
      setNames(rep("a", 3), c("CK", "M", "NPK"))
    })
    
    means <- tapply(vals, trt, mean, na.rm = TRUE)
    sds   <- tapply(vals, trt, sd,   na.rm = TRUE)
    
    lCK  <- ifelse("CK"  %in% names(letters_vec), letters_vec["CK"],  "a")
    lM   <- ifelse("M"   %in% names(letters_vec), letters_vec["M"],   "a")
    lNPK <- ifelse("NPK" %in% names(letters_vec), letters_vec["NPK"], "a")
    
    ck_str  <- sprintf("%.3f ± %.3f %s", means["CK"],  sds["CK"],  lCK)
    m_str   <- sprintf("%.3f ± %.3f %s", means["M"],   sds["M"],   lM)
    npk_str <- sprintf("%.3f ± %.3f %s", means["NPK"], sds["NPK"], lNPK)
    
    res_list[[paste(tgt, src, sep = "_")]] <- data.frame(
      Niche       = tgt,
      Source      = src,
      CK          = ck_str,
      M           = m_str,
      NPK         = npk_str,
      ANOVA_P     = anova_p,
      stringsAsFactors = FALSE
    )
  }
}

res_df <- bind_rows(res_list)
res_df$P_adj <- p.adjust(res_df$ANOVA_P, method = "BH")
res_df$Sig   <- ifelse(res_df$P_adj < 0.001, "***",
                       ifelse(res_df$P_adj < 0.01,  "**",
                              ifelse(res_df$P_adj < 0.05,  "*", "ns")))

res_out <- res_df[, c("Niche", "Source", "CK", "M", "NPK", "P_adj", "Sig")]
res_out$Niche <- factor(res_out$Niche, levels = target_names)
res_out <- res_out[order(res_out$Niche, res_out$Source), ]
print(res_out)
write.csv(res_out,
          file.path(output_dir, "TableS5_source_tracker_rhizobia_letters.csv"),
          row.names = FALSE)
cat("已输出：", file.path(output_dir, "TableS5_source_tracker_rhizobia_letters.csv"), "\n")
