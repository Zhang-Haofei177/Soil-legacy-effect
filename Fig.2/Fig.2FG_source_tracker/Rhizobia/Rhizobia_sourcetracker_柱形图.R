# =============================================================================
# 每个迁移过程的柱形图（带误差棒和 Tukey 字母）
# 仅绘制指定的 7 条边，7 列分面，按指定顺序
# =============================================================================
rm(list = ls())
library(dplyr)
library(tidyr)
library(stringr)
library(ggplot2)
library(car)
library(multcomp)
library(multcompView)

setwd("E:/施肥类型的遗留效应")
source_dir <- "08_Figures/source tracker/Rhi_legacy/"
output_dir <- "08_Figures/source tracker/"

targets      <- c("RZ", "RH", "RT", "Nod")
target_names <- c("RZS", "RS", "RE", "NE")

# ----------------------------- 读取原始数据 -----------------------------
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
all_raw$Target    <- factor(all_raw$Target,    levels = target_names)

# ----------------------------- 指定的 7 条边 -----------------------------
edge_defs <- data.frame(
  From       = c("OFS", "RZS", "RS",  "RS", "RE", "RE", "NE"),
  To         = c("RZS", "RS",  "RZS", "RE", "RS", "NE", "RE"),
  Sink       = c("RZS", "RS",  "RZS", "RE", "RS", "NE", "RE"),
  Source_col = c("Original", "Rootzone", "Rhizosphere", "Rhizosphere",
                 "Root", "Root", "Nodule"),
  stringsAsFactors = FALSE
)
edge_defs$Edge <- paste(edge_defs$From, edge_defs$To, sep = " \u2192 ")

# 指定分面顺序
edge_order <- c("OFS \u2192 RZS", "RZS \u2192 RS", "RS \u2192 RZS",
                "RS \u2192 RE", "RE \u2192 RS", "RE \u2192 NE", "NE \u2192 RE")

# ----------------------------- 逐条边统计 -----------------------------
stat_list <- list()
for (i in seq_len(nrow(edge_defs))) {
  ed      <- edge_defs[i, ]
  dat_sub <- all_raw[all_raw$Target == ed$Sink, ]
  vals    <- dat_sub[[ed$Source_col]]
  trt     <- dat_sub$Treatment
  
  means <- tapply(vals, trt, mean, na.rm = TRUE)
  sds   <- tapply(vals, trt, sd,   na.rm = TRUE)
  
  fit <- aov(vals ~ trt)
  tuk <- TukeyHSD(fit)$trt
  pval_vec <- tuk[, "p adj"]
  names(pval_vec) <- rownames(tuk)
  
  letters_vec <- tryCatch({
    multcompLetters(pval_vec)$Letters
  }, error = function(e) {
    setNames(rep("a", 3), c("CK", "M", "NPK"))
  })
  
  stat_list[[i]] <- data.frame(
    Edge      = ed$Edge,
    Treatment = factor(c("CK", "M", "NPK"), levels = c("CK", "M", "NPK")),
    Mean      = as.numeric(means[c("CK", "M", "NPK")]),
    SD        = as.numeric(sds[c("CK", "M", "NPK")]),
    Letter    = as.character(letters_vec[c("CK", "M", "NPK")]),
    stringsAsFactors = FALSE
  )
}

stat_df <- bind_rows(stat_list)
stat_df$Edge <- factor(stat_df$Edge, levels = edge_order)

# 计算误差棒上下限
stat_df$ymin <- pmax((stat_df$Mean - stat_df$SD) * 100, 0)
stat_df$ymax <- (stat_df$Mean + stat_df$SD) * 100

# ----------------------------- 绘图 -----------------------------
p <- ggplot(stat_df, aes(x = Treatment, y = Mean * 100, fill = Treatment)) +
  geom_col(width = 0.65, color = "black", linewidth = 0.3) +
  geom_errorbar(aes(ymin = ymin, ymax = ymax),
                width = 0.2, linewidth = 0.35) +
  geom_text(aes(y = ymax, label = Letter),
            size = 2.8, fontface = "bold", vjust = -0.6) +
  facet_wrap(~ Edge, nrow = 1, scales = "fixed") +
  scale_fill_manual(values = c("CK"  = "#A6CEE3",
                               "M"   = "#B2DF8A",
                               "NPK" = "#FDBF6F")) +
  scale_y_continuous(expand = expansion(mult = c(0.02, 0.20))) +
  labs(x = NULL, y = "Proportion (%)") +
  theme_classic(base_size = 9) +
  theme(
    strip.text    = element_text(face = "bold", size = 8),
    axis.text.x   = element_text(size = 7, angle = 0),
    axis.text.y   = element_text(size = 7),
    axis.title.y  = element_text(size = 9),
    legend.position = "none",
    panel.border  = element_rect(fill = NA, color = "black", linewidth = 0.3)
  )
p
ggsave(file.path(output_dir, "SourceTracker_PerEdge_Barplot_7edges.pdf"),
       plot = p, width = 14, height = 3.5, device = "pdf")

write.csv(stat_df,
          file.path(output_dir, "SourceTracker_PerEdge_Stats_7edges.csv"),
          row.names = FALSE)

cat("完成：SourceTracker_PerEdge_Barplot_7edges.pdf\n")


# =============================================================================
# 每个迁移过程的柱形图（带误差棒和 Tukey 字母）
# 横轴：CK / M / NPK，纵轴：百分比
# 每个迁移过程单独一个分面，拼成大图
# =============================================================================
rm(list = ls())
library(dplyr)
library(tidyr)
library(stringr)
library(ggplot2)
library(car)
library(multcomp)
library(multcompView)

setwd("E:/施肥类型的遗留效应")
source_dir <- "08_Figures/source tracker/Rhi_legacy/"
output_dir <- "08_Figures/source tracker/"

targets      <- c("RZ", "RH", "RT", "Nod")
target_names <- c("RZS", "RS", "RE", "NE")

# ----------------------------- 读取原始数据 -----------------------------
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
all_raw$Target    <- factor(all_raw$Target,    levels = target_names)

# ----------------------------- 源名映射 -----------------------------
niche_to_source_name <- c(
  "OFS" = "Original",
  "RZS" = "Rootzone",
  "RS"  = "Rhizosphere",
  "RE"  = "Root",
  "NE"  = "Nodule"
)

# ----------------------------- 定义所有迁移过程 -----------------------------
edge_defs <- data.frame(
  From = c("OFS", "RS", "RE", "NE",
           "OFS", "RZS", "RE", "NE",
           "OFS", "RZS", "RS", "NE",
           "RZS", "RS", "RE"),
  To   = c("RZS", "RZS", "RZS", "RZS",
           "RS", "RS", "RS", "RS",
           "RE", "RE", "RE", "RE",
           "NE", "NE", "NE"),
  stringsAsFactors = FALSE
)
edge_defs$Source_col <- niche_to_source_name[edge_defs$From]
edge_defs$Sink       <- edge_defs$To

# ----------------------------- 逐条边统计 -----------------------------
stat_list <- list()
for (i in seq_len(nrow(edge_defs))) {
  ed      <- edge_defs[i, ]
  dat_sub <- all_raw[all_raw$Target == ed$Sink, ]
  vals    <- dat_sub[[ed$Source_col]]
  trt     <- dat_sub$Treatment
  
  means <- tapply(vals, trt, mean, na.rm = TRUE)
  sds   <- tapply(vals, trt, sd,   na.rm = TRUE)
  
  fit <- aov(vals ~ trt)
  tuk <- TukeyHSD(fit)$trt
  pval_vec <- tuk[, "p adj"]
  names(pval_vec) <- rownames(tuk)
  
  letters_vec <- tryCatch({
    multcompLetters(pval_vec)$Letters
  }, error = function(e) {
    setNames(rep("a", 3), c("CK", "M", "NPK"))
  })
  
  stat_list[[i]] <- data.frame(
    From      = ed$From,
    To        = ed$To,
    Treatment = factor(c("CK", "M", "NPK"), levels = c("CK", "M", "NPK")),
    Mean      = as.numeric(means[c("CK", "M", "NPK")]),
    SD        = as.numeric(sds[c("CK", "M", "NPK")]),
    Letter    = as.character(letters_vec[c("CK", "M", "NPK")]),
    stringsAsFactors = FALSE
  )
}

stat_df <- bind_rows(stat_list)

# ----------------------------- 构造分面标签并排序 -----------------------------
stat_df$Edge <- paste(stat_df$From, stat_df$To, sep = " \u2192 ")
edge_order <- c(
  "OFS \u2192 RZS", "RS \u2192 RZS", "RE \u2192 RZS", "NE \u2192 RZS",
  "OFS \u2192 RS",  "RZS \u2192 RS", "RE \u2192 RS",  "NE \u2192 RS",
  "OFS \u2192 RE",  "RZS \u2192 RE", "RS \u2192 RE",  "NE \u2192 RE",
  "RZS \u2192 NE",  "RS \u2192 NE",  "RE \u2192 NE"
)
stat_df$Edge <- factor(stat_df$Edge, levels = edge_order)

# ----------------------------- 计算误差棒上下限 -----------------------------
stat_df$ymin <- pmax((stat_df$Mean - stat_df$SD) * 100, 0)
stat_df$ymax <- (stat_df$Mean + stat_df$SD) * 100

# ----------------------------- 绘图 -----------------------------
p <- ggplot(stat_df, aes(x = Treatment, y = Mean * 100, fill = Treatment)) +
  geom_col(width = 0.65, color = "black", linewidth = 0.3) +
  geom_errorbar(aes(ymin = ymin, ymax = ymax),
                width = 0.2, linewidth = 0.35) +
  geom_text(aes(y = ymax, label = Letter),
            size = 2.8, fontface = "bold", vjust = -0.6) +
  facet_wrap(~ Edge, ncol = 4, scales = "free_y") +
  scale_fill_manual(values = c("CK"  = "#305F98",
                               "M"   = "#43B49F",
                               "NPK" = "#E47D7C")) +
  scale_y_continuous(expand = expansion(mult = c(0.02, 0.18))) +
  labs(x = NULL, y = "Proportion (%)") +
  theme_classic(base_size = 9) +
  theme(
    strip.text    = element_text(face = "bold", size = 8),
    axis.text.x   = element_text(size = 7),
    axis.text.y   = element_text(size = 7),
    axis.title.y  = element_text(size = 9),
    legend.position = "none",
    panel.border  = element_rect(fill = NA, color = "black", linewidth = 0.3)
  )
p
ggsave(file.path(output_dir, "SourceTracker_PerEdge_Barplot_Rhizobia.pdf"),
       plot = p, width = 10, height = 8, device = "pdf")
ggsave(file.path(output_dir, "SourceTracker_PerEdge_Barplot_Rhizobia.pdf"),
       plot = p, width = 10, height = 8, device = "pdf")

write.csv(stat_df,
          file.path(output_dir, "SourceTracker_PerEdge_Stats_Rhizobia.csv"),
          row.names = FALSE)

cat("每个迁移过程的柱形图已保存\n")

##############################