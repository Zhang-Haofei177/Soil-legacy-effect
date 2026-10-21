# =============================================================================
# 用微生物指标解释 RES PC2（协作梯度）
# 假设：PC2 与共生伙伴群落指标显著相关
# =============================================================================

rm(list = ls())

library(readr)
library(dplyr)
library(tidyr)
library(ggplot2)
library(vegan)

setwd("E:/施肥类型的遗留效应")

treat_colors <- c("CK" = "#3162A0", "M" = "#3FBDA7", "NPK" = "#F08080")

out_dir <- "08_Figures/Section3_Strategy/Microbe_PC2"
tab_dir <- file.path(out_dir, "Tables")
dir.create(tab_dir, showWarnings = FALSE, recursive = TRUE)

# ============================================================
# 1. 读取 PC2 得分
# ============================================================
res_scores <- read_csv("08_Figures/Section3_Strategy/RES/RES_sample_scores.csv",
                       show_col_types = FALSE)

# ============================================================
# 2. 读取 AMF 与根瘤菌 ASV + 分类表
# ============================================================
amf_asv <- as.data.frame(read_csv("00_RawData/ASV_tables/AMF_ASV.csv",
                                  show_col_types = FALSE))
rhi_asv <- as.data.frame(read_csv("00_RawData/ASV_tables/Rhizobia_ASV.csv",
                                  show_col_types = FALSE))
amf_tax <- as.data.frame(read_csv("00_RawData/ASV_tables/AMF_tax.csv",
                                  show_col_types = FALSE))
rhi_tax <- as.data.frame(read_csv("00_RawData/ASV_tables/Rhizobia_tax.csv",
                                  show_col_types = FALSE))

# ============================================================
# 3. 计算微生物指标（按样本）
# ============================================================
# 目标生态位：N（根瘤）为主；可改为 "RH" 做稳健性检验
niche_target <- "N"

# ---- 3.1 α多样性（richness、Shannon）----
calc_alpha <- function(asv_df, niche) {
  sample_cols <- grep(paste0("\\.", niche, "\\."), colnames(asv_df), value = TRUE)
  mat <- as.matrix(asv_df[, sample_cols])
  rownames(mat) <- asv_df$ASV
  alpha <- data.frame(
    sample    = sample_cols,
    richness  = colSums(mat > 0),
    shannon   = vegan::diversity(t(mat), index = "shannon"),
    stringsAsFactors = FALSE
  )
  alpha$treatment <- sub("\\..*", "", alpha$sample)
  alpha
}

amf_alpha <- calc_alpha(amf_asv, niche_target)
rhi_alpha <- calc_alpha(rhi_asv, niche_target)

# ---- 3.2 关键属相对丰度 ----
calc_genus_rel <- function(asv_df, tax_df, niche, genus_name) {
  sample_cols <- grep(paste0("\\.", niche, "\\."), colnames(asv_df), value = TRUE)
  
  # 找 genus 列
  genus_col <- grep("enus", colnames(tax_df), ignore.case = TRUE, value = TRUE)[1]
  if (is.na(genus_col)) genus_col <- colnames(tax_df)[ncol(tax_df)]
  
  # 找目标属的 ASV
  target_asvs <- tax_df$ASV[grep(genus_name, tax_df[[genus_col]],
                                 ignore.case = TRUE)]
  if (length(target_asvs) == 0) {
    return(data.frame(sample = sample_cols,
                      rel_abund = 0,
                      treatment = sub("\\..*", "", sample_cols)))
  }
  
  # 计算相对丰度
  mat <- as.matrix(asv_df[, sample_cols])
  rownames(mat) <- asv_df$ASV
  target_mat <- mat[rownames(mat) %in% target_asvs, , drop = FALSE]
  total <- colSums(mat)
  rel <- colSums(target_mat) / total * 100
  
  data.frame(
    sample    = sample_cols,
    rel_abund = rel,
    treatment = sub("\\..*", "", sample_cols),
    stringsAsFactors = FALSE
  )
}

# AMF 关键属
amf_paraglomus <- calc_genus_rel(amf_asv, amf_tax, niche_target, "Paraglomus")
amf_glomus     <- calc_genus_rel(amf_asv, amf_tax, niche_target, "Glomus")

# 根瘤菌关键属
rhi_sino  <- calc_genus_rel(rhi_asv, rhi_tax, niche_target, "Sinorhizobium")
rhi_brady <- calc_genus_rel(rhi_asv, rhi_tax, niche_target, "Bradyrhizobium")
rhi_pseudo <- calc_genus_rel(rhi_asv, rhi_tax, niche_target, "Pseudolabrys")

# ---- 3.3 群落 PCoA 第一轴 ----
calc_pcoa1 <- function(asv_df, niche) {
  sample_cols <- grep(paste0("\\.", niche, "\\."), colnames(asv_df), value = TRUE)
  mat <- as.matrix(asv_df[, sample_cols])
  rownames(mat) <- asv_df$ASV
  mat <- mat[rowSums(mat) > 0, ]
  dist_mat <- vegdist(t(mat), method = "bray")
  pcoa <- cmdscale(dist_mat, k = 2, eig = TRUE)
  data.frame(
    sample    = sample_cols,
    PCoA1     = pcoa$points[, 1],
    PCoA2     = pcoa$points[, 2],
    treatment = sub("\\..*", "", sample_cols),
    stringsAsFactors = FALSE
  )
}

amf_pcoa <- calc_pcoa1(amf_asv, niche_target)
rhi_pcoa <- calc_pcoa1(rhi_asv, niche_target)

# ============================================================
# 4. 合并所有微生物指标到一张表
# ============================================================
micro_all <- data.frame(
  sample    = amf_alpha$sample,
  treatment = amf_alpha$treatment,
  AMF_richness   = amf_alpha$richness,
  AMF_shannon    = amf_alpha$shannon,
  AMF_PCoA1      = amf_pcoa$PCoA1,
  AMF_PCoA2      = amf_pcoa$PCoA2,
  AMF_Paraglomus = amf_paraglomus$rel_abund,
  AMF_Glomus     = amf_glomus$rel_abund,
  Rhi_richness   = rhi_alpha$richness,
  Rhi_shannon    = rhi_alpha$shannon,
  Rhi_PCoA1      = rhi_pcoa$PCoA1,
  Rhi_PCoA2      = rhi_pcoa$PCoA2,
  Rhi_Sinorhizobium  = rhi_sino$rel_abund,
  Rhi_Bradyrhizobium = rhi_brady$rel_abund,
  Rhi_Pseudolabrys   = rhi_pseudo$rel_abund,
  stringsAsFactors = FALSE
)
head(micro_all)
head(res_scores)
# ============================================================
# 5. 与 PC2 配对（按 treatment + rep 解析后合并）
# ============================================================

# ---- 解析 res_scores："NPK_1" → treatment=NPK, rep=1 ----
res_scores_key <- res_scores %>%
  mutate(
    treatment_key = sub("_.*", "", as.character(sample)),
    rep_key       = sub(".*_", "", as.character(sample))
  )

# ---- 解析 micro_all："CK.N.1" → treatment=CK, rep=1 ----
micro_all_key <- micro_all %>%
  mutate(
    treatment_key = sub("\\..*", "", as.character(sample)),
    rep_key       = sub(".*\\.", "", as.character(sample))
  )

# ---- 诊断 ----
cat("\n=== Key 解析诊断 ===\n")
cat("res_scores_key:\n"); print(head(res_scores_key[, c("sample", "treatment_key", "rep_key")]))
cat("\nmicro_all_key:\n"); print(head(micro_all_key[, c("sample", "treatment_key", "rep_key")]))
cat("\nres treatment_key 分布:\n"); print(table(res_scores_key$treatment_key))
cat("micro treatment_key 分布:\n"); print(table(micro_all_key$treatment_key))

# ---- 合并 ----
merged <- merge(
  res_scores_key[, c("sample", "treatment", "PC1", "PC2",
                     "treatment_key", "rep_key")],
  micro_all_key[, c("treatment_key", "rep_key",
                    "AMF_richness", "AMF_shannon", "AMF_PCoA1", "AMF_PCoA2",
                    "AMF_Paraglomus", "AMF_Glomus",
                    "Rhi_richness", "Rhi_shannon", "Rhi_PCoA1", "Rhi_PCoA2",
                    "Rhi_Sinorhizobium", "Rhi_Bradyrhizobium", "Rhi_Pseudolabrys")],
  by = c("treatment_key", "rep_key")
)

cat("\n合并后样本数:", nrow(merged), "\n")
print(table(merged$treatment))

# ============================================================
# 6. Pearson 相关 + BH 校正
# ============================================================
micro_vars <- c(
  "AMF_richness", "AMF_shannon", "AMF_PCoA1", "AMF_PCoA2",
  "AMF_Paraglomus", "AMF_Glomus",
  "Rhi_richness", "Rhi_shannon", "Rhi_PCoA1", "Rhi_PCoA2",
  "Rhi_Sinorhizobium", "Rhi_Bradyrhizobium", "Rhi_Pseudolabrys"
)

micro_labels <- c(
  "AMF_richness"       = "AMF richness (N)",
  "AMF_shannon"        = "AMF Shannon (N)",
  "AMF_PCoA1"          = "AMF community PCoA1 (N)",
  "AMF_PCoA2"          = "AMF community PCoA2 (N)",
  "AMF_Paraglomus"     = "Paraglomus rel. abund. (N)",
  "AMF_Glomus"         = "Glomus rel. abund. (N)",
  "Rhi_richness"       = "Rhizobia richness (N)",
  "Rhi_shannon"        = "Rhizobia Shannon (N)",
  "Rhi_PCoA1"          = "Rhizobia community PCoA1 (N)",
  "Rhi_PCoA2"          = "Rhizobia community PCoA2 (N)",
  "Rhi_Sinorhizobium"  = "Sinorhizobium rel. abund. (N)",
  "Rhi_Bradyrhizobium" = "Bradyrhizobium rel. abund. (N)",
  "Rhi_Pseudolabrys"   = "Pseudolabrys rel. abund. (N)"
)

cor_results <- data.frame()
for (mv in micro_vars) {
  ct <- suppressWarnings(cor.test(merged[[mv]], merged$PC2,
                                  method = "pearson"))
  cor_results <- rbind(cor_results, data.frame(
    Microbe_var = micro_labels[mv],
    r = round(ct$estimate, 3),
    p = ct$p.value,
    n = nrow(merged),
    stringsAsFactors = FALSE
  ))
}
cor_results$p_adj <- p.adjust(cor_results$p, method = "BH")
cor_results$sig <- ifelse(cor_results$p_adj < 0.001, "***",
                          ifelse(cor_results$p_adj < 0.01, "**",
                                 ifelse(cor_results$p_adj < 0.05, "*", "")))

cor_results <- cor_results[order(cor_results$p_adj), ]
write_csv(cor_results, file.path(tab_dir, "TableM1_PC2_vs_microbes.csv"))

cat("\n=== PC2 vs 微生物指标（Pearson + BH）===\n")
print(cor_results, row.names = FALSE)

# ============================================================
# 7. 散点图（显著指标）
# ============================================================
sig_vars <- cor_results$Microbe_var[cor_results$p_adj < 0.1]
sig_vars_map <- micro_vars[match(sig_vars, micro_labels)]

plot_scatter <- function(var, label) {
  ggplot(merged, aes(x = .data[[var]], y = PC2)) +
    geom_smooth(method = "lm", se = TRUE, color = "grey40",
                linewidth = 0.3, alpha = 0.15) +
    geom_point(aes(fill = treatment), shape = 21, size = 2.2,
               color = "black", stroke = 0.3) +
    scale_fill_manual(values = treat_colors) +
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

library(patchwork)
plot_list <- lapply(seq_along(sig_vars_map), function(i) {
  plot_scatter(sig_vars_map[i], sig_vars[i])
})
p_all
if (length(plot_list) > 0) {
  p_all <- wrap_plots(plot_list, ncol = min(3, length(plot_list)))
  ggsave(file.path(out_dir, "Fig_PC2_vs_microbes.pdf"),
         p_all, width = 160, height = 60 * ceiling(length(plot_list) / 3),
         units = "mm", dpi = 300)
}

cat("\n结果保存在:", out_dir, "\n")
