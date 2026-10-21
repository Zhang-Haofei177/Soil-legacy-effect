# =============================================================================
# 用根际（RH）微生物指标解释 RES PC2（协作梯度）
# 理由：N 生态位中 Sinorhizobium >99%、AMF 经严格筛选，群落变异太小
#       RH 是共生招募的活跃界面，群落变异大，更适合检验 PC2 的驱动因子
# =============================================================================

rm(list = ls())

library(readr)
library(dplyr)
library(tidyr)
library(ggplot2)
library(vegan)
library(patchwork)

setwd("E:/施肥类型的遗留效应")

treat_colors <- c("CK" = "#3162A0", "M" = "#3FBDA7", "NPK" = "#F08080")
out_dir <- "08_Figures/Section3_Strategy/Microbe_PC2_RH"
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
# 3. 计算微生物指标（目标生态位：RH）
# ============================================================
niche_target <- "RH"

cat("\n========== 生态位 =", niche_target, "==========\n")

# ---- 3.1 α 多样性 ----
calc_alpha <- function(asv_df, niche) {
  sample_cols <- grep(paste0("\\.", niche, "\\."), colnames(asv_df), value = TRUE)
  cat(sprintf("  niche=%s 匹配到 %d 个样本\n", niche, length(sample_cols)))
  if (length(sample_cols) == 0) return(NULL)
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
  if (length(sample_cols) == 0) return(NULL)
  
  genus_col <- grep("enus", colnames(tax_df), ignore.case = TRUE, value = TRUE)[1]
  if (is.na(genus_col)) genus_col <- colnames(tax_df)[ncol(tax_df)]
  
  target_asvs <- tax_df$ASV[grep(genus_name, tax_df[[genus_col]],
                                 ignore.case = TRUE)]
  if (length(target_asvs) == 0) {
    return(data.frame(sample = sample_cols, rel_abund = 0,
                      treatment = sub("\\..*", "", sample_cols)))
  }
  
  mat <- as.matrix(asv_df[, sample_cols])
  rownames(mat) <- asv_df$ASV
  target_mat <- mat[rownames(mat) %in% target_asvs, , drop = FALSE]
  total <- colSums(mat)
  rel <- colSums(target_mat) / total * 100
  
  data.frame(sample = sample_cols, rel_abund = rel,
             treatment = sub("\\..*", "", sample_cols),
             stringsAsFactors = FALSE)
}

amf_paraglomus <- calc_genus_rel(amf_asv, amf_tax, niche_target, "Paraglomus")
amf_glomus     <- calc_genus_rel(amf_asv, amf_tax, niche_target, "Glomus")
rhi_sino       <- calc_genus_rel(rhi_asv, rhi_tax, niche_target, "Sinorhizobium")
rhi_brady      <- calc_genus_rel(rhi_asv, rhi_tax, niche_target, "Bradyrhizobium")
rhi_pseudo     <- calc_genus_rel(rhi_asv, rhi_tax, niche_target, "Pseudolabrys")

# ---- 3.3 群落 PCoA 第一、二轴 ----
calc_pcoa <- function(asv_df, niche) {
  sample_cols <- grep(paste0("\\.", niche, "\\."), colnames(asv_df), value = TRUE)
  if (length(sample_cols) == 0) return(NULL)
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

amf_pcoa <- calc_pcoa(amf_asv, niche_target)
rhi_pcoa <- calc_pcoa(rhi_asv, niche_target)

# ============================================================
# 4. 合并微生物指标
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

# ============================================================
# 5. 解析 key 后合并
# ============================================================
res_scores_key <- res_scores %>%
  mutate(treatment_key = sub("_.*", "", as.character(sample)),
         rep_key       = sub(".*_", "", as.character(sample)))

micro_all_key <- micro_all %>%
  mutate(treatment_key = sub("\\..*", "", as.character(sample)),
         rep_key       = sub(".*\\.", "", as.character(sample)))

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
  "AMF_richness"       = "AMF richness (RH)",
  "AMF_shannon"        = "AMF Shannon (RH)",
  "AMF_PCoA1"          = "AMF community PCoA1 (RH)",
  "AMF_PCoA2"          = "AMF community PCoA2 (RH)",
  "AMF_Paraglomus"     = "Paraglomus rel. abund. (RH)",
  "AMF_Glomus"         = "Glomus rel. abund. (RH)",
  "Rhi_richness"       = "Rhizobia richness (RH)",
  "Rhi_shannon"        = "Rhizobia Shannon (RH)",
  "Rhi_PCoA1"          = "Rhizobia community PCoA1 (RH)",
  "Rhi_PCoA2"          = "Rhizobia community PCoA2 (RH)",
  "Rhi_Sinorhizobium"  = "Sinorhizobium rel. abund. (RH)",
  "Rhi_Bradyrhizobium" = "Bradyrhizobium rel. abund. (RH)",
  "Rhi_Pseudolabrys"   = "Pseudolabrys rel. abund. (RH)"
)

cor_results <- data.frame()
for (mv in micro_vars) {
  x <- merged[[mv]]
  if (length(unique(x)) < 3) next
  ct <- suppressWarnings(cor.test(x, merged$PC2, method = "pearson"))
  cor_results <- rbind(cor_results, data.frame(
    Microbe_var = micro_labels[mv],
    Microbe_key = mv,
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
write_csv(cor_results, file.path(tab_dir, "TableM1_RH_PC2_vs_microbes.csv"))

cat("\n=== PC2 vs 根际微生物指标（Pearson + BH）===\n")
print(cor_results[, c("Microbe_var", "r", "p", "p_adj", "sig")], row.names = FALSE)

# ============================================================
# 7. 画图
# ============================================================

# ---- 7.1 条形图：所有指标的相关系数（必输出） ----
cor_bar <- cor_results
cor_bar$Microbe_var <- factor(cor_bar$Microbe_var,
                              levels = cor_bar$Microbe_var[order(cor_bar$r)])
cor_bar$direction <- ifelse(cor_bar$r >= 0, "Positive", "Negative")

p_bar <- ggplot(cor_bar, aes(x = Microbe_var, y = r, fill = direction)) +
  geom_col(width = 0.7, color = "black", linewidth = 0.2) +
  geom_hline(yintercept = 0, color = "black", linewidth = 0.3) +
  geom_text(aes(label = sig,
                y = ifelse(r >= 0, r + 0.02, r - 0.02)),
            size = 6 / .pt, family = "sans", color = "black") +
  scale_fill_manual(values = c("Positive" = "#F08080", "Negative" = "#3162A0"),
                    guide = "none") +
  coord_flip() +
  labs(x = NULL, y = "Pearson r (PC2 vs microbial indicator)",
       title = "PC2 vs rhizosphere microbial indicators (Pearson + BH)") +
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
p_bar
ggsave(file.path(out_dir, "Fig_RH_PC2_vs_microbes_bar.pdf"),
       p_bar, width = 90, height = 75, units = "mm", dpi = 300)
cat("条形图已保存\n")

# ---- 7.2 散点图：显著指标（若有） ----
sig_idx <- which(cor_results$p_adj < 0.05)
if (length(sig_idx) > 0) {
  sig_vars <- cor_results$Microbe_key[sig_idx]
  sig_labels <- cor_results$Microbe_var[sig_idx]
  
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
  
  plot_list <- lapply(seq_along(sig_vars), function(i) {
    plot_scatter(sig_vars[i], sig_labels[i])
  })
  
  p_scatter <- wrap_plots(plot_list, ncol = min(3, length(plot_list)))
  ggsave(file.path(out_dir, "Fig_RH_PC2_vs_microbes_scatter.pdf"),
         p_scatter,
         width  = 55 * min(3, length(plot_list)),
         height = 55 * ceiling(length(plot_list) / 3),
         units = "mm", dpi = 300)
  cat("散点图已保存（", length(sig_vars), "个显著指标）\n")
} else {
  cat("无显著指标（p_adj < 0.05），跳过散点图\n")
}

cat("\n结果保存在:", out_dir, "\n")
