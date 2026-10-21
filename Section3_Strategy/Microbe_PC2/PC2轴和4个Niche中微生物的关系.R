# =============================================================================
# 用 4 个生态位（根区/根际/根内/根瘤）微生物指标解释 RES PC2（协作梯度）
# 检验假设：若 PC2 由共生伙伴调控，应与 AMF/根瘤菌群落指标显著相关
# 生态位代码：Z = Rootzone, RH = Rhizosphere, RT = Root, N = Nodule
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
out_dir <- "08_Figures/Section3_Strategy/Microbe_PC2"
tab_dir <- file.path(out_dir, "Tables")
dir.create(tab_dir, showWarnings = FALSE, recursive = TRUE)

# ============================================================
# 1. 读取 PC2 得分
# ============================================================
res_scores <- read_csv("08_Figures/Section3_Strategy/RES/RES_sample_scores.csv",
                       show_col_types = FALSE)

# ============================================================
# 2. 读取 AMF 与根瘤菌 ASV + 分类表，并保留 ASV 列
# ============================================================
amf_asv <- as.data.frame(read_csv("00_RawData/ASV_tables/AMF_ASV.csv",
                                  show_col_types = FALSE))
rhi_asv <- as.data.frame(read_csv("00_RawData/ASV_tables/Rhizobia_ASV.csv",
                                  show_col_types = FALSE))
amf_tax <- as.data.frame(read_csv("00_RawData/ASV_tables/AMF_tax.csv",
                                  show_col_types = FALSE))
rhi_tax <- as.data.frame(read_csv("00_RawData/ASV_tables/Rhizobia_tax.csv",
                                  show_col_types = FALSE))

group <- read.csv("00_RawData/Metadata/group.csv",
                  header = TRUE, row.names = 1)

# ★ 保留 ASV 列 + group 里的样本列
amf_asv <- amf_asv[, colnames(amf_asv) %in% c(rownames(group), "ASV"), drop = FALSE]
rhi_asv <- rhi_asv[, colnames(rhi_asv) %in% c(rownames(group), "ASV"), drop = FALSE]

cat("AMF ASV 表维度：", nrow(amf_asv), "x", ncol(amf_asv), "\n")
cat("Rhi ASV 表维度：", nrow(rhi_asv), "x", ncol(rhi_asv), "\n")

# ============================================================
# 3. 生态位定义
# ============================================================
niche_codes <- c("Z", "RH", "RT", "N")
niche_names <- c("Rootzone", "Rhizosphere", "Root", "Nodule")
names(niche_names) <- niche_codes

# ============================================================
# 4. 处理单个生态位：alpha / 属丰度 / PCoA
# ============================================================
process_niche <- function(nc, niche_label) {
  
  cat("\n========== 生态位 =", nc, "（", niche_label, "）==========\n", sep = "")
  
  # ---------- 4.1 alpha 多样性 ----------
  calc_alpha <- function(asv_df, nc) {
    sample_cols <- grep(paste0("\\.", nc, "\\."), colnames(asv_df), value = TRUE)
    cat(sprintf("  alpha: 匹配到 %d 个样本\n", length(sample_cols)))
    if (length(sample_cols) == 0) return(NULL)
    
    mat <- as.matrix(asv_df[, sample_cols, drop = FALSE])
    rownames(mat) <- asv_df$ASV
    
    data.frame(
      sample    = sample_cols,
      richness  = colSums(mat > 0),
      shannon   = vegan::diversity(t(mat), index = "shannon"),
      stringsAsFactors = FALSE
    )
  }
  
  # ---------- 4.2 关键属相对丰度 ----------
  calc_genus_rel <- function(asv_df, tax_df, nc, genus_name) {
    sample_cols <- grep(paste0("\\.", nc, "\\."), colnames(asv_df), value = TRUE)
    if (length(sample_cols) == 0) return(NULL)
    
    genus_col <- grep("enus", colnames(tax_df), ignore.case = TRUE, value = TRUE)[1]
    if (is.na(genus_col)) genus_col <- colnames(tax_df)[ncol(tax_df)]
    
    target_asvs <- tax_df$ASV[grep(genus_name, tax_df[[genus_col]],
                                   ignore.case = TRUE)]
    if (length(target_asvs) == 0) {
      return(data.frame(sample = sample_cols, rel_abund = 0,
                        stringsAsFactors = FALSE))
    }
    
    mat <- as.matrix(asv_df[, sample_cols, drop = FALSE])
    rownames(mat) <- asv_df$ASV
    target_mat <- mat[rownames(mat) %in% target_asvs, , drop = FALSE]
    if (nrow(target_mat) == 0) {
      return(data.frame(sample = sample_cols, rel_abund = 0,
                        stringsAsFactors = FALSE))
    }
    total <- colSums(mat)
    rel <- colSums(target_mat) / total * 100
    data.frame(sample = sample_cols, rel_abund = rel, stringsAsFactors = FALSE)
  }
  
  # ---------- 4.3 群落 PCoA ----------
  calc_pcoa <- function(asv_df, nc) {
    sample_cols <- grep(paste0("\\.", nc, "\\."), colnames(asv_df), value = TRUE)
    if (length(sample_cols) == 0) return(NULL)
    
    mat <- as.matrix(asv_df[, sample_cols, drop = FALSE])
    rownames(mat) <- asv_df$ASV
    mat <- mat[rowSums(mat) > 0, , drop = FALSE]
    if (nrow(mat) < 2) return(NULL)
    
    dist_mat <- vegdist(t(mat), method = "bray")
    pcoa <- tryCatch(cmdscale(dist_mat, k = 2, eig = TRUE),
                     error = function(e) NULL)
    if (is.null(pcoa)) return(NULL)
    
    data.frame(
      sample = sample_cols,
      PCoA1  = pcoa$points[, 1],
      PCoA2  = pcoa$points[, 2],
      stringsAsFactors = FALSE
    )
  }
  
  amf_a <- calc_alpha(amf_asv, nc)
  rhi_a <- calc_alpha(rhi_asv, nc)
  amf_p <- calc_pcoa(amf_asv, nc)
  rhi_p <- calc_pcoa(rhi_asv, nc)
  
  if (is.null(amf_a) && is.null(rhi_a) &&
      is.null(amf_p) && is.null(rhi_p)) {
    cat("  该生态位无数据，跳过\n")
    return(NULL)
  }
  
  # ---------- 4.4 组装为 data.frame ----------
  base_samples <- unique(c(
    if (!is.null(amf_a)) amf_a$sample else NULL,
    if (!is.null(rhi_a)) rhi_a$sample else NULL
  ))
  if (length(base_samples) == 0) {
    cat("  该生态位无可用的 alpha 多样性样本，跳过\n")
    return(NULL)
  }
  
  df <- data.frame(sample = base_samples, stringsAsFactors = FALSE)
  
  # ★ 修复：允许 new_name 与 old_name 不同
  add_col <- function(df, sub_df, new_name, old_name = new_name) {
    if (is.null(sub_df) || !old_name %in% colnames(sub_df)) {
      df[[new_name]] <- NA
      return(df)
    }
    df[[new_name]] <- sub_df[[old_name]][match(df$sample, sub_df$sample)]
    df
  }
  
  # alpha 多样性
  df <- add_col(df, amf_a, "AMF_richness", "richness")
  df <- add_col(df, amf_a, "AMF_shannon",  "shannon")
  df <- add_col(df, rhi_a, "Rhi_richness", "richness")
  df <- add_col(df, rhi_a, "Rhi_shannon",  "shannon")
  
  # PCoA
  df <- add_col(df, amf_p, "AMF_PCoA1", "PCoA1")
  df <- add_col(df, amf_p, "AMF_PCoA2", "PCoA2")
  df <- add_col(df, rhi_p, "Rhi_PCoA1", "PCoA1")
  df <- add_col(df, rhi_p, "Rhi_PCoA2", "PCoA2")
  
  # 关键属相对丰度
  amf_para <- calc_genus_rel(amf_asv, amf_tax, nc, "Paraglomus")
  amf_glom <- calc_genus_rel(amf_asv, amf_tax, nc, "Glomus")
  rhi_sino <- calc_genus_rel(rhi_asv, rhi_tax, nc, "Sinorhizobium")
  rhi_brad <- calc_genus_rel(rhi_asv, rhi_tax, nc, "Bradyrhizobium")
  rhi_pseu <- calc_genus_rel(rhi_asv, rhi_tax, nc, "Pseudolabrys")
  
  df <- add_col(df, amf_para, "AMF_Paraglomus",     "rel_abund")
  df <- add_col(df, amf_glom, "AMF_Glomus",         "rel_abund")
  df <- add_col(df, rhi_sino, "Rhi_Sinorhizobium",  "rel_abund")
  df <- add_col(df, rhi_brad, "Rhi_Bradyrhizobium", "rel_abund")
  df <- add_col(df, rhi_pseu, "Rhi_Pseudolabrys",   "rel_abund")
  
  # treatment 与 sample_key（转换 "CK.Z.1" → "CK_1"）
  df$treatment  <- sub("\\..*", "", df$sample)
  df$sample_key <- paste0(sub("\\..*", "", df$sample), "_",
                          sub(".*\\.", "", df$sample))
  df$Niche <- niche_label
  
  n_ind <- sum(grepl("^(AMF|Rhi)_", colnames(df)))
  cat(sprintf("  该生态位共 %d 个样本，%d 个微生物指标\n",
              nrow(df), n_ind))
  
  df
}

# ============================================================
# 5. 循环处理 4 个生态位
# ============================================================
niche_list <- list()
for (nc in niche_codes) {
  res <- tryCatch(process_niche(nc, niche_names[nc]),
                  error = function(e) {
                    cat("  处理出错：", conditionMessage(e), "\n")
                    NULL
                  })
  if (!is.null(res) && nrow(res) > 0) niche_list[[nc]] <- res
}

if (length(niche_list) == 0) stop("所有生态位都无数据，请检查 ASV 表列名。")

cat("\n成功处理的生态位：", paste(names(niche_list), collapse = ", "), "\n")

# ============================================================
# 6. PC2 与各生态位微生物指标相关（Pearson + BH）
#    每个生态位单独进行 BH 校正
# ============================================================
micro_vars <- c("AMF_richness", "AMF_shannon", "AMF_PCoA1", "AMF_PCoA2",
                "AMF_Paraglomus", "AMF_Glomus",
                "Rhi_richness", "Rhi_shannon", "Rhi_PCoA1", "Rhi_PCoA2",
                "Rhi_Sinorhizobium", "Rhi_Bradyrhizobium", "Rhi_Pseudolabrys")

micro_short <- c(
  "AMF_richness"       = "AMF richness",
  "AMF_shannon"        = "AMF Shannon",
  "AMF_PCoA1"          = "AMF PCoA1",
  "AMF_PCoA2"          = "AMF PCoA2",
  "AMF_Paraglomus"     = "Paraglomus",
  "AMF_Glomus"         = "Glomus",
  "Rhi_richness"       = "Rhizobia richness",
  "Rhi_shannon"        = "Rhizobia Shannon",
  "Rhi_PCoA1"          = "Rhizobia PCoA1",
  "Rhi_PCoA2"          = "Rhizobia PCoA2",
  "Rhi_Sinorhizobium"  = "Sinorhizobium",
  "Rhi_Bradyrhizobium" = "Bradyrhizobium",
  "Rhi_Pseudolabrys"   = "Pseudolabrys"
)

# PC2 样本侧键（"CK_1" 形式）
pc2_key <- res_scores %>%
  mutate(sample_key = paste0(sub("_.*", "", as.character(sample)), "_",
                             sub(".*_", "", as.character(sample)))) %>%
  select(sample, treatment, PC1, PC2, sample_key)

all_cor <- data.frame()
for (nc in names(niche_list)) {
  df_nc <- niche_list[[nc]]
  merged <- merge(pc2_key, df_nc, by = "sample_key", suffixes = c("", ".micro"))
  cat(sprintf("\n[%s] 与 PC2 合并后样本数：%d\n", niche_names[nc], nrow(merged)))
  
  tmp <- data.frame()
  for (mv in micro_vars) {
    if (!mv %in% colnames(merged)) next
    x <- merged[[mv]]
    if (all(is.na(x)) || length(unique(na.omit(x))) < 3) next
    if (sd(x, na.rm = TRUE) == 0) next
    
    ct <- suppressWarnings(cor.test(x, merged$PC2, method = "pearson"))
    tmp <- rbind(tmp, data.frame(
      Niche         = niche_names[nc],
      Niche_code    = nc,
      Microbe_var   = mv,
      Microbe_label = micro_short[mv],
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

write_csv(all_cor, file.path(tab_dir, "TableM1_PC2_vs_microbes_4Niches.csv"))
cat("\n=== PC2 vs 4 生态位微生物指标（Pearson + BH，按生态位分别校正）===\n")
print(all_cor[, c("Niche", "Microbe_label", "r", "p", "p_adj", "sig", "n")],
      row.names = FALSE)

# ============================================================
# 7. 条形图：4 生态位 × 各指标相关系数（按生态位分面）
# ============================================================
if (nrow(all_cor) > 0) {
  
  bar_df <- all_cor
  bar_df$Niche <- factor(bar_df$Niche, levels = niche_names)
  bar_df$Microbe_label <- factor(bar_df$Microbe_label,
                                 levels = rev(unname(micro_short)))
  bar_df$direction <- ifelse(bar_df$r >= 0, "Positive", "Negative")
  
  p_bar <- ggplot(bar_df, aes(x = Microbe_label, y = r, fill = direction)) +
    geom_col(width = 0.7, color = "black", linewidth = 0.2) +
    geom_hline(yintercept = 0, color = "black", linewidth = 0.3) +
    geom_text(aes(label = sig,
                  y = ifelse(r >= 0, r + 0.02, r - 0.02)),
              size = 6 / .pt, family = "sans", color = "black") +
    scale_fill_manual(values = c("Positive" = "#F08080", "Negative" = "#3162A0"),
                      guide = "none") +
    facet_grid(Niche ~ ., scales = "free_y", space = "free_y") +
    coord_flip() +
    labs(x = NULL, y = "Pearson r (PC2 vs microbial indicator)",
         title = "PC2 vs microbial indicators across four niches (Pearson + BH)") +
    theme_bw(base_size = 6, base_family = "sans") +
    theme(
      text              = element_text(size = 6, family = "sans", color = "black"),
      axis.text         = element_text(size = 6, family = "sans", color = "black"),
      axis.title        = element_text(size = 6, family = "sans", color = "black"),
      plot.title        = element_text(size = 6, family = "sans", color = "black",
                                       hjust = 0.5),
      strip.text        = element_text(size = 6, family = "sans", color = "black"),
      strip.background  = element_rect(fill = "grey92", color = "black", linewidth = 0.2),
      panel.grid        = element_blank(),
      panel.border      = element_rect(color = "black", fill = NA, linewidth = 0.3),
      axis.ticks        = element_line(color = "black", linewidth = 0.2),
      axis.ticks.length = unit(0.8, "mm"),
      plot.margin       = unit(c(2, 2, 2, 2), "mm")
    )
  p_bar
  ggsave(file.path(out_dir, "Fig_PC2_vs_microbes_bar_4Niches.pdf"),
         p_bar, width = 100, height = 130, units = "mm", dpi = 300, device = "pdf")
  cat("条形图已保存\n")
  
  # ============================================================
  # 8. 散点图：所有显著指标（按生态位分面）
  # ============================================================
  sig_df <- all_cor %>% filter(p_adj < 0.05)
  cat("\n显著指标数（p_adj < 0.05）：", nrow(sig_df), "\n")
  
  if (nrow(sig_df) > 0) {
    scatter_list <- list()
    for (i in seq_len(nrow(sig_df))) {
      nc  <- sig_df$Niche_code[i]
      mv  <- sig_df$Microbe_var[i]
      lbl <- sig_df$Microbe_label[i]
      niche_lbl <- sig_df$Niche[i]
      
      df_nc  <- niche_list[[nc]]
      merged <- merge(pc2_key, df_nc, by = "sample_key")
      
      p <- ggplot(merged, aes(x = .data[[mv]], y = PC2)) +
        geom_smooth(method = "lm", se = TRUE, color = "grey40",
                    linewidth = 0.3, alpha = 0.15) +
        geom_point(aes(fill = treatment), shape = 21, size = 2,
                   color = "black", stroke = 0.3) +
        scale_fill_manual(values = treat_colors) +
        labs(x = paste0(lbl, " (", niche_lbl, ")"),
             y = "PC2 (Collaboration gradient)") +
        theme_bw(base_size = 6, base_family = "sans") +
        theme(
          text              = element_text(size = 6, family = "sans", color = "black"),
          axis.text         = element_text(size = 6, family = "sans", color = "black"),
          axis.title        = element_text(size = 6, family = "sans", color = "black"),
          legend.position   = "none",
          panel.grid        = element_blank(),
          panel.border      = element_rect(color = "black", fill = NA, linewidth = 0.3),
          axis.ticks        = element_line(color = "black", linewidth = 0.2),
          axis.ticks.length = unit(0.8, "mm"),
          plot.margin       = unit(c(2, 2, 2, 2), "mm")
        )
      scatter_list[[i]] <- p
    }
    
    n_col <- min(3, length(scatter_list))
    p_scatter <- wrap_plots(scatter_list, ncol = n_col)
    ggsave(file.path(out_dir, "Fig_PC2_vs_microbes_scatter_4Niches.pdf"),
           p_scatter,
           width  = 55 * n_col,
           height = 55 * ceiling(length(scatter_list) / n_col),
           units = "mm", dpi = 300, device = "pdf")
    cat("散点图已保存（", length(scatter_list), "个显著指标）\n")
  } else {
    cat("无显著指标（p_adj < 0.05），跳过散点图\n")
  }
} else {
  cat("\nall_cor 为空，无相关结果，跳过绘图。\n")
}

# ============================================================
# 9. 汇总提示
# ============================================================
cat("\n===== 分析完成 =====\n")
cat("结果目录   :", out_dir, "\n")
cat("统计总表   : TableM1_PC2_vs_microbes_4Niches.csv\n")
cat("条形图     : Fig_PC2_vs_microbes_bar_4Niches.pdf\n")
if (exists("sig_df") && nrow(sig_df) > 0) {
  cat("散点图     : Fig_PC2_vs_microbes_scatter_4Niches.pdf\n")
}

# =============================================================================
# 9. 探索性散点图：未校正 P < 0.05 的指标
#    注：这些结果未经多重比较校正，仅作探索性呈现，不构成显著性主张
# =============================================================================
library(ggplot2)
library(patchwork)

sig_df <- all_cor %>% filter(p < 0.05)
sig_df <- sig_df[order(sig_df$p), ]

cat("\n未校正 P < 0.05 的指标数：", nrow(sig_df), "\n")
print(sig_df[, c("Niche", "Microbe_label", "r", "p", "p_adj")], row.names = FALSE)

if (nrow(sig_df) > 0) {
  
  scatter_list <- list()
  for (i in seq_len(nrow(sig_df))) {
    nc        <- sig_df$Niche_code[i]
    mv        <- sig_df$Microbe_var[i]
    lbl       <- sig_df$Microbe_label[i]
    niche_lbl <- sig_df$Niche[i]
    r_val     <- sig_df$r[i]
    p_val     <- sig_df$p[i]
    
    df_nc <- niche_list[[nc]]
    
    # ★ 关键修复：去掉 df_nc 中与 pc2_key 重名的列
    df_nc_clean <- df_nc[, setdiff(colnames(df_nc),
                                   c("sample", "treatment", "sample_key", "Niche")),
                         drop = FALSE]
    df_nc_clean$sample_key <- df_nc$sample_key
    
    merged <- merge(pc2_key, df_nc_clean, by = "sample_key")
    
    # 图上标注文本（明确标注未校正）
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
        x = paste0(lbl, " (", niche_lbl, ")"),
        y = "PC2 (Collaboration gradient)",
        title = sprintf("%s — %s", niche_lbl, lbl)
      ) +
      theme_bw(base_size = 6, base_family = "sans") +
      theme(
        text              = element_text(size = 6, family = "sans", color = "black"),
        axis.text         = element_text(size = 6, family = "sans", color = "black"),
        axis.title        = element_text(size = 6, family = "sans", color = "black"),
        plot.title        = element_text(size = 6, family = "sans", color = "black",
                                         hjust = 0.5),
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
  
  # ---- 拼图（3 列）----
  n_col <- min(3, length(scatter_list))
  p_scatter <- wrap_plots(scatter_list, ncol = n_col) +
    plot_annotation(
      caption = paste0(
        "Exploratory analysis; P values are uncorrected for multiple comparisons ",
        "(n = ", nrow(pc2_key), "). Results should be considered hypothesis-generating."
      ),
      theme = theme(
        plot.caption = element_text(size = 5, family = "sans",
                                    color = "grey30", hjust = 0)
      )
    )
  
  p_scatter
  
  # ---- 保存 PDF + PNG ----
  ggsave(file.path(out_dir, "FigS_PC2_vs_microbes_exploratory.pdf"),
         p_scatter,
         width  = 55 * n_col,
         height = 55 * ceiling(length(scatter_list) / n_col) + 12,
         units  = "mm", dpi = 300, device = "pdf")
  
  ggsave(file.path(out_dir, "FigS_PC2_vs_microbes_exploratory.png"),
         p_scatter,
         width  = 55 * n_col,
         height = 55 * ceiling(length(scatter_list) / n_col) + 12,
         units  = "mm", dpi = 300, bg = "white")
  
  cat("探索性散点图已保存（", length(scatter_list), "个指标）\n")
  
  # ---- 附带输出对应的统计表 ----
  write_csv(
    sig_df[, c("Niche", "Microbe_var", "Microbe_label", "r", "p", "p_adj", "n")],
    file.path(tab_dir, "TableS_Exploratory_nominally_significant.csv")
  )
  cat("探索性结果表：TableS_Exploratory_nominally_significant.csv\n")
  
} else {
  cat("未校正 P < 0.05 的指标为 0，跳过探索性散点图。\n")
}
