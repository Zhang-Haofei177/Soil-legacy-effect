# =============================================================================
# PC1（保守梯度）阳性对照：
#   - PC1 × 4 生态位微生物指标（AMF + 根瘤菌）
#   - PC1 × 4 生态位网络拓扑指标
# 目的：验证 PC1 是否与共生伙伴的群落/网络结构显著相关（预期：显著）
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

out_dir <- "08_Figures/Section3_Strategy/Microbe_PC1"
tab_dir <- file.path(out_dir, "Tables")
dir.create(tab_dir, showWarnings = FALSE, recursive = TRUE)

# ============================================================
# 1. 读取 PC1 得分
# ============================================================
res_scores <- read_csv("08_Figures/Section3_Strategy/RES/RES_sample_scores.csv",
                       show_col_types = FALSE)

pc_key <- res_scores %>%
  mutate(sample_key = paste0(sub("_.*", "", as.character(sample)), "_",
                             sub(".*_", "", as.character(sample)))) %>%
  select(sample, treatment, PC1, PC2, sample_key)

# ============================================================
# 2. 读取 ASV + 分类表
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

amf_asv <- amf_asv[, colnames(amf_asv) %in% c(rownames(group), "ASV"), drop = FALSE]
rhi_asv <- rhi_asv[, colnames(rhi_asv) %in% c(rownames(group), "ASV"), drop = FALSE]

# ============================================================
# 3. 生态位
# ============================================================
niche_codes <- c("Z", "RH", "RT", "N")
niche_names <- c("Rootzone", "Rhizosphere", "Root", "Nodule")
names(niche_names) <- niche_codes

# ============================================================
# 4. 处理单个生态位的微生物指标
# ============================================================
process_niche <- function(nc, niche_label) {
  
  cat("\n========== 生态位 =", nc, "（", niche_label, "）==========\n", sep = "")
  
  calc_alpha <- function(asv_df, nc) {
    sample_cols <- grep(paste0("\\.", nc, "\\."), colnames(asv_df), value = TRUE)
    cat(sprintf("  alpha: 匹配到 %d 个样本\n", length(sample_cols)))
    if (length(sample_cols) == 0) return(NULL)
    mat <- as.matrix(asv_df[, sample_cols, drop = FALSE])
    rownames(mat) <- asv_df$ASV
    data.frame(
      sample = sample_cols,
      richness = colSums(mat > 0),
      shannon = vegan::diversity(t(mat), index = "shannon"),
      stringsAsFactors = FALSE
    )
  }
  
  calc_genus_rel <- function(asv_df, tax_df, nc, genus_name) {
    sample_cols <- grep(paste0("\\.", nc, "\\."), colnames(asv_df), value = TRUE)
    if (length(sample_cols) == 0) return(NULL)
    genus_col <- grep("enus", colnames(tax_df), ignore.case = TRUE, value = TRUE)[1]
    if (is.na(genus_col)) genus_col <- colnames(tax_df)[ncol(tax_df)]
    target_asvs <- tax_df$ASV[grep(genus_name, tax_df[[genus_col]], ignore.case = TRUE)]
    if (length(target_asvs) == 0) {
      return(data.frame(sample = sample_cols, rel_abund = 0, stringsAsFactors = FALSE))
    }
    mat <- as.matrix(asv_df[, sample_cols, drop = FALSE])
    rownames(mat) <- asv_df$ASV
    target_mat <- mat[rownames(mat) %in% target_asvs, , drop = FALSE]
    if (nrow(target_mat) == 0) {
      return(data.frame(sample = sample_cols, rel_abund = 0, stringsAsFactors = FALSE))
    }
    total <- colSums(mat)
    rel <- colSums(target_mat) / total * 100
    data.frame(sample = sample_cols, rel_abund = rel, stringsAsFactors = FALSE)
  }
  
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
    data.frame(sample = sample_cols,
               PCoA1 = pcoa$points[, 1],
               PCoA2 = pcoa$points[, 2],
               stringsAsFactors = FALSE)
  }
  
  amf_a <- calc_alpha(amf_asv, nc)
  rhi_a <- calc_alpha(rhi_asv, nc)
  amf_p <- calc_pcoa(amf_asv, nc)
  rhi_p <- calc_pcoa(rhi_asv, nc)
  
  if (is.null(amf_a) && is.null(rhi_a) && is.null(amf_p) && is.null(rhi_p)) {
    cat("  该生态位无数据，跳过\n")
    return(NULL)
  }
  
  base_samples <- unique(c(if (!is.null(amf_a)) amf_a$sample else NULL,
                           if (!is.null(rhi_a)) rhi_a$sample else NULL))
  if (length(base_samples) == 0) return(NULL)
  
  df <- data.frame(sample = base_samples, stringsAsFactors = FALSE)
  
  add_col <- function(df, sub_df, new_name, old_name = new_name) {
    if (is.null(sub_df) || !old_name %in% colnames(sub_df)) {
      df[[new_name]] <- NA
      return(df)
    }
    df[[new_name]] <- sub_df[[old_name]][match(df$sample, sub_df$sample)]
    df
  }
  
  df <- add_col(df, amf_a, "AMF_richness", "richness")
  df <- add_col(df, amf_a, "AMF_shannon",  "shannon")
  df <- add_col(df, rhi_a, "Rhi_richness", "richness")
  df <- add_col(df, rhi_a, "Rhi_shannon",  "shannon")
  
  df <- add_col(df, amf_p, "AMF_PCoA1", "PCoA1")
  df <- add_col(df, amf_p, "AMF_PCoA2", "PCoA2")
  df <- add_col(df, rhi_p, "Rhi_PCoA1", "PCoA1")
  df <- add_col(df, rhi_p, "Rhi_PCoA2", "PCoA2")
  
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
  
  df$treatment  <- sub("\\..*", "", df$sample)
  df$sample_key <- paste0(sub("\\..*", "", df$sample), "_",
                          sub(".*\\.", "", df$sample))
  df$Niche <- niche_label
  
  df
}

niche_list <- list()
for (nc in niche_codes) {
  res <- tryCatch(process_niche(nc, niche_names[nc]),
                  error = function(e) { cat("  处理出错：", conditionMessage(e), "\n"); NULL })
  if (!is.null(res) && nrow(res) > 0) niche_list[[nc]] <- res
}

# ============================================================
# 5. PC1 × 微生物指标（4 生态位，分生态位 BH）
# ============================================================
micro_vars <- c("AMF_richness", "AMF_shannon", "AMF_PCoA1", "AMF_PCoA2",
                "AMF_Paraglomus", "AMF_Glomus",
                "Rhi_richness", "Rhi_shannon", "Rhi_PCoA1", "Rhi_PCoA2",
                "Rhi_Sinorhizobium", "Rhi_Bradyrhizobium", "Rhi_Pseudolabrys")

micro_short <- c(
  "AMF_richness" = "AMF richness", "AMF_shannon" = "AMF Shannon",
  "AMF_PCoA1" = "AMF PCoA1", "AMF_PCoA2" = "AMF PCoA2",
  "AMF_Paraglomus" = "Paraglomus", "AMF_Glomus" = "Glomus",
  "Rhi_richness" = "Rhizobia richness", "Rhi_shannon" = "Rhizobia Shannon",
  "Rhi_PCoA1" = "Rhizobia PCoA1", "Rhi_PCoA2" = "Rhizobia PCoA2",
  "Rhi_Sinorhizobium" = "Sinorhizobium",
  "Rhi_Bradyrhizobium" = "Bradyrhizobium",
  "Rhi_Pseudolabrys" = "Pseudolabrys"
)

all_cor_mic <- data.frame()
merged_mic <- list()

for (nc in names(niche_list)) {
  df_nc <- niche_list[[nc]]
  df_nc_clean <- df_nc[, setdiff(colnames(df_nc),
                                 c("sample", "treatment", "sample_key", "Niche")),
                       drop = FALSE]
  df_nc_clean$sample_key <- df_nc$sample_key
  merged <- merge(pc_key, df_nc_clean, by = "sample_key")
  merged_mic[[nc]] <- merged
  
  cat(sprintf("\n[%s] PC1 与微生物合并后样本数：%d\n", niche_names[nc], nrow(merged)))
  
  tmp <- data.frame()
  for (mv in micro_vars) {
    if (!mv %in% colnames(merged)) next
    x <- merged[[mv]]
    if (all(is.na(x)) || length(unique(na.omit(x))) < 3) next
    if (sd(x, na.rm = TRUE) == 0) next
    ct <- suppressWarnings(cor.test(x, merged$PC1, method = "pearson"))
    tmp <- rbind(tmp, data.frame(
      Niche = niche_names[nc], Niche_code = nc,
      Microbe_var = mv, Microbe_label = micro_short[mv],
      r = round(ct$estimate, 3), p = ct$p.value,
      n = sum(complete.cases(x, merged$PC1)),
      stringsAsFactors = FALSE))
  }
  if (nrow(tmp) > 0) {
    tmp$p_adj <- p.adjust(tmp$p, method = "BH")
    tmp$sig <- ifelse(tmp$p_adj < 0.001, "***",
                      ifelse(tmp$p_adj < 0.01, "**",
                             ifelse(tmp$p_adj < 0.05, "*", "")))
    all_cor_mic <- rbind(all_cor_mic, tmp)
  }
}

write_csv(all_cor_mic, file.path(tab_dir, "TableM_PC1_vs_microbes_4Niches.csv"))
cat("\n=== PC1 vs 4 生态位微生物指标（Pearson + BH）===\n")
print(all_cor_mic[, c("Niche", "Microbe_label", "r", "p", "p_adj", "sig", "n")],
      row.names = FALSE)

# 微生物条形图
if (nrow(all_cor_mic) > 0) {
  bar_df <- all_cor_mic
  bar_df$Niche <- factor(bar_df$Niche, levels = niche_names)
  bar_df$Microbe_label <- factor(bar_df$Microbe_label, levels = rev(unname(micro_short)))
  bar_df$direction <- ifelse(bar_df$r >= 0, "Positive", "Negative")
  
  p_bar_mic <- ggplot(bar_df, aes(x = Microbe_label, y = r, fill = direction)) +
    geom_col(width = 0.7, color = "black", linewidth = 0.2) +
    geom_hline(yintercept = 0, color = "black", linewidth = 0.3) +
    geom_text(aes(label = sig, y = ifelse(r >= 0, r + 0.02, r - 0.02)),
              size = 6 / .pt, family = "sans", color = "black") +
    scale_fill_manual(values = c("Positive" = "#F08080", "Negative" = "#3162A0"),
                      guide = "none") +
    facet_grid(Niche ~ ., scales = "free_y", space = "free_y") +
    coord_flip() +
    labs(x = NULL, y = "Pearson r (PC1 vs microbial indicator)",
         title = "PC1 vs microbial indicators across four niches (Pearson + BH)") +
    theme_bw(base_size = 6, base_family = "sans") +
    theme(
      text = element_text(size = 6, family = "sans", color = "black"),
      axis.text = element_text(size = 6, family = "sans", color = "black"),
      axis.title = element_text(size = 6, family = "sans", color = "black"),
      plot.title = element_text(size = 6, family = "sans", color = "black", hjust = 0.5),
      strip.text = element_text(size = 6, family = "sans", color = "black"),
      strip.background = element_rect(fill = "grey92", color = "black", linewidth = 0.2),
      panel.grid = element_blank(),
      panel.border = element_rect(color = "black", fill = NA, linewidth = 0.3),
      axis.ticks = element_line(color = "black", linewidth = 0.2),
      axis.ticks.length = unit(0.8, "mm"),
      plot.margin = unit(c(2, 2, 2, 2), "mm"))
  ggsave(file.path(out_dir, "Fig_PC1_vs_microbes_bar_4Niches.pdf"),
         p_bar_mic, width = 100, height = 130, units = "mm", dpi = 300, device = "pdf")
  cat("PC1 微生物条形图已保存\n")
  
  # 探索性散点图（未校正 P < 0.05）
  sig_mic <- all_cor_mic %>% filter(p < 0.05) %>% arrange(p)
  cat("\nPC1 vs 微生物：未校正 P < 0.05 的指标数 =", nrow(sig_mic), "\n")
  if (nrow(sig_mic) > 0) {
    print(sig_mic[, c("Niche", "Microbe_label", "r", "p", "p_adj")], row.names = FALSE)
    scatter_list <- list()
    for (i in seq_len(nrow(sig_mic))) {
      nc <- sig_mic$Niche_code[i]; mv <- sig_mic$Microbe_var[i]
      lbl <- sig_mic$Microbe_label[i]; niche_lbl <- sig_mic$Niche[i]
      merged <- merged_mic[[nc]]
      annot_txt <- sprintf("r = %.2f\nP = %.3f (uncorrected)",
                           sig_mic$r[i], sig_mic$p[i])
      x_range <- range(merged[[mv]], na.rm = TRUE)
      y_range <- range(merged$PC1, na.rm = TRUE)
      p <- ggplot(merged, aes(x = .data[[mv]], y = PC1)) +
        geom_smooth(method = "lm", se = TRUE, color = "grey40",
                    linewidth = 0.35, alpha = 0.15, fullrange = TRUE) +
        geom_point(aes(fill = treatment), shape = 21, size = 2,
                   color = "black", stroke = 0.3) +
        scale_fill_manual(values = treat_colors, name = NULL) +
        annotate("text", x = x_range[1], y = y_range[2], label = annot_txt,
                 hjust = 0, vjust = 1, size = 6 / .pt, family = "sans", color = "black") +
        labs(x = paste0(lbl, " (", niche_lbl, ")"),
             y = "PC1 (Conservation gradient)",
             title = sprintf("%s — %s", niche_lbl, lbl)) +
        theme_bw(base_size = 6, base_family = "sans") +
        theme(
          text = element_text(size = 6, family = "sans", color = "black"),
          axis.text = element_text(size = 6, family = "sans", color = "black"),
          axis.title = element_text(size = 6, family = "sans", color = "black"),
          plot.title = element_text(size = 6, family = "sans", color = "black", hjust = 0.5),
          legend.position = "bottom",
          legend.text = element_text(size = 6, family = "sans", color = "black"),
          legend.key.size = unit(3, "mm"),
          panel.grid = element_blank(),
          panel.border = element_rect(color = "black", fill = NA, linewidth = 0.3),
          axis.ticks = element_line(color = "black", linewidth = 0.2),
          axis.ticks.length = unit(0.8, "mm"),
          plot.margin = unit(c(2, 2, 2, 2), "mm"))
      scatter_list[[i]] <- p
    }
    n_col <- min(3, length(scatter_list))
    p_scatter <- wrap_plots(scatter_list, ncol = n_col) +
      plot_annotation(
        caption = paste0("Exploratory analysis; P values are uncorrected ",
                         "(n = 15 per niche). Hypothesis-generating only."),
        theme = theme(plot.caption = element_text(size = 5, family = "sans",
                                                  color = "grey30", hjust = 0)))
    ggsave(file.path(out_dir, "Fig_PC1_vs_microbes_scatter_exploratory.pdf"),
           p_scatter, width = 55 * n_col,
           height = 55 * ceiling(length(scatter_list) / n_col) + 12,
           units = "mm", dpi = 300, device = "pdf")
    write_csv(sig_mic, file.path(tab_dir, "TableM_PC1_exploratory_nominal.csv"))
    cat("PC1 微生物探索性散点图已保存\n")
  }
}

# ============================================================
# 6. PC1 × 网络拓扑（4 生态位，分生态位 BH）
# ============================================================
net_file <- "08_Figures/Fig4_network/Legacy effect (metacommunity cross-kingdom co-occurrence network)/All_SubNetwork_Topology_4Niches.csv"
net_raw <- read_csv(net_file, show_col_types = FALSE)

net_vars <- c("Node", "Edge", "Density", "Degree",
              "Cohesion_Positive", "Cohesion_Negative", "Cohesion_Ratio",
              "Robustness_NaturalConn")
net_labels <- c(
  "Node" = "Node number", "Edge" = "Edge number",
  "Density" = "Network density", "Degree" = "Average degree",
  "Cohesion_Positive" = "Positive cohesion",
  "Cohesion_Negative" = "Negative cohesion",
  "Cohesion_Ratio" = "Cohesion ratio (pos/neg)",
  "Robustness_NaturalConn" = "Robustness")

all_cor_net <- data.frame()
merged_net <- list()

for (nc in niche_names) {
  net_sub <- net_raw %>% filter(Niche == nc)
  if (nrow(net_sub) == 0) next
  
  net_sub_key <- net_sub %>%
    mutate(treatment_key = sub("\\..*", "", as.character(Sample)),
           rep_key       = sub(".*\\.", "", as.character(Sample)))
  
  merged <- merge(pc_key[, c("sample", "treatment", "PC1", "PC2",
                             "sample_key")],
                  transform(net_sub_key,
                            sample_key = paste0(treatment_key, "_", rep_key))[
                              , c("sample_key", net_vars)],
                  by = "sample_key")
  merged_net[[nc]] <- merged
  
  cat(sprintf("\n[%s] PC1 与网络拓扑合并后样本数：%d\n", nc, nrow(merged)))
  
  net_vars_valid <- net_vars[sapply(merged[, net_vars],
                                    function(x) length(unique(na.omit(x))) >= 3)]
  
  tmp <- data.frame()
  for (mv in net_vars_valid) {
    x <- merged[[mv]]
    if (all(is.na(x)) || sd(x, na.rm = TRUE) == 0) next
    ct <- suppressWarnings(cor.test(x, merged$PC1, method = "pearson"))
    tmp <- rbind(tmp, data.frame(
      Niche = nc, Network_var = mv, Network_label = net_labels[mv],
      r = round(ct$estimate, 3), p = ct$p.value,
      n = sum(complete.cases(x, merged$PC1)),
      stringsAsFactors = FALSE))
  }
  if (nrow(tmp) > 0) {
    tmp$p_adj <- p.adjust(tmp$p, method = "BH")
    tmp$sig <- ifelse(tmp$p_adj < 0.001, "***",
                      ifelse(tmp$p_adj < 0.01, "**",
                             ifelse(tmp$p_adj < 0.05, "*", "")))
    all_cor_net <- rbind(all_cor_net, tmp)
  }
}

write_csv(all_cor_net, file.path(tab_dir, "TableN_PC1_vs_network_4Niches.csv"))
cat("\n=== PC1 vs 4 生态位网络拓扑（Pearson + BH）===\n")
print(all_cor_net[, c("Niche", "Network_label", "r", "p", "p_adj", "sig", "n")],
      row.names = FALSE)

# 网络条形图
if (nrow(all_cor_net) > 0) {
  bar_df <- all_cor_net
  bar_df$Niche <- factor(bar_df$Niche, levels = niche_names)
  bar_df$Network_label <- factor(bar_df$Network_label, levels = rev(unname(net_labels)))
  bar_df$direction <- ifelse(bar_df$r >= 0, "Positive", "Negative")
  
  p_bar_net <- ggplot(bar_df, aes(x = Network_label, y = r, fill = direction)) +
    geom_col(width = 0.7, color = "black", linewidth = 0.2) +
    geom_hline(yintercept = 0, color = "black", linewidth = 0.3) +
    geom_text(aes(label = sig, y = ifelse(r >= 0, r + 0.02, r - 0.02)),
              size = 6 / .pt, family = "sans", color = "black") +
    scale_fill_manual(values = c("Positive" = "#F08080", "Negative" = "#3162A0"),
                      guide = "none") +
    facet_grid(Niche ~ ., scales = "free_y", space = "free_y") +
    coord_flip() +
    labs(x = NULL, y = "Pearson r (PC1 vs network metric)",
         title = "PC1 vs network topology across four niches (Pearson + BH)") +
    theme_bw(base_size = 6, base_family = "sans") +
    theme(
      text = element_text(size = 6, family = "sans", color = "black"),
      axis.text = element_text(size = 6, family = "sans", color = "black"),
      axis.title = element_text(size = 6, family = "sans", color = "black"),
      plot.title = element_text(size = 6, family = "sans", color = "black", hjust = 0.5),
      strip.text = element_text(size = 6, family = "sans", color = "black"),
      strip.background = element_rect(fill = "grey92", color = "black", linewidth = 0.2),
      panel.grid = element_blank(),
      panel.border = element_rect(color = "black", fill = NA, linewidth = 0.3),
      axis.ticks = element_line(color = "black", linewidth = 0.2),
      axis.ticks.length = unit(0.8, "mm"),
      plot.margin = unit(c(2, 2, 2, 2), "mm"))
  ggsave(file.path(out_dir, "Fig_PC1_vs_network_bar_4Niches.pdf"),
         p_bar_net, width = 100, height = 130, units = "mm", dpi = 300, device = "pdf")
  cat("PC1 网络条形图已保存\n")
  
  # 探索性散点图
  sig_net <- all_cor_net %>% filter(p < 0.05) %>% arrange(p)
  cat("\nPC1 vs 网络拓扑：未校正 P < 0.05 的指标数 =", nrow(sig_net), "\n")
  if (nrow(sig_net) > 0) {
    print(sig_net[, c("Niche", "Network_label", "r", "p", "p_adj")], row.names = FALSE)
    scatter_list <- list()
    for (i in seq_len(nrow(sig_net))) {
      nc <- sig_net$Niche[i]; mv <- sig_net$Network_var[i]
      lbl <- sig_net$Network_label[i]
      merged <- merged_net[[nc]]
      annot_txt <- sprintf("r = %.2f\nP = %.3f (uncorrected)",
                           sig_net$r[i], sig_net$p[i])
      x_range <- range(merged[[mv]], na.rm = TRUE)
      y_range <- range(merged$PC1, na.rm = TRUE)
      p <- ggplot(merged, aes(x = .data[[mv]], y = PC1)) +
        geom_smooth(method = "lm", se = TRUE, color = "grey40",
                    linewidth = 0.35, alpha = 0.15, fullrange = TRUE) +
        geom_point(aes(fill = treatment), shape = 21, size = 2,
                   color = "black", stroke = 0.3) +
        scale_fill_manual(values = treat_colors, name = NULL) +
        annotate("text", x = x_range[1], y = y_range[2], label = annot_txt,
                 hjust = 0, vjust = 1, size = 6 / .pt, family = "sans", color = "black") +
        labs(x = paste0(lbl, " (", nc, ")"),
             y = "PC1 (Conservation gradient)",
             title = sprintf("%s — %s", nc, lbl)) +
        theme_bw(base_size = 6, base_family = "sans") +
        theme(
          text = element_text(size = 6, family = "sans", color = "black"),
          axis.text = element_text(size = 6, family = "sans", color = "black"),
          axis.title = element_text(size = 6, family = "sans", color = "black"),
          plot.title = element_text(size = 6, family = "sans", color = "black", hjust = 0.5),
          legend.position = "bottom",
          legend.text = element_text(size = 6, family = "sans", color = "black"),
          legend.key.size = unit(3, "mm"),
          panel.grid = element_blank(),
          panel.border = element_rect(color = "black", fill = NA, linewidth = 0.3),
          axis.ticks = element_line(color = "black", linewidth = 0.2),
          axis.ticks.length = unit(0.8, "mm"),
          plot.margin = unit(c(2, 2, 2, 2), "mm"))
      scatter_list[[i]] <- p
    }
    n_col <- min(3, length(scatter_list))
    p_scatter <- wrap_plots(scatter_list, ncol = n_col) +
      plot_annotation(
        caption = paste0("Exploratory analysis; P values are uncorrected ",
                         "(n = 15 per niche). Hypothesis-generating only."),
        theme = theme(plot.caption = element_text(size = 5, family = "sans",
                                                  color = "grey30", hjust = 0)))
    ggsave(file.path(out_dir, "Fig_PC1_vs_network_scatter_exploratory.pdf"),
           p_scatter, width = 55 * n_col,
           height = 55 * ceiling(length(scatter_list) / n_col) + 12,
           units = "mm", dpi = 300, device = "pdf")
    write_csv(sig_net, file.path(tab_dir, "TableN_PC1_exploratory_nominal.csv"))
    cat("PC1 网络探索性散点图已保存\n")
  }
}

# ============================================================
# 7. 完成
# ============================================================
cat("\n===== PC1 阳性对照分析完成 =====\n")
cat("结果目录 :", out_dir, "\n")
