# ============================================================
# nifH 绝对/相对丰度及 PC1 关联（theme_bw 黑框版）
# ============================================================

suppressPackageStartupMessages({
  library(readr)
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(multcompView)
  library(ggpmisc)
  library(patchwork)
  library(scales)
})

setwd("E:/施肥类型的遗留效应")
out_dir <- "08_Figures/N genes/Fig.5BCF_Mechanism"
if (!dir.exists(out_dir)) dir.create(out_dir, recursive = TRUE)

treat_colors <- c("CK" = "#3162A0", "M" = "#3FBDA7", "NPK" = "#F08080")

## ---- 1. 数据读取与标准化 ----
gene_raw <- read_csv("00_RawData/GeneAbundance/每克样本中功能基因拷贝数.csv", show_col_types = FALSE)

gene_dat <- gene_raw %>%
  mutate(
    treatment  = gsub("\\..*", "", group),
    Niche_full = gsub("^[A-Z0-9]+\\.", "", group),
    rep_id = sub(".*\\.", "", sample),
    sample_key = paste0(treatment, "_", rep_id)
  ) %>%
  filter(treatment %in% c("CK", "M", "NPK"),
         Niche_full %in% c("Z", "N")) %>% 
  mutate(
    treatment = factor(treatment, levels = c("CK", "M", "NPK")),
    Niche = factor(Niche_full, levels = c("Z", "N"), labels = c("RZS", "NE")),
    nifH_relative = ifelse(rRNA > 0 & !is.na(rRNA), nifH / rRNA, NA)
  )

## ---- 2. 绘图函数（theme_bw 黑框版） ----
plot_bar <- function(df, y_col, y_label, title) {
  # 计算均值和 SE
  stats_dat <- df %>%
    filter(!is.na(.data[[y_col]])) %>%
    group_by(Niche, treatment) %>%
    summarise(
      mean_val = mean(.data[[y_col]]),
      se_val = sd(.data[[y_col]]) / sqrt(n()),
      .groups = "drop"
    )
  
  # 稳健的字母计算
  letters_list <- list()
  for (niche_name in c("RZS", "NE")) {
    sub_dat <- df %>% filter(Niche == niche_name, !is.na(.data[[y_col]]))
    sub_dat$log_val <- log10(sub_dat[[y_col]] + 1e-9) 
    
    pt <- pairwise.t.test(sub_dat$log_val, sub_dat$treatment, p.adjust.method = "BH")
    pmat <- pt$p.value
    pvec <- c()
    nms <- c()
    for (i in seq_len(nrow(pmat))) {
      for (j in seq_len(ncol(pmat))) {
        if (!is.na(pmat[i, j])) {
          pvec <- c(pvec, pmat[i, j])
          nms <- c(nms, paste0(rownames(pmat)[i], "-", colnames(pmat)[j]))
        }
      }
    }
    names(pvec) <- nms
    res_letters <- multcompView::multcompLetters(pvec)$Letters
    
    letters_list[[niche_name]] <- data.frame(
      Niche = niche_name,
      treatment = names(res_letters),
      letter = trimws(as.character(res_letters))
    )
  }
  letters_df <- bind_rows(letters_list)
  plot_dat <- stats_dat %>% left_join(letters_df, by = c("Niche", "treatment"))
  
  # 绘图
  ggplot(plot_dat, aes(x = treatment, y = mean_val, fill = treatment)) +
    geom_col(width = 0.6, color = "black", linewidth = 0.3) +
    geom_errorbar(aes(ymin = pmax(0, mean_val - se_val), ymax = mean_val + se_val),
                  width = 0.2, linewidth = 0.3) +
    geom_text(aes(label = letter, y = mean_val + se_val * 1.1),
              vjust = -0.5, size = 2.1, fontface = "bold") + 
    facet_wrap(~ Niche, scales = "free_y") +
    scale_fill_manual(values = treat_colors) +
    scale_y_continuous(expand = expansion(mult = c(0, 0.2))) +
    labs(x = NULL, y = y_label, title = title) +
    
    # 核心修改：改用 theme_bw 并设置黑框
    theme_bw(base_size = 6) + 
    theme(
      panel.grid       = element_blank(), # 去除网格线
      panel.border     = element_rect(color = "black", linewidth = 0.3, fill = NA), # 面板黑框
      axis.text.x      = element_text(size = 6, color = "black", margin = margin(t = 2)),
      axis.text.y      = element_text(size = 6, color = "black"),
      axis.ticks       = element_line(color = "black", linewidth = 0.3),
      strip.background = element_rect(fill = "grey95", color = "black", linewidth = 0.3), # strip 黑框
      strip.text       = element_text(size = 6, face = "bold", color = "black", margin = margin(b = 2, t = 2)),
      plot.title       = element_text(hjust = 0.5, face = "bold", size = 6, margin = margin(b = 5)),
      plot.margin      = margin(5, 5, 5, 5),
      legend.position  = "none"
    )
}

## ---- 3. 生成柱形图并拼接 ----
p_bar_abs <- plot_bar(gene_dat, "nifH", "nifH Copies (per g sample)", "Absolute Abundance")
p_bar_rel <- plot_bar(gene_dat, "nifH_relative", "Relative Abundance (nifH / rRNA)", "Relative Abundance")

p_bar_combined <- p_bar_abs / p_bar_rel
p_bar_combined
ggsave(file.path(out_dir, "Fig5BC_Barplot_Abs_vs_Rel.pdf"), p_bar_combined, 
       width = 60, height = 100, units = "mm", device = cairo_pdf)
ggsave(file.path(out_dir, "Fig5BC_Barplot_Abs_vs_Rel.png"), p_bar_combined, 
       width = 60, height = 100, units = "mm", dpi = 300)

## ---- 4. 散点拟合图（同步应用 theme_bw 黑框） ----
res_scores <- read_csv("08_Figures/Section3_Strategy/RES/RES_sample_scores.csv", show_col_types = FALSE)
pc_key <- res_scores %>%
  mutate(sample_key = paste0(sub("_.*", "", as.character(sample)), "_", sub(".*_", "", as.character(sample)))) %>%
  dplyr::select(sample_key, PC1)

scatter_dat <- gene_dat %>%
  left_join(pc_key, by = "sample_key") %>%
  filter(!is.na(PC1), !is.na(nifH_relative)) %>%
  mutate(log_nifH_rel = log10(nifH_relative))

p_scatter <- ggplot(scatter_dat, aes(x = PC1, y = log_nifH_rel)) +
  geom_point(aes(color = treatment), size = 1.5, alpha = 0.9) + 
  geom_smooth(aes(group = 1), method = "lm", se = TRUE, 
              color = "black", fill = "grey70", linewidth = 0.4, alpha = 0.3) +
  stat_poly_eq(aes(group = 1, label = paste(after_stat(rr.label), after_stat(p.value.label), sep = "*\", \"*")),
               formula = y ~ x, parse = TRUE, size = 2.1, 
               label.y.npc = "top", color = "black") +
  facet_wrap(~ Niche, scales = "free_y",ncol=1) +
  scale_color_manual(values = treat_colors) +
  labs(x = "RES PC1 (Acquisitive -> Conservative)", y = "Relative Abundance of nifH (log scale)") +
  
  # 核心修改：散点图同步 theme_bw
  theme_bw(base_size = 6) +
  theme(
    panel.grid       = element_blank(),
    panel.border     = element_rect(color = "black", linewidth = 0.3, fill = NA),
    axis.text.x      = element_text(size = 6, color = "black", margin = margin(t = 2)),
    axis.text.y      = element_text(size = 6, color = "black"),
    axis.ticks       = element_line(color = "black", linewidth = 0.3),
    strip.background = element_rect(fill = "grey95", color = "black", linewidth = 0.3),
    strip.text       = element_text(size = 6, face = "bold", color = "black", margin = margin(b = 2, t = 2)),
    legend.position  = "right",
    legend.title     = element_blank(),
    legend.text      = element_text(size = 6),
    legend.key.size  = unit(3, "mm"),
    plot.margin      = margin(5, 5, 5, 5)
  )
p_scatter
ggsave(file.path(out_dir, "Fig5F_Scatter_nifH_Rel_vs_PC1.pdf"), p_scatter, 
       width = 60, height = 65, units = "mm", device = cairo_pdf)
ggsave(file.path(out_dir, "Fig5F_Scatter_nifH_Rel_vs_PC1.png"), p_scatter, 
       width = 60, height = 65, units = "mm", dpi = 300)

cat("黑框版图表绘制完成！输出目录：", out_dir, "\n")
