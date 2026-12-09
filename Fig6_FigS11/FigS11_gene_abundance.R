# ============================================================
# 所有基因 × 所有生态位：三组比较 + BH 校正 + 字母标记
# 字母按均值降序分配（最大柱 = a），不依赖 multcompLetters 的 names
# ============================================================

suppressPackageStartupMessages({
  library(readr)
  library(dplyr)
  library(tidyr)
})

setwd("E:/Github/Soil-legacy-effect-figures/")
out_dir <- "Fig6_FigS11/"
if (!dir.exists(out_dir)) dir.create(out_dir, recursive = TRUE)

## ---- 1. 读取并整理 ----
gene_raw <- read_csv("RawData/GeneAbundance/N genes.csv",
                     show_col_types = FALSE)

gene_dat <- gene_raw %>%
  mutate(
    treatment  = gsub("\\..*", "", group),
    Niche_full = gsub("^[A-Z0-9]+\\.", "", group)
  ) %>%
  filter(treatment %in% c("CK", "M", "NPK")) %>%
  mutate(
    treatment = factor(treatment, levels = c("CK", "M", "NPK")),
    Niche = factor(Niche_full,
                   levels = c("Z", "RH", "RT", "N"),
                   labels = c("RZS", "RS", "RE", "NE"))
  )

genes <- c("nifH", "hzsB",
           "AOA", "AOB", "nxrA", "comammoxA",
           "napA", "nirS", "nirK", "qnorB", "nosZ", "rRNA")

## ---- 2. 手动字母分配函数（按均值降序，最大柱得 a）----
assign_letters_by_mean <- function(pmat, stats) {
  
  trts  <- as.character(stats$treatment)
  means <- stats$mean
  names(means) <- trts
  n <- length(trts)
  
  # 显著性矩阵：sig[g1, g2] = TRUE 表示 g1 与 g2 显著不同
  sig <- matrix(FALSE, n, n, dimnames = list(trts, trts))
  for (i in seq_len(nrow(pmat))) {
    for (j in seq_len(ncol(pmat))) {
      if (!is.na(pmat[i, j])) {
        g1 <- rownames(pmat)[i]
        g2 <- colnames(pmat)[j]
        sig[g1, g2] <- pmat[i, j] < 0.05
        sig[g2, g1] <- pmat[i, j] < 0.05
      }
    }
  }
  
  # 按均值降序处理
  ord <- trts[order(-means)]
  
  groups <- list()
  result <- setNames(character(n), trts)
  
  for (t in ord) {
    placed <- FALSE
    for (k in seq_along(groups)) {
      # 若 t 与第 k 组所有成员均不显著，则加入该组
      if (all(!sig[t, groups[[k]]])) {
        groups[[k]] <- c(groups[[k]], t)
        result[t]   <- base::letters[k]
        placed      <- TRUE
        break
      }
    }
    if (!placed) {
      groups[[length(groups) + 1]] <- t
      result[t] <- base::letters[length(groups)]
    }
  }
  
  result
}

## ---- 3. 单基因 × 单生态位的分析函数 ----
analyze_one <- function(df, gene, niche) {
  
  sub <- df %>%
    filter(Niche == niche) %>%
    transmute(
      treatment = treatment,
      value     = .data[[gene]]
    ) %>%
    filter(!is.na(value), value > 0)
  
  if (nrow(sub) < 6 || length(unique(sub$treatment)) < 3) return(NULL)
  if (any(table(sub$treatment) < 2)) return(NULL)
  
  sub$log_val <- log10(sub$value)
  
  stats <- sub %>%
    group_by(treatment) %>%
    summarise(
      mean = mean(value),
      sd   = sd(value),
      n    = dplyr::n(),
      se   = sd / sqrt(n),
      .groups = "drop"
    )
  
  anova_p <- tryCatch({
    fit <- aov(log_val ~ treatment, data = sub)
    summary(fit)[[1]][["Pr(>F)"]][1]
  }, error = function(e) NA_real_)
  
  pt <- tryCatch(
    pairwise.t.test(sub$log_val, sub$treatment, p.adjust.method = "BH"),
    error = function(e) NULL
  )
  
  # 默认全 a
  letters <- setNames(rep("a", nrow(stats)), as.character(stats$treatment))
  
  if (!is.null(pt) && any(!is.na(pt$p.value))) {
    letters <- assign_letters_by_mean(pt$p.value, stats)
  }
  
  stats$letter  <- letters[as.character(stats$treatment)]
  stats$gene    <- gene
  stats$Niche   <- niche
  stats$anova_p <- anova_p
  stats
}

## ---- 4. 循环所有基因 × 所有生态位 ----
res_list <- list()
for (g in genes) {
  for (n in levels(gene_dat$Niche)) {
    r <- analyze_one(gene_dat, g, n)
    if (!is.null(r)) {
      res_list[[paste(g, n, sep = "_")]] <- r
    }
  }
}
results_long <- bind_rows(res_list)

## ---- 5. 长表与宽表 ----
results_long$value_str <- sprintf("%.3e ± %.3e %s",
                                  results_long$mean,
                                  results_long$se,
                                  results_long$letter)

results_long <- results_long[, c("gene", "Niche", "treatment",
                                 "mean", "sd", "n", "se", "letter",
                                 "anova_p", "value_str")]

write.csv(results_long,
          file.path(out_dir, "AllGenes_AllNiches_long.csv"),
          row.names = FALSE)

tmp <- results_long[, c("gene", "Niche", "treatment", "value_str")]
results_wide <- tidyr::pivot_wider(tmp,
                                   names_from  = treatment,
                                   values_from = value_str)

anova_tab <- unique(results_long[, c("gene", "Niche", "anova_p")])
results_wide <- merge(results_wide, anova_tab, by = c("gene", "Niche"))
results_wide <- results_wide[order(results_wide$gene, results_wide$Niche), ]

write.csv(results_wide,
          file.path(out_dir, "AllGenes_AllNiches_wide.csv"),
          row.names = FALSE)

# ============================================================
# 绘制各基因 × 各生态位的柱形图（含显著性字母）
# ============================================================

suppressPackageStartupMessages({
  library(ggplot2)
  library(patchwork)
})

## ---- 1. 数据准备 ----
plot_dat <- results_long
plot_dat$treatment <- factor(plot_dat$treatment, levels = c("CK", "M", "NPK"))
plot_dat$Niche     <- factor(plot_dat$Niche, levels = c("RZS", "RS", "RE", "NE"))

gene_order <- c("nifH", "AOA", "AOB",
                "comammoxA", "nxrA",
                "napA", "nirS", "nirK", "qnorB", "nosZ",
                "hzsB",
                "rRNA")
gene_order <- gene_order[gene_order %in% unique(plot_dat$gene)]
plot_dat$gene <- factor(plot_dat$gene, levels = gene_order)

## ---- 2. 配色 ----
treatment_colors <- c("CK"  = "#305F98",
                      "M"   = "#43B49F",
                      "NPK" = "#E47D7C")

## ---- 3. 通用绘图函数（线性 y 轴，原始拷贝数，6pt 字号，基因名斜体）----
plot_gene <- function(gene_name, dat, free_y = TRUE) {
  
  df <- dat %>% filter(gene == gene_name)
  if (nrow(df) == 0) return(NULL)
  
  df$letter[is.na(df$letter)] <- ""
  
  p <- ggplot(df, aes(x = treatment, y = mean, fill = treatment)) +
    geom_col(width = 0.7, color = "black", linewidth = 0.3) +
    geom_errorbar(aes(ymin = pmax(mean - se, 0),
                      ymax = mean + se),
                  width = 0.2, linewidth = 0.3) +
    geom_text(aes(label = letter,
                  y = mean + se),
              vjust = -0.6, size = 6 / .pt) +
    facet_wrap(~ Niche, nrow = 1,
               scales = if (free_y) "free_y" else "fixed") +
    scale_fill_manual(values = treatment_colors) +
    scale_y_continuous(
      labels = scales::label_scientific(),
      expand = expansion(mult = c(0, 0.12))
    ) +
    labs(x = NULL,
         y = expression("Copies g"^-1~"sample"),
         title = gene_name) +
    theme_bw(base_size = 6) +
    theme(
      text               = element_text(size = 6, color = "black"),
      plot.title         = element_text(size = 8, face = "italic",
                                        hjust = 0.5, color = "black"),
      axis.text.x        = element_text(size = 6, color = "black"),
      axis.text.y        = element_text(size = 6, color = "black"),
      axis.title.y       = element_text(size = 6, color = "black"),
      strip.text         = element_text(size = 6, face = "bold",
                                        color = "black"),
      strip.background   = element_rect(fill = "grey92", color = NA),
      panel.grid.minor   = element_blank(),
      panel.grid.major.x = element_blank(),
      legend.position    = "none",
      plot.margin        = margin(2, 2, 2, 2)
    )
  
  p
}

## ---- 4. 只做合并大图，不保存单基因小图 ----
plot_list <- lapply(levels(plot_dat$gene), function(g) {
  plot_gene(g, plot_dat, free_y = TRUE)
})
plot_list <- plot_list[!sapply(plot_list, is.null)]

final_plot <- wrap_plots(plot_list, ncol = 2) +
  plot_layout(guides = "collect")
final_plot
ggsave(file.path(out_dir, "FigS11_gene_abundance.pdf"),
       final_plot, width = 180, height = 200,
       units = "mm", device = pdf, limitsize = FALSE)

cat("FigS11 已输出至：", file.path(out_dir, "FigS11_gene_abundance.pdf"), "\n")
