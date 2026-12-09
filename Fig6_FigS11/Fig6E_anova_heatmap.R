# ============================================================
# Fig. 5D + Fig. 5E 并排拼接（左侧 D，右侧 E）
# 美术风格参考 PC1_vs_PC2_contrast 脚本
# ============================================================

suppressPackageStartupMessages({
  library(readr)
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(car)
  library(effectsize)
  library(scales)
  library(patchwork)
})

setwd("E:/Github/Soil-legacy-effect-figures/")
out_dir <- "Fig6_FigS11/"
if (!dir.exists(out_dir)) dir.create(out_dir, recursive = TRUE)

# ------------------------------------------------------------
# 公共：读取基因数据
# ------------------------------------------------------------
gene_raw <- read_csv("RawData/GeneAbundance/N genes.csv",
                     show_col_types = FALSE)
gene_raw$rRNA <- NULL
gene_dat <- gene_raw %>%
  mutate(
    Treatment  = gsub("\\..*", "", group),
    Niche_full = gsub("^[A-Z0-9]+\\.", "", group),
    rep_id     = sub(".*\\.", "", sample),
    sample_key = paste0(Treatment, "_", rep_id)
  ) %>%
  filter(Treatment %in% c("CK", "M", "NPK")) %>%
  mutate(
    Treatment = factor(Treatment, levels = c("CK", "M", "NPK")),
    Niche     = factor(Niche_full,
                       levels = c("Z", "RH", "RT", "N"),
                       labels = c("RZS", "RS", "RE", "NE"))
  )

genes <- c("nifH", "hzsB",
           "AOA", "AOB", "nxrA", "comammoxA",
           "napA", "nirS", "nirK", "qnorB", "nosZ")

gene_order <- c(
  "nifH",
  "AOA", "AOB", "comammoxA", "nxrA",
  "napA", "nirS", "nirK", "qnorB", "nosZ",
  "hzsB")

long_dat <- gene_dat %>%
  pivot_longer(cols = all_of(genes),
               names_to = "gene", values_to = "abundance") %>%
  filter(!is.na(abundance), abundance > 0) %>%
  mutate(log_val = log10(abundance))

# ============================================================
# Fig. 5D：双因素 ANOVA 效应量热图
# ============================================================
run_anova <- function(df, target_gene) {
  sub <- df %>% filter(gene == target_gene)
  fit <- aov(log_val ~ Niche * Treatment, data = sub)
  aov_res <- car::Anova(fit, type = "II")
  eta_res <- effectsize::eta_squared(fit, partial = TRUE)
  data.frame(
    gene    = target_gene,
    Factor  = c("Niche", "Treatment", "Niche:Treatment"),
    P_Value = aov_res$`Pr(>F)`[1:3],
    Eta_Sq  = eta_res$Eta2_partial[1:3]
  )
}

anova_res <- bind_rows(lapply(genes, function(g) run_anova(long_dat, g))) %>%
  mutate(
    P_BH = p.adjust(P_Value, method = "BH"),
    Star = case_when(
      is.na(P_BH)  ~ "ns",
      P_BH < 0.001 ~ "***",
      P_BH < 0.01  ~ "**",
      P_BH < 0.05  ~ "*",
      TRUE         ~ "ns"
    )
  )

heat_B <- anova_res %>%
  mutate(
    gene   = factor(gene, levels = rev(gene_order)),
    Factor = factor(Factor,
                    levels = c("Niche", "Treatment", "Niche:Treatment"),
                    labels = c("Niche", "Treatment", "Niche × Treatment"))
  )

p_B <- ggplot(heat_B, aes(x = Factor, y = gene, fill = Eta_Sq)) +
  geom_tile(color = "white", linewidth = 0.5) +
  scale_fill_gradient2(
    low = "#3162A0", mid = "white", high = "#F08080",
    midpoint = 0.5, limits = c(0, 1),
    oob = scales::squish,
    name = expression(paste("Partial ", eta^2)),
    na.value = "grey90"
  ) +
  geom_text(aes(label = Star), size = 6 / .pt, color = "black", vjust = 0.75) +
  labs(x = NULL, y = NULL) +
  theme_bw(base_size = 6, base_family = "sans") +
  theme(
    text              = element_text(size = 6, family = "sans", color = "black"),
    axis.text.x       = element_text(size = 6, family = "sans", color = "black", face = "bold"),
    axis.text.y       = element_text(size = 6, family = "sans", color = "black", face = "italic"),
    legend.position   = "right",
    legend.title      = element_text(size = 6, family = "sans", color = "black"),
    legend.text       = element_text(size = 6, family = "sans", color = "black"),
    legend.key.size   = unit(3, "mm"),
    panel.grid        = element_blank(),
    panel.border      = element_rect(color = "black", fill = NA, linewidth = 0.3),
    axis.ticks        = element_line(color = "black", linewidth = 0.2),
    axis.ticks.length = unit(0.8, "mm"),
    plot.margin       = unit(c(2, 2, 2, 2), "mm")
  )

# ============================================================
# Fig. 5E：基因丰度与 PC1/PC2 相关热图
# ============================================================
res_scores <- read_csv("Fig5_TableS7_TableS8_TableS9_FigS10_FigS14/RES_sample_scores.csv",
                       show_col_types = FALSE)

pc_key <- res_scores %>%
  mutate(sample_key = paste0(sub("_.*", "", as.character(sample)), "_",
                             sub(".*_", "", as.character(sample)))) %>%
  dplyr::select(sample_key, PC1, PC2)

merged_dat <- long_dat %>%
  left_join(pc_key, by = "sample_key") %>%
  filter(!is.na(PC1), !is.na(PC2))

cor_res <- merged_dat %>%
  group_by(gene, Niche) %>%
  summarise(
    r_PC1 = tryCatch(cor(log_val, PC1, method = "pearson"), error = function(e) NA),
    p_PC1 = tryCatch(cor.test(log_val, PC1)$p.value,      error = function(e) NA),
    r_PC2 = tryCatch(cor(log_val, PC2, method = "pearson"), error = function(e) NA),
    p_PC2 = tryCatch(cor.test(log_val, PC2)$p.value,      error = function(e) NA),
    .groups = "drop"
  ) %>%
  mutate(
    p_PC1_BH = p.adjust(p_PC1, method = "BH"),
    p_PC2_BH = p.adjust(p_PC2, method = "BH")
  )

heat_C <- cor_res %>%
  dplyr::select(gene, Niche, starts_with("r_"), starts_with("p_"), ends_with("_BH")) %>%
  pivot_longer(cols = c(r_PC1, r_PC2),
               names_to = "PC_Axis", values_to = "r_value") %>%
  mutate(
    p_value = case_when(
      PC_Axis == "r_PC1" ~ p_PC1_BH,
      PC_Axis == "r_PC2" ~ p_PC2_BH
    ),
    PC_Axis = gsub("r_", "", PC_Axis),
    Star = case_when(
      is.na(p_value) ~ "",
      p_value < 0.001 ~ "***",
      p_value < 0.01  ~ "**",
      p_value < 0.05  ~ "*",
      TRUE            ~ ""
    )
  ) %>%
  mutate(
    gene    = factor(gene, levels = rev(gene_order)),
    Niche   = factor(Niche, levels = c("RZS", "RS", "RE", "NE")),
    PC_Axis = factor(PC_Axis, levels = c("PC1", "PC2"))
  )

p_C <- ggplot(heat_C, aes(x = PC_Axis, y = gene, fill = r_value)) +
  geom_tile(color = "white", linewidth = 0.5) +
  scale_fill_gradient2(
    low = "#3162A0", mid = "white", high = "#F08080",
    midpoint = 0, limits = c(-1, 1),
    oob = scales::squish,
    name = "Pearson's r",
    na.value = "grey90"
  ) +
  geom_text(aes(label = Star), size = 6 / .pt, color = "black", vjust = 0.75) +
  facet_wrap(~ Niche, nrow = 1) +
  labs(x = NULL, y = NULL) +
  theme_bw(base_size = 6, base_family = "sans") +
  theme(
    text              = element_text(size = 6, family = "sans", color = "black"),
    axis.text.x       = element_text(size = 6, family = "sans", color = "black"),
    axis.text.y       = element_text(size = 6, family = "sans", color = "black", face = "italic"),
    strip.text        = element_text(size = 6, family = "sans", color = "black", face = "bold"),
    strip.background  = element_rect(fill = "grey92", color = "black", linewidth = 0.2),
    legend.position   = "right",
    legend.title      = element_text(size = 6, family = "sans", color = "black"),
    legend.text       = element_text(size = 6, family = "sans", color = "black"),
    legend.key.size   = unit(3, "mm"),
    panel.grid        = element_blank(),
    panel.border      = element_rect(color = "black", fill = NA, linewidth = 0.3),
    axis.ticks        = element_line(color = "black", linewidth = 0.2),
    axis.ticks.length = unit(0.8, "mm"),
    plot.margin       = unit(c(2, 2, 2, 2), "mm")
  )

# ============================================================
# 拼接：左 D，右 E
# ============================================================
final_plot <- (p_B | p_C) +
  plot_layout(widths = c(1.5, 4.5), guides = "collect") &
  theme(legend.position = "right")

final_plot

ggsave(file.path(out_dir, "Fig6E_ANOVA.pdf"),
       final_plot, width = 120, height = 70, device = cairo_pdf,units = "mm")

cat("Fig 5D + 5E 拼接完成，输出目录：", out_dir, "\n")
