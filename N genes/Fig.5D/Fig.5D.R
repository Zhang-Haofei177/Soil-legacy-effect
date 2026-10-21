# ============================================================
# Fig. 5D：双因素 ANOVA 效应量热图（蓝白红配色，6pt 字号）
# ============================================================

suppressPackageStartupMessages({
  library(readr)
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(car)
  library(effectsize)
  library(scales)
})

setwd("E:/施肥类型的遗留效应")
out_dir <- "08_Figures/N genes/Fig.5D"
if (!dir.exists(out_dir)) dir.create(out_dir, recursive = TRUE)

## ---- 1. 读取并整理数据 ----
gene_raw <- read_csv("00_RawData/GeneAbundance/每克样本中功能基因拷贝数.csv",
                     show_col_types = FALSE)

gene_dat <- gene_raw %>%
  mutate(
    Treatment  = gsub("\\..*", "", group),
    Niche_full = gsub("^[A-Z0-9]+\\.", "", group)
  ) %>%
  filter(Treatment %in% c("CK", "M", "NPK")) %>%
  mutate(
    Treatment = factor(Treatment, levels = c("CK", "M", "NPK")),
    Niche     = factor(Niche_full,
                       levels = c("Z", "RH", "RT", "N"),
                       labels = c("RZS", "RS", "RE", "NE"))
  )

genes <- c("nifH", "hzsB",
           "amoA_archaea", "amoA_becteria", "nxrA", "comammoxA",
           "napA", "nirS", "nirK", "qnorB", "nosZ", "rRNA")

long_dat <- gene_dat %>%
  pivot_longer(cols = all_of(genes),
               names_to = "gene", values_to = "abundance") %>%
  filter(!is.na(abundance), abundance > 0) %>%
  mutate(log_val = log10(abundance))

# 基因排列顺序
gene_order <- c(
  "nifH",
  "amoA_archaea", "amoA_becteria", "comammoxA", "nxrA",
  "napA", "nirS", "nirK", "qnorB", "nosZ",
  "hzsB", "Anammox_Bacteria",
  "rRNA"
)

## ---- 2. 双因素 ANOVA (Type II) + 偏 η² ----
run_anova <- function(df, target_gene) {
  sub <- df %>% filter(gene == target_gene)
  
  fit <- aov(log_val ~ Niche * Treatment, data = sub)
  aov_res <- car::Anova(fit, type = "II")
  eta_res <- effectsize::eta_squared(fit, partial = TRUE)
  
  data.frame(
    gene     = target_gene,
    Factor   = c("Niche", "Treatment", "Niche:Treatment"),
    P_Value  = aov_res$`Pr(>F)`[1:3],
    Eta_Sq   = eta_res$Eta2_partial[1:3]
  )
}

anova_res <- bind_rows(lapply(genes, function(g) run_anova(long_dat, g)))

# P 值 BH 校正 + 星号
anova_res <- anova_res %>%
  mutate(P_BH = p.adjust(P_Value, method = "BH")) %>%
  mutate(
    Star = case_when(
      is.na(P_BH)  ~ "ns",
      P_BH < 0.001 ~ "***",
      P_BH < 0.01  ~ "**",
      P_BH < 0.05  ~ "*",
      TRUE         ~ "ns"
    )
  )

write.csv(anova_res,
          file.path(out_dir, "Two_Way_ANOVA_EffectSize_Results.csv"),
          row.names = FALSE)

## ---- 3. 绘制效应量热图 ----
heat_dat <- anova_res %>%
  mutate(
    gene   = factor(gene, levels = rev(gene_order)),
    Factor = factor(Factor,
                    levels = c("Niche", "Treatment", "Niche:Treatment"),
                    labels = c("Niche", "Treatment", "Niche × Treatment"))
  )

p_heat <- ggplot(heat_dat, aes(x = Factor, y = gene, fill = Eta_Sq)) +
  geom_tile(color = "white", linewidth = 0.5) +
  # 蓝-白-红配色，中点为 0.5
  scale_fill_gradient2(
    low = "#2166AC", mid = "white", high = "#B2182B",
    midpoint = 0.5,
    limits = c(0, 1),
    oob = scales::squish,
    name = expression(paste("Partial ", eta^2)),
    na.value = "grey90"
  ) +
  # 显著性星号
  geom_text(aes(label = Star), size = 2.1, color = "black", vjust = 0.75) + # 2.1pt ≈ 6pt 字体在 ggplot 中的视觉大小
  scale_x_discrete(position = "top") +
  labs(x = NULL, y = NULL) +
  theme_minimal(base_size = 6) + # 全局基础字号设为 6pt
  theme(
    panel.grid       = element_blank(),
    axis.text.x.top  = element_text(face = "bold", size = 6, color = "black"),
    axis.text.y      = element_text(face = "italic", size = 6, color = "black"),
    legend.position  = "right",
    legend.title     = element_text(size = 6, color = "black"),
    legend.text      = element_text(size = 6, color = "black"),
    plot.margin      = margin(5, 5, 5, 5)
  )
p_heat
# 按 6pt 字号适配出图尺寸（宽约 3.5 英寸，高约 4 英寸）
ggsave(file.path(out_dir, "Fig5D_ANOVA_EffectSize_Heatmap.pdf"),
       p_heat, width = 2.5, height = 3, device = cairo_pdf)
ggsave(file.path(out_dir, "Fig5D_ANOVA_EffectSize_Heatmap.png"),
       p_heat, width = 2.5, height = 3, dpi = 300)

cat("Fig 5D 热图更新完成（蓝白红，6pt 字号），输出目录：", out_dir, "\n")
