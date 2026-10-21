# ============================================================
# Fig. 5E：基因丰度与 PC1/PC2 相关热图（显示横轴标签）
# ============================================================

suppressPackageStartupMessages({
  library(readr)
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(scales)
})

setwd("E:/施肥类型的遗留效应")
out_dir <- "08_Figures/N genes/Fig.5E"
if (!dir.exists(out_dir)) dir.create(out_dir, recursive = TRUE)

## ---- 1. 读取并整理基因数据 ----
gene_raw <- read_csv("00_RawData/GeneAbundance/每克样本中功能基因拷贝数.csv",
                     show_col_types = FALSE)

gene_dat <- gene_raw %>%
  mutate(
    treatment  = gsub("\\..*", "", group),
    Niche_full = gsub("^[A-Z0-9]+\\.", "", group),
    rep_id = sub(".*\\.", "", sample),
    sample_key = paste0(treatment, "_", rep_id)
  ) %>%
  filter(treatment %in% c("CK", "M", "NPK")) %>%
  mutate(
    Niche = factor(Niche_full,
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

## ---- 2. 读取 PC1/PC2 数据 ----
res_scores <- read_csv("08_Figures/Section3_Strategy/RES/RES_sample_scores.csv",
                       show_col_types = FALSE)

pc_key <- res_scores %>%
  mutate(sample_key = paste0(sub("_.*", "", as.character(sample)), "_",
                             sub(".*_", "", as.character(sample)))) %>%
  dplyr::select(sample_key, PC1, PC2)

## ---- 3. 合并数据并计算相关性 ----
merged_dat <- long_dat %>%
  left_join(pc_key, by = "sample_key") %>%
  filter(!is.na(PC1), !is.na(PC2))

cor_res <- merged_dat %>%
  group_by(gene, Niche) %>%
  summarise(
    r_PC1 = tryCatch(cor(log_val, PC1, method = "pearson"), error = function(e) NA),
    p_PC1 = tryCatch(cor.test(log_val, PC1)$p.value, error = function(e) NA),
    r_PC2 = tryCatch(cor(log_val, PC2, method = "pearson"), error = function(e) NA),
    p_PC2 = tryCatch(cor.test(log_val, PC2)$p.value, error = function(e) NA),
    .groups = "drop"
  )

# FDR-BH 校正
cor_res <- cor_res %>%
  mutate(
    p_PC1_BH = p.adjust(p_PC1, method = "BH"),
    p_PC2_BH = p.adjust(p_PC2, method = "BH")
  )

write.csv(cor_res, file.path(out_dir, "Gene_PC_Correlation_Results.csv"), row.names = FALSE)

## ---- 4. 整理热图数据格式 ----
heat_dat <- cor_res %>%
  dplyr::select(gene, Niche, starts_with("r_"), starts_with("p_"), ends_with("_BH")) %>%
  pivot_longer(
    cols = c(r_PC1, r_PC2),
    names_to = "PC_Axis",
    values_to = "r_value"
  ) %>%
  mutate(
    p_value = case_when(
      PC_Axis == "r_PC1" ~ p_PC1_BH,
      PC_Axis == "r_PC2" ~ p_PC2_BH
    ),
    PC_Axis = gsub("r_", "", PC_Axis),
    # ns 显示为空
    Star = case_when(
      is.na(p_value) ~ "",
      p_value < 0.001 ~ "***",
      p_value < 0.01  ~ "**",
      p_value < 0.05  ~ "*",
      TRUE            ~ ""
    )
  )

# 设定基因和分面顺序
gene_order <- c(
  "nifH",
  "amoA_archaea", "amoA_becteria", "comammoxA", "nxrA",
  "napA", "nirS", "nirK", "qnorB", "nosZ",
  "hzsB", "Anammox_Bacteria",
  "rRNA"
)

heat_dat <- heat_dat %>%
  mutate(
    gene = factor(gene, levels = rev(gene_order)),
    Niche = factor(Niche, levels = c("RZS", "RS", "RE", "NE")),
    PC_Axis = factor(PC_Axis, levels = c("PC1", "PC2"))
  )

## ---- 5. 绘制热图 ----
p_heat <- ggplot(heat_dat, aes(x = PC_Axis, y = gene, fill = r_value)) +
  geom_tile(color = "white", linewidth = 0.5) +
  scale_fill_gradient2(
    low = "#2166AC", mid = "white", high = "#B2182B",
    midpoint = 0,
    limits = c(-1, 1),
    oob = scales::squish,
    name = "Pearson's r",
    na.value = "grey90"
  ) +
  geom_text(aes(label = Star), size = 2.1, color = "black") +
  facet_wrap(~ Niche, nrow = 1) +
  labs(x = NULL, y = NULL) +
  theme_minimal(base_size = 6) +
  theme(
    panel.grid       = element_blank(),
    # 【修改点】：恢复 x 轴标签，字号设为 6pt
    axis.text.x      = element_text(size = 6, color = "black", margin = margin(t = 2)),
    axis.ticks.x     = element_blank(),
    axis.text.y      = element_text(face = "italic", size = 6, color = "black"),
    strip.text       = element_text(size = 6, face = "bold", color = "black", margin = margin(b = 3)),
    legend.position  = "right",
    legend.title     = element_text(size = 6, color = "black"),
    legend.text      = element_text(size = 6, color = "black"),
    plot.margin      = margin(5, 5, 5, 5)
  )
p_heat
ggsave(file.path(out_dir, "Fig5E_Gene_PC_Correlation_Heatmap.pdf"),
       p_heat, width = 4.5, height = 4, device = cairo_pdf)
ggsave(file.path(out_dir, "Fig5E_Gene_PC_Correlation_Heatmap.png"),
       p_heat, width = 4.5, height = 4, dpi = 300)

cat("Fig 5E 完成（已恢复横轴标签）！输出目录：", out_dir, "\n")
