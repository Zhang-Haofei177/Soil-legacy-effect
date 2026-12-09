# ============================================================
# 计算氮循环基因相对 CK 的 log2FC 及显著性，并绘制三角形面板
# ============================================================

suppressPackageStartupMessages({
  library(readr)
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(patchwork)
})

setwd("E:/Github/Soil-legacy-effect-figures/")

## 新建独立输出路径，不覆盖原有 Fig6_FigS11/ 的输出
out_dir <- "Fig6_FigS11/Fig6AB_triangle_layout/"
if (!dir.exists(out_dir)) dir.create(out_dir, recursive = TRUE)

## ---- 1. 读取并整理数据 ----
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

## ---- 2. 转为长格式并过滤 ----
long_dat <- gene_dat %>%
  pivot_longer(cols = all_of(genes),
               names_to = "gene", values_to = "abundance") %>%
  filter(!is.na(abundance), abundance > 0) %>%
  mutate(log_val = log10(abundance))

## ---- 3. 计算均值与 log2FC ----
mean_dat <- long_dat %>%
  group_by(gene, Niche, treatment) %>%
  summarise(mean_abund = mean(abundance), .groups = "drop") %>%
  pivot_wider(names_from = treatment, values_from = mean_abund) %>%
  mutate(
    log2FC_M   = log2(M / CK),
    log2FC_NPK = log2(NPK / CK)
  )

## ---- 4. 计算显著性 (t检验 + BH校正) ----
sig_dat <- long_dat %>%
  group_by(gene, Niche) %>%
  summarise(
    p_M_CK   = tryCatch(t.test(log_val[treatment == "M"], log_val[treatment == "CK"])$p.value, error = function(e) NA),
    p_NPK_CK = tryCatch(t.test(log_val[treatment == "NPK"], log_val[treatment == "CK"])$p.value, error = function(e) NA),
    .groups = "drop"
  ) %>%
  mutate(
    p_M_CK_BH   = p.adjust(p_M_CK, method = "BH"),
    p_NPK_CK_BH = p.adjust(p_NPK_CK, method = "BH")
  )

assign_star <- function(p) {
  ifelse(is.na(p), "ns",
         ifelse(p < 0.001, "***",
                ifelse(p < 0.01, "**",
                       ifelse(p < 0.05, "*", "ns"))))
}

## ---- 5. 合并数据并整理绘图格式 ----
plot_dat <- mean_dat %>%
  left_join(sig_dat, by = c("gene", "Niche")) %>%
  mutate(
    star_M   = assign_star(p_M_CK_BH),
    star_NPK = assign_star(p_NPK_CK_BH)
  )

## x_pos 按生态位从左到右；y_pos 第一行为 PM、第二行为 NPK
triangle_dat <- plot_dat %>%
  dplyr::select(gene, Niche, log2FC_M, log2FC_NPK, star_M, star_NPK) %>%
  pivot_longer(cols = c(log2FC_M, log2FC_NPK),
               names_to = "Comparison", values_to = "log2FC") %>%
  mutate(
    Comparison = ifelse(Comparison == "log2FC_M", "PM vs CK", "NPK vs CK"),
    star       = ifelse(Comparison == "PM vs CK", star_M, star_NPK),
    y_pos = ifelse(Comparison == "PM vs CK", 2, 1),   # 第一行 PM，第二行 NPK
    x_pos = case_when(                                  # 左->右 RZS,RS,RE,NE
      Niche == "RZS" ~ 1,
      Niche == "RS"  ~ 2,
      Niche == "RE"  ~ 3,
      Niche == "NE"  ~ 4
    )
  )

write.csv(triangle_dat,
          file.path(out_dir, "Fig6AB_triangle_data.csv"),
          row.names = FALSE)

## ============================================================
## ---- 6. 新配色 + 8pt星号 + 底边对齐 + 图例修复 ----
## ============================================================

# 【修改】替换为你指定的新配色
niche_colors <- c(
  "RZS" = "#C46766",  
  "RS"  = "#EAD2D8",  
  "RE"  = "#D6EEF4",  
  "NE"  = "#648BB1"   
)

plot_triangle_panel <- function(gene_name, dat) {
  df <- dat %>% filter(gene == gene_name)
  if (nrow(df) == 0) return(NULL)
  
  # 计算 y 轴偏移：上调(正三角)向上平移，下调(倒三角)向下平移
  # 0.12 是微调值，目的是让正三角底边和倒三角顶边齐平
  df <- df %>%
    mutate(
      y_plot = y_pos + ifelse(log2FC > 0, 0.12, -0.12)
    )
  
  p <- ggplot(df, aes(x = x_pos, y = y_plot)) +
    geom_point(aes(shape = log2FC > 0, fill = Niche),
               size = 7, color = "grey30", stroke = 0.8) +
    scale_shape_manual(values = c(`TRUE` = 24, `FALSE` = 25), guide = "none") +
    
    scale_fill_manual(
      values = niche_colors, 
      name = "Niche",
      guide = guide_legend(override.aes = list(shape = 24, color = "grey30", size = 5))
    ) +
    
    # vjust = 0.5 使文本在三角形正中央，加粗防止浅色背景看不清
    # 修改后：调大字号（比如调大到 12pt），并确保加粗
    geom_text(aes(label = ifelse(star != "ns", star, "")),
              vjust = 0.5,
              size = 12 / .pt, color = "white", fontface = "bold") +
    
    scale_x_continuous(breaks = 1:4,
                       labels = c("RZS", "RS", "RE", "NE"),
                       limits = c(0.5, 4.5), position = "top") +
    scale_y_continuous(breaks = c(2, 1),
                       labels = c("PM", "NPK"),
                       limits = c(0.5, 2.5)) +
    labs(title = gene_name, x = NULL, y = NULL) +
    theme_bw(base_size = 10) +
    theme(
      panel.grid.major = element_blank(),
      panel.grid.minor = element_blank(),
      axis.text.x.top = element_text(angle = 0, hjust = 0.5, face = "bold"),
      axis.text.y     = element_text(face = "bold"),
      plot.title      = element_text(hjust = 0.5, face = "bold.italic", size = 12),
      legend.position = "right"
    )
  return(p)
}

## ---- 7. 输出单基因面板图 ----
for (g in genes) {
  p <- plot_triangle_panel(g, triangle_dat)
  if (!is.null(p)) {
    ggsave(file.path(out_dir, paste0("Triangle_", g, ".pdf")),
           p, width = 3.2, height = 2.8, device = cairo_pdf)
  }
}

## ---- 8. 合并生成总图 ----
all_plots <- lapply(genes, function(g) plot_triangle_panel(g, triangle_dat))
all_plots <- all_plots[!sapply(all_plots, is.null)]

combined_plot <- wrap_plots(all_plots, ncol = 5) +
  plot_layout(guides = "collect") &
  theme(legend.position = "right")

combined_plot
ggsave(file.path(out_dir, "Fig6AB_triangles.pdf"),
       combined_plot, width = 10, height = 7.5, device = cairo_pdf)

cat("三角形面板计算与绘图完成！输出目录：", out_dir, "\n")
