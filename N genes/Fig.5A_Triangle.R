# ============================================================
# 计算氮循环基因相对 CK 的 log2FC 及显著性，并绘制三角形面板
# ============================================================

suppressPackageStartupMessages({
  library(readr)
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(patchwork)
  library(scales) # 需要用到 squish
})

setwd("E:/施肥类型的遗留效应")
out_dir <- "08_Figures/N genes/Triangle_Plots"
if (!dir.exists(out_dir)) dir.create(out_dir, recursive = TRUE)

## ---- 1. 读取并整理数据 ---- (与原脚本相同)
gene_raw <- read_csv("00_RawData/GeneAbundance/每克样本中功能基因拷贝数.csv",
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
           "amoA_archaea", "amoA_becteria", "nxrA", "comammoxA",
           "napA", "nirS", "nirK", "qnorB", "nosZ", "rRNA")

## ---- 2. 转为长格式并过滤 ---- (与原脚本相同)
long_dat <- gene_dat %>%
  pivot_longer(cols = all_of(genes),
               names_to = "gene", values_to = "abundance") %>%
  filter(!is.na(abundance), abundance > 0) %>%
  mutate(log_val = log10(abundance))

## ---- 3. 计算均值与 log2FC ---- (与原脚本相同)
mean_dat <- long_dat %>%
  group_by(gene, Niche, treatment) %>%
  summarise(mean_abund = mean(abundance), .groups = "drop") %>%
  pivot_wider(names_from = treatment, values_from = mean_abund) %>%
  mutate(
    log2FC_M   = log2(M / CK),
    log2FC_NPK = log2(NPK / CK)
  )

## ---- 4. 计算显著性 (t检验 + BH校正) ---- (与原脚本相同)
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

## ---- 5. 合并数据并整理绘图格式 ---- (与原脚本相同)
plot_dat <- mean_dat %>%
  left_join(sig_dat, by = c("gene", "Niche")) %>%
  mutate(
    star_M   = assign_star(p_M_CK_BH),
    star_NPK = assign_star(p_NPK_CK_BH)
  )

triangle_dat <- plot_dat %>%
  dplyr::select(gene, Niche, log2FC_M, log2FC_NPK, star_M, star_NPK) %>%
  pivot_longer(cols = c(log2FC_M, log2FC_NPK),
               names_to = "Comparison", values_to = "log2FC") %>%
  mutate(
    Comparison = ifelse(Comparison == "log2FC_M", "M vs CK", "NPK vs CK"),
    star = ifelse(Comparison == "M vs CK", star_M, star_NPK),
    x_pos = ifelse(Comparison == "M vs CK", 1, 2),
    y_pos = case_when(
      Niche == "RZS" ~ 4,
      Niche == "RS"  ~ 3,
      Niche == "RE"  ~ 2,
      Niche == "NE"  ~ 1
    )
  )

write.csv(triangle_dat, file.path(out_dir, "Triangle_Plot_Data.csv"), row.names = FALSE)

## ============================================================
## ---- 6. 【修改部分】计算全局色阶，并更新绘图函数 ----
## ============================================================

# 1. 计算所有基因中 log2FC 绝对值的最大值
global_max_fc <- max(abs(triangle_dat$log2FC), na.rm = TRUE)

# 2. 向上取整到最近的 0.5，让图例（色阶）更美观
global_limit <- ceiling(global_max_fc * 2) / 2 

cat("所有基因中最大的 |log2FC| 为:", round(global_max_fc, 2), 
    "，统一色阶范围设定为: -", global_limit, " 到 ", global_limit, "\n", sep = "")

plot_triangle_panel <- function(gene_name, dat, limit_val) {
  df <- dat %>% filter(gene == gene_name)
  if (nrow(df) == 0) return(NULL)
  
  # 计算星号的垂直偏移量
  df$star_vjust <- ifelse(df$log2FC > 0, -0.8, 1.8)
  
  p <- ggplot(df, aes(x = x_pos, y = y_pos)) +
    geom_point(aes(shape = log2FC > 0, fill = log2FC), 
               size = 7, color = "grey30", stroke = 0.8) +
    scale_shape_manual(values = c(`TRUE` = 24, `FALSE` = 25), guide = "none") +
    
    # 【关键修改】统一使用传入的 limit_val
    scale_fill_gradient2(low = "#2166AC", mid = "white", high = "#B2182B", 
                         midpoint = 0, 
                         limits = c(-limit_val, limit_val), # 使用全局统一标尺
                         oob = scales::squish,
                         name = "log2FC") +
    
    geom_text(aes(label = ifelse(star != "ns", star, ""), 
                  vjust = star_vjust), 
              size = 3.5, color = "black") +
    scale_x_continuous(breaks = c(1, 2), labels = c("M/CK", "NPK/CK"), 
                       limits = c(0.5, 2.5), position = "top") +
    scale_y_continuous(breaks = c(4, 3, 2, 1), labels = c("RZS", "RS", "RE", "NE"), 
                       limits = c(0.5, 4.5)) +
    labs(title = gene_name, x = NULL, y = NULL) +
    theme_bw(base_size = 10) +
    theme(
      panel.grid.major = element_blank(),
      panel.grid.minor = element_blank(),
      axis.text.x.top = element_text(angle = 0, hjust = 0.5, face = "bold"),
      axis.text.y = element_text(face = "bold"),
      plot.title = element_text(hjust = 0.5, face = "bold.italic", size = 12),
      legend.position = "none"
    )
  return(p)
}

## ---- 7. 输出单基因面板图 ----
for (g in genes) {
  # 传入全局的 global_limit
  p <- plot_triangle_panel(g, triangle_dat, limit_val = global_limit)
  if (!is.null(p)) {
    ggsave(file.path(out_dir, paste0("Triangle_", g, ".pdf")),
           p, width = 2, height = 2.5, device = cairo_pdf)
  }
}

## ---- 8. 合并生成总图 (供预览，带图例) ----
all_plots <- lapply(genes, function(g) {
  p <- plot_triangle_panel(g, triangle_dat, limit_val = global_limit)
  # 为了让合并图有统一图例，这里打开一个图的图例
  if(g == genes[1] && !is.null(p)) {
    p <- p + theme(legend.position = "right")
  }
  p
})
all_plots <- all_plots[!sapply(all_plots, is.null)]

combined_plot <- wrap_plots(all_plots, ncol = 5) +
  plot_layout(guides = "collect") & 
  theme(legend.position = "right")
combined_plot
ggsave(file.path(out_dir, "Triangle_Combined_Preview.pdf"),
       combined_plot, width = 11, height = 7, device = cairo_pdf)
ggsave(file.path(out_dir, "Triangle_Combined_Preview.png"),
       combined_plot, width = 11, height = 7, dpi = 300)

cat("三角形面板计算与绘图完成！输出目录：", out_dir, "\n")
