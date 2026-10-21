# ================== 加载必要包 ==================
library(linkET)       # 提供 correlate 和 mantel_test
library(tidyverse)    # 数据处理
library(Hmisc)        # 相关性计算
library(readr)        # 读取数据
library(vegan)        # 距离计算
library(openxlsx)     # 导出结果
library(RColorBrewer) # 调色板
library(patchwork)    # 组合图形（可选）

# 设置工作目录
setwd("E:/施肥类型的遗留效应")

# 输出目录
output_dir <- "08_Figures/Fig_1_soil_legacy"
if (!dir.exists(output_dir)) {
  dir.create(output_dir, recursive = TRUE)
}

# 全局设置
base_font_family <- "sans"
base_font_size <- 6
base_linewidth <- 0.5
set.seed(123)

# ================== 数据读取 ==================
group <- read.csv("00_RawData/Metadata/group.csv", header = T, row.names = 1)
group_O <- group[grepl("Original", group$Niche), ]

soil <- read.csv("00_RawData/SoilProperties/土壤性质.csv", header = T, row.names = 1)
soil_O <- soil[rownames(group_O), ]

rhi <- read.csv("00_RawData/ASV_tables/Rhizobia_ASV.csv", header = T, row.names = 1)
rhi_O <- rhi[rownames(soil_O)]
amf <- read.csv("00_RawData/ASV_tables/AMF_ASV.csv", header = T, row.names = 1)
amf_O <- amf[rownames(soil_O)]

# ================== 数据预处理 ==================
env <- soil_O %>% select(-group, -Treatment, -Niche)

rhi_t <- as.data.frame(t(rhi_O))
amf_t <- as.data.frame(t(amf_O))

stopifnot(all(rownames(rhi_t) == rownames(amf_t)))
stopifnot(all(rownames(env) == rownames(rhi_t)))

env_scaled <- scale(env)

# ================== 合并两个群落矩阵 ==================
combined_spec <- cbind(rhi_t, amf_t)
n_rhi <- ncol(rhi_t)
n_amf <- ncol(amf_t)

spec_select_list <- list(
  Rhizobia = 1:n_rhi,
  AMF = (n_rhi + 1):(n_rhi + n_amf)
)

# ================== 环境因子间相关性分析（含 p 值校正） ==================
mdata <- correlate(env_scaled, method = "spearman")
cor_matrix <- mdata$r
p_matrix <- mdata$p
# 对 p 值进行 BH 校正
p_matrix <- matrix(p.adjust(as.vector(p_matrix), method = "BH"),
                   nrow = nrow(p_matrix),
                   dimnames = dimnames(p_matrix))
# ================== 导出 Spearman 相关性结果 ==================
# 长格式完整矩阵
cor_long_full <- as.data.frame(cor_matrix) %>%
  rownames_to_column("Var1") %>%
  pivot_longer(-Var1, names_to = "Var2", values_to = "r")

p_long_full <- as.data.frame(p_matrix) %>%
  rownames_to_column("Var1") %>%
  pivot_longer(-Var1, names_to = "Var2", values_to = "p_adj")

cor_result <- left_join(cor_long_full, p_long_full, by = c("Var1", "Var2")) %>%
  mutate(
    stars = case_when(
      p_adj < 0.001 ~ "***",
      p_adj < 0.01  ~ "**",
      p_adj < 0.05  ~ "*",
      TRUE          ~ ""
    ),
    r = ifelse(Var1 == Var2, 1, r),
    p_adj = ifelse(Var1 == Var2, NA, p_adj)
  )

write.csv(cor_result, 
          file = file.path(output_dir, "Soil_env_Spearman_correlation_full.csv"),
          row.names = FALSE)

# 宽格式矩阵（可选）
write.csv(cor_matrix, 
          file = file.path(output_dir, "Soil_env_Spearman_correlation_matrix_r.csv"))
write.csv(p_matrix, 
          file = file.path(output_dir, "Soil_env_Spearman_correlation_matrix_p_adj.csv"))

cat("Spearman correlation results saved.\n")
# 转换为长格式用于绘图
cor_long <- cor_matrix %>%
  as.data.frame() %>%
  rownames_to_column("Var1") %>%
  pivot_longer(-Var1, names_to = "Var2", values_to = "r") %>%
  mutate(abs_r = abs(r))

p_long <- p_matrix %>%
  as.data.frame() %>%
  rownames_to_column("Var1") %>%
  pivot_longer(-Var1, names_to = "Var2", values_to = "p")

plot_data <- left_join(cor_long, p_long, by = c("Var1", "Var2"))

var_levels <- rownames(cor_matrix)
# 仅保留下三角（type = "lower"）
plot_data <- plot_data %>%
  filter(as.numeric(factor(Var1, levels = var_levels)) >
           as.numeric(factor(Var2, levels = var_levels)))

plot_data$Var1 <- factor(plot_data$Var1, levels = var_levels)
plot_data$Var2 <- factor(plot_data$Var2, levels = var_levels)

# ================== Mantel test（含 p 值校正） ==================
mantel <- mantel_test(
  spec = combined_spec,
  env = env_scaled,
  spec_select = spec_select_list
)
mantel$p_adj <- p.adjust(mantel$p, method = "BH")

# 按照参考脚本定义分组（使用校正后的 p 值）
mantel <- mantel %>%
  mutate(
    r_abs = abs(r),
    rd = cut(r_abs, breaks = c(-Inf, 0.2, 0.4, Inf),
             labels = c("< 0.2", "0.2-0.4", ">= 0.4")),
    pd = cut(p_adj, breaks = c(-Inf, 0.01, 0.05, Inf),
             labels = c("< 0.01", "0.01 - 0.05", ">= 0.05")),
    rf = cut(r, breaks = c(-Inf, 0, Inf),
             labels = c("< 0", "> 0"))
  )

# 导出结果
write.csv(mantel, file.path(output_dir, "Mantel_test_results_adjusted.csv"), row.names = FALSE)
# ================== 可视化（下三角 + 边框 + 汇聚式 Mantel 连线） ==================
library(reshape2)   # 确保已加载

# 准备数据：下三角，不含对角线
var_names <- rownames(cor_matrix)
n_env <- length(var_names)

long_r <- melt(cor_matrix, varnames = c("Var1", "Var2"), value.name = "r")
long_p <- melt(p_matrix, varnames = c("Var1", "Var2"), value.name = "p")

plot_data <- left_join(long_r, long_p, by = c("Var1", "Var2")) %>%
  mutate(
    idx1 = match(Var1, var_names),   # 行索引（y 轴）
    idx2 = match(Var2, var_names)    # 列索引（x 轴）
  ) %>%
  filter(idx1 > idx2) %>%            # 下三角（不含对角线），如需包含对角线改为 >=
  mutate(
    abs_r = abs(r),
    stars = case_when(
      p < 0.001 ~ "***",
      p < 0.01  ~ "**",
      p < 0.05  ~ "*",
      TRUE      ~ ""
    )
  )

# 定义群落点坐标（靠近热图右侧，避免过度拉伸）
#point_coords <- data.frame(spec = c("Rhizobia", "AMF"),x = n_env + c(1.5, 2.5),
#                           y = c(floor((n_env + 1)/2) - 0.5, ceiling((n_env + 1)/2) + 0.5))
point_coords <- data.frame(spec = c("Rhizobia", "AMF"),
                           x = c(15,18),
                           y = c(5,8))
# Mantel 曲线坐标
mantel_curve <- mantel %>%
  mutate(
    env_idx = match(env, var_names),
    x_start = env_idx,
    y_start = env_idx,
    x_end = point_coords$x[match(spec, point_coords$spec)],
    y_end = point_coords$y[match(spec, point_coords$spec)]
  )

# 环境因子起点小点
env_points <- data.frame(x = 1:n_env, y = 1:n_env)

# 确保 mantel_curve$pd 是因子
mantel_curve$pd <- factor(mantel_curve$pd, 
                          levels = c("< 0.01", "0.01 - 0.05", ">= 0.05"))

p1 <- ggplot() +
  # 底层白色方块（仅用于边框）
  geom_tile(data = plot_data, aes(x = idx2, y = idx1,width = 1,height = 1), 
            fill = "white", color = "grey") +
  
  # 热图色块：使用 fill 映射连续 r，边框灰色
  geom_tile(data = plot_data,
            aes(x = idx2, y = idx1, fill = r,
                width = abs_r, height = abs_r),
            color = "grey", linewidth = 0.1) +
  
  # 显著性星号
  geom_text(data = plot_data,
            aes(x = idx2, y = idx1, label = stars),
            size = 2, color = "black", family = base_font_family) +
  
  # 环境因子起点小点
  geom_point(data = env_points,
             aes(x = x, y = y),
             shape = 19, size = 1, color = "black") +
  
  # Mantel 曲线（颜色映射分类 pd）
  geom_curve(data = mantel_curve,
             aes(x = x_start, y = y_start, xend = x_end, yend = y_end,
                 colour = pd, linewidth = rd, linetype = rf),
             curvature = 0.2, alpha = 1, inherit.aes = FALSE) +
  
  # 群落点
  geom_point(data = point_coords,
             aes(x = x, y = y),
             shape = 19, size = 3, color = "black") +
  geom_text(data = point_coords,
            aes(x = x, y = y, label = spec),
            hjust = -0.3, vjust = 0.5, size = 3, family = base_font_family) +
  scale_fill_gradientn(colors = rev(brewer.pal(9, "RdYlBu")),# ========== 关键：两个独立的颜色标度 ==========# 连续填充色标（热图方块）
                     limits = c(-1, 1), name = "Spearman's r") +
  
  # 离散颜色标尺（Mantel 曲线）
  scale_colour_manual(values = c("< 0.01" = '#E4837C',
                                 "0.01 - 0.05" = '#3F68A1',
                                 ">= 0.05" = '#CFCECC'),
                      name = "Mantel's p") +
  
  # 线宽与线型标尺
  scale_linewidth_manual(values = c("< 0.2" = 0.05, "0.2-0.4" = 0.2, ">= 0.4" = 0.4),
                         name = "Mantel's |r|") +
  scale_linetype_manual(values = c("< 0" = "dashed", "> 0" = "solid"),
                        name = "Mantel's r") +
  
  # 坐标轴
  scale_x_continuous(breaks = 1:n_env, labels = var_names,
                     limits = c(0.5, n_env + 3.5), expand = c(0, 0)) +
  scale_y_continuous(breaks = 1:n_env, labels = var_names,
                     limits = c(0.5, n_env + 0.5), expand = c(0, 0)) +
  
  theme_minimal(base_family = base_font_family, base_size = base_font_size) +
  theme(
    panel.grid = element_blank(),
    axis.text.x = element_text(angle = 90, hjust = 1),
    axis.text.y = element_text(angle = 0, hjust = 1),
    axis.title = element_blank(),
    legend.key.size = unit(0.4, "cm"),
    legend.title = element_text(size = base_font_size),
    legend.text = element_text(size = base_font_size - 1),
    legend.position = "right",
    aspect.ratio = 0.8
  ) +
  guides(
    fill = guide_colorbar(title = "Spearman's r", order = 4),
    colour = guide_legend(title = "Mantel's p", 
                          override.aes = list(linewidth = 1), order = 1),
    linewidth = guide_legend(title = "Mantel's |r|", 
                             override.aes = list(colour = "grey35"), order = 2),
    linetype = guide_legend(title = "Mantel's r", 
                            override.aes = list(colour = "grey35"), order = 3)
  )

print(p1)

# 保存图片
ggsave(filename = file.path(output_dir, "Fig.1H_Mantel_test_heatmap_size_dynamic.pdf"),
       plot = p1, width = 100, height = 100, units = "mm", device = "pdf",dpi = 300)
ggsave(filename = file.path(output_dir, "Fig.1H_Mantel_test_heatmap_size_dynamic.png"),
       plot = p1, width = 100, height = 100, units = "mm", dpi = 300)

# ================== 比较同一类别内两个群落的 Mantel r 差异 ==================
library(dplyr)
library(tidyr)
library(ggplot2)

# 假设 mantel 数据框已存在，包含列：spec, env, r, p 等

# 1. 定义类别（排除 pH 和 EMF）
nutrient_vars <- c("TN", "NH4_N", "NO3_N", "MBN", "TC", "OM", "MBC",
                   "TP", "AP", "TK", "AK")
enzyme_vars <- c("APP", "LAP", "NAG", "Urease", "BG", "CBH", "BX", "AKP")

# 2. 整理数据：筛选变量，添加类别，并转换为宽格式
mantel_wide <- mantel %>%
  filter(env %in% c(nutrient_vars, enzyme_vars)) %>%
  mutate(category = ifelse(env %in% nutrient_vars, "Nutrient", "Enzyme")) %>%
  select(spec, env, r, category) %>%
  pivot_wider(names_from = spec, values_from = r) %>%
  # 确保列名正确
  rename(Rhizobia = Rhizobia, AMF = AMF)  # 根据实际列名调整

# 3. 统计检验：分别对 Enzyme 和 Nutrient 类别，比较 Rhizobia 与 AMF 的 r 值（配对 Wilcoxon 检验）
cat("===== 配对 Wilcoxon 检验结果 =====\n")
# Enzyme 类别
enz_data <- mantel_wide %>% filter(category == "Enzyme")
test_enz <- wilcox.test(enz_data$Rhizobia, enz_data$AMF, paired = TRUE)
enz_p <- test_enz$p.value
enz_med_rhiz <- median(enz_data$Rhizobia)
enz_med_amf <- median(enz_data$AMF)
cat("\n【Enzyme 类别】\n")
cat("Rhizobia r 中位数 =", enz_med_rhiz, "\n")
cat("AMF r 中位数 =", enz_med_amf, "\n")
cat("p 值 =", enz_p, "\n")

# Nutrient 类别
nut_data <- mantel_wide %>% filter(category == "Nutrient")
test_nut <- wilcox.test(nut_data$Rhizobia, nut_data$AMF, paired = TRUE)
nut_p <- test_nut$p.value
nut_med_rhiz <- median(nut_data$Rhizobia)
nut_med_amf <- median(nut_data$AMF)
cat("\n【Nutrient 类别】\n")
cat("Rhizobia r 中位数 =", nut_med_rhiz, "\n")
cat("AMF r 中位数 =", nut_med_amf, "\n")
cat("p 值 =", nut_p, "\n")

# 构建用于图中标注的标签数据框
label_data <- data.frame(
  category = c("Nutrient", "Enzyme"),
  label = c(
    sprintf("Median Rhizobia = %.3f\nMedian AMF = %.3f\nWilcoxon p = %s",
            nut_med_rhiz, nut_med_amf, format.pval(nut_p, digits = 3, eps = 0.001)),
    sprintf("Median Rhizobia = %.3f\nMedian AMF = %.3f\nWilcoxon p = %s",
            enz_med_rhiz, enz_med_amf, format.pval(enz_p, digits = 3, eps = 0.001))
  )
)

# 4. 可视化：分面箱线图
# 将宽格式转换为长格式
mantel_long <- mantel_wide %>%
  pivot_longer(cols = c(Rhizobia, AMF), names_to = "Community", values_to = "r")

# 设置因子水平顺序
mantel_long$Community <- factor(mantel_long$Community, levels = c("Rhizobia", "AMF"))
mantel_long$category <- factor(mantel_long$category, levels = c("Nutrient", "Enzyme"))

p_box <- ggplot(mantel_long, aes(x = Community, y = r, fill = Community)) +
  geom_boxplot(
    width = 0.5, 
    alpha = 0.6, 
    outlier.shape = NA,
    size = 0.5 / ggplot2::.pt,   # 箱线图边框、须线等线条 0.5pt
    fatten = 1                   # 中位数线与箱线图边框等粗（默认为2倍）
  ) +
  geom_jitter(
    aes(color = Community), 
    width = 0.1, 
    size = 2,                    # 点的大小（单位 mm，非线条）
    alpha = 0.8
  ) +
  facet_wrap(~ category, scales = "fixed") +
  geom_text(
    data = label_data,
    aes(x = Inf, y = Inf, label = label),
    hjust = 1.1, vjust = 1.1,
    size = 6 / ggplot2::.pt,     # 文本 6pt（转换为 mm）
    inherit.aes = FALSE
  ) +
  scale_fill_manual(values = c("Rhizobia" = "#3162A0", "AMF" = "#3FBDA7")) +
  scale_color_manual(values = c("Rhizobia" = "#3162A0", "AMF" = "#3FBDA7")) +
  labs(x = "Microbial community", y = "Mantel r") +
  theme_bw(base_size = 6) +                  # 全局基础字号 6pt（主题文本）
  theme(
    legend.position = "none",
    strip.text = element_text(face = "bold"),
    line = element_line(size = 0.5 / ggplot2::.pt)  # 所有主题线条 0.5pt
  )
p_box

# 保存图片
ggsave(filename = file.path(output_dir, "Fig.1G_Mantel_r_boxplot_facet.pdf"),
       plot = p_box, width = 40, height = 40, units = "mm",dpi = 300)
ggsave(filename = file.path(output_dir, "Fig.1G_Mantel_r_boxplot_facet.png"),
       plot = p_box, width = 40, height = 40, units = "mm", dpi = 300)


# 5. 输出统计结果到文件
sink(file.path(output_dir, "Fig.1G_Mantel_community_comparison_stats.txt"))
cat("===== 同一类别内两个群落的 Mantel r 比较 =====\n\n")
cat("【Enzyme 类别】配对 Wilcoxon 检验\n")
cat("Rhizobia 中位数:", median(enz_data$Rhizobia), "\n")
cat("AMF 中位数:", median(enz_data$AMF), "\n")
cat("p 值:", test_enz$p.value, "\n\n")
cat("【Nutrient 类别】配对 Wilcoxon 检验\n")
cat("Rhizobia 中位数:", median(nut_data$Rhizobia), "\n")
cat("AMF 中位数:", median(nut_data$AMF), "\n")
cat("p 值:", test_nut$p.value, "\n")
sink()
