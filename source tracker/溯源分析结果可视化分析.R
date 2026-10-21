# =============================================================================
# SourceTracker 溯源结果可视化
# 读取各部位作为"汇"的溯源比例，按处理(CK/M/NPK)求均值，绘制堆叠柱状图
# =============================================================================

rm(list = ls())
library(ggplot2)
library(dplyr)
library(tidyr)
library(stringr)

# 设置路径
source_dir <- "E:/施肥类型的遗留效应/08_Figures/source tracker/Rhi_legacy/"
output_dir <- "E:/施肥类型的遗留效应/08_Figures/source tracker/"
if (!dir.exists(output_dir)) dir.create(output_dir, recursive = TRUE)

# 定义5个部位（汇）及对应文件名
targets <- c("Ori", "RZ", "RH", "RT", "Nod")
file_pattern <- function(target) paste0("sourceTracker_", target, ".txt")

# 读取并合并所有数据
all_data <- list()

for (target in targets) {
  file_path <- file.path(source_dir, file_pattern(target))
  if (!file.exists(file_path)) {
    warning("File not found: ", file_path)
    next
  }
  
  # 读取文件（行名是样本名，列是源）
  dat <- read.table(file_path, header = TRUE, row.names = 1, quote = "\t", check.names = FALSE)
  
  # 提取处理信息（从行名中提取 CK, M, NPK）
  dat$Sample <- rownames(dat)
  dat$Treatment <- str_extract(dat$Sample, "CK|M|NPK")
  
  # 按处理求各列的均值（除去Sample和Treatment列）
  cols <- setdiff(names(dat), c("Sample", "Treatment"))
  mean_dat <- dat %>%
    group_by(Treatment) %>%
    summarise(across(all_of(cols), mean, na.rm = TRUE)) %>%
    mutate(Target = target)   # 标记目标部位
  
  all_data[[target]] <- mean_dat
}

# 合并所有目标部位的数据
combined <- bind_rows(all_data) %>%
  pivot_longer(cols = -c(Treatment, Target), names_to = "Source", values_to = "Proportion")

# 调整因子顺序（确保图例和堆叠顺序一致）
combined$Source <- factor(combined$Source, 
                          levels = c("Original","Rootzone","Rhizosphere", "Root", "Nodule", "Unknown"))
# 处理顺序
combined$Treatment <- factor(combined$Treatment, levels = c("CK", "M", "NPK"))
# 目标部位顺序
combined$Target <- factor(combined$Target, levels = c("Ori", "RZ", "RH", "RT", "Nod"))

# =============================================================================
# 绘制分面堆叠柱状图
# =============================================================================
p <- ggplot(combined, aes(x = Treatment, y = Proportion, fill = Source)) +
  geom_col(position = "stack", width = 0.7, color = "black", linewidth = 0.3) +
  facet_wrap(~ Target, ncol = 5, scales = "fixed") +   # 5个部位并排
  scale_fill_manual(values = c("#A6CEE3", "#B2DF8A", "#FDBF6F", "#FB9A99", "#CAB2D6","#D9D9D9")) +
  labs(x = "Treatment", y = "Proportion of sources", 
       title = "SourceTracker results (mean over replicates)") +
  theme_minimal(base_family = "sans", base_size = 8) +
  theme(
    axis.text.x = element_text(angle = 0, hjust = 0.5, size = 6),
    axis.text.y = element_text(size = 6),
    axis.title = element_text(size = 7),
    strip.text = element_text(size = 7, face = "bold"),
    legend.position = "bottom",
    legend.title = element_text(size = 7),
    legend.text = element_text(size = 6),
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    panel.border = element_rect(fill = NA, color = "black", linewidth = 0.3),
    plot.title = element_text(size = 9, hjust = 0.5)
  ) +
  guides(fill = guide_legend(nrow = 1, title = "Source"))
p
# 保存为PDF（尺寸可根据需要调整）
ggsave(file.path(output_dir, "SourceTracker_Rhizobia_Summary.pdf"), 
       plot = p, width = 80, height = 60, units = "mm", dpi = 300)

# 同时保存均值数据（长格式）
write.csv(combined, file.path(output_dir, "Rhizobia_SourceTracker_mean_proportions.csv"), row.names = FALSE)

# 也保存宽格式（每个目标部位一个表）
wide_combined <- combined %>%
  pivot_wider(id_cols = c(Treatment, Target), names_from = Source, values_from = Proportion)
write.csv(wide_combined, file.path(output_dir, "Rhizobia_SourceTracker_mean_proportions_wide.csv"), row.names = FALSE)

cat("\n===== SourceTracker visualization complete =====\n")
cat("Output files saved in:", output_dir, "\n")
