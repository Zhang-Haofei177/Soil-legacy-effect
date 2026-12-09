# =============================================================================
# 子网络拓扑参数统计分析 + 雷达图 + 三线表导出
# =============================================================================

# 加载包
library(tidyverse)
library(agricolae)
library(car)
library(dunn.test)
library(ggiraphExtra)
library(patchwork)

# 设置工作目录（根据需要修改）
setwd("E:/Github/Soil-legacy-effect-figures/")

# 读取数据
all_subnet <- read.csv("Fig4_FigS9_TableS3_TableS4/All_SubNetwork_Topology_4Niches.csv", check.names = FALSE)
all_subnet$Niche <- NULL
all_subnet$Modularity <- NULL
group_info <- read.csv("RawData/Metadata/group.csv", header = TRUE, row.names = 1, check.names = FALSE)
group_info$Sample <- rownames(group_info)

# 合并处理信息
all_subnet <- merge(group_info, all_subnet, by = "Sample", all.y = TRUE)

# 确保处理列名为 treatment
if (!"treatment" %in% colnames(all_subnet)) {
  stop("分组文件中没有 'treatment' 列，请修改列名或调整代码。")
}

# 定义处理顺序和配色
treatment_levels <- c("CK", "M", "NPK")
trt_colors <- c("CK" = "#3162A0", "M" = "#3FBDA7", "NPK" = "#F08080")

# 指标列表
metrics <- c("Node", "Edge", "Density", "Degree",
             "Cohesion_Positive", "Cohesion_Negative", "Cohesion_Ratio",
             "Robustness_NaturalConn")

# 指标缩写映射
metric_abbr <- c(
  "Node" = "Nod",
  "Edge" = "Edg",
  "Density" = "Den",
  "Degree" = "Deg",
  "Cohesion_Positive" = "Coh.pos",
  "Cohesion_Negative" = "Coh.neg",
  "Cohesion_Ratio" = "Coh.ratio",
  "Robustness_NaturalConn" = "Robust"
)

# 生态位列表
niche_levels <- c("Rootzone", "Rhizosphere", "Root", "Nodule")

# 将数据转换为因子
all_subnet$treatment <- factor(all_subnet$treatment, levels = treatment_levels)
all_subnet$Niche <- factor(all_subnet$Niche, levels = niche_levels)

# =============================================================================
# 1. 统计检验：对每个指标 × 每个生态位进行三处理比较
# =============================================================================

stats_results <- data.frame()
summary_list <- list()  # 存储每个组合的详细摘要

for (niche in niche_levels) {
  for (metric in metrics) {
    sub_data <- all_subnet %>%
      dplyr::filter(Niche == niche) %>%
      dplyr::select(treatment, Value = !!dplyr::sym(metric)) %>% # 直接在 select 中重命名
      dplyr::filter(!is.na(Value)) %>%
      droplevels()
    
    if (nrow(sub_data) < 3 || length(unique(sub_data$treatment)) < 3) {
      next
    }
    
    normality_p <- tryCatch(
      min(tapply(sub_data$Value, sub_data$treatment, function(x) shapiro.test(x)$p.value)),
      error = function(e) NA
    )
    homogeneity_p <- tryCatch(
      leveneTest(Value ~ treatment, data = sub_data)$`Pr(>F)`[1],
      error = function(e) NA
    )
    
    if (!is.na(normality_p) && !is.na(homogeneity_p) && 
        normality_p > 0.05 && homogeneity_p > 0.05) {
      model <- aov(Value ~ treatment, data = sub_data)
      anova_p <- summary(model)[[1]]$`Pr(>F)`[1]
      hsd <- HSD.test(model, "treatment", group = TRUE, console = FALSE)
      groups <- hsd$groups
      letters <- data.frame(
        treatment = rownames(groups),
        letter = as.character(groups$groups)
      )
      summary_stats <- sub_data %>%
        group_by(treatment) %>%
        summarise(mean = mean(Value), sd = sd(Value), n = n(), .groups = "drop")
      summary_stats <- left_join(summary_stats, letters, by = "treatment")
      method <- "ANOVA"
      p_value <- anova_p
    } else {
      kw_test <- kruskal.test(Value ~ treatment, data = sub_data)
      p_value <- kw_test$p.value
      method <- "Kruskal-Wallis"
      
      dunn_res <- tryCatch(
        dunn.test::dunn.test(x = sub_data$Value, g = sub_data$treatment, method = "bh"),
        error = function(e) NULL
      )
      
      kw_letters <- tryCatch(
        agricolae::kruskal(sub_data$Value, sub_data$treatment, console = FALSE),
        error = function(e) NULL
      )
      if (!is.null(kw_letters)) {
        letters <- data.frame(
          treatment = rownames(kw_letters$groups),
          letter = as.character(kw_letters$groups$groups)
        )
      } else {
        letters <- data.frame(treatment = treatment_levels, letter = rep("a", 3))
      }
      summary_stats <- sub_data %>%
        group_by(treatment) %>%
        summarise(mean = mean(Value), sd = sd(Value), n = n(), .groups = "drop")
      summary_stats <- left_join(summary_stats, letters, by = "treatment")
    }
    
    temp <- data.frame(
      Niche = niche,
      Metric = metric,
      Method = method,
      P_value = p_value,
      stringsAsFactors = FALSE
    )
    stats_results <- rbind(stats_results, temp)
    summary_list[[paste0(niche, "_", metric)]] <- summary_stats
  }
}

# BH校正
stats_results$P_adj <- p.adjust(stats_results$P_value, method = "BH")

# 输出统计结果表
write.csv(stats_results, 
          "Fig4_FigS9_TableS3_TableS4/SubNetwork_Topology_Stats_Summary.csv", row.names = FALSE)

# =============================================================================
# 2. 导出三线表：每个Niche一个表格 + 合并总表
# =============================================================================

# 构建带 mean±sd letter 的完整数据框
all_summary_detail <- bind_rows(summary_list, .id = "Combo") %>%
  separate(Combo, into = c("Niche", "Metric"), sep = "_", extra = "merge") %>%
  mutate(
    cell_text = paste0(
      round(mean, 2), "±", round(sd, 2), " ", letter
    )
  )

# 合并总表（所有Niche）
total_wide_table <- all_summary_detail %>%
  mutate(Metric = metric_abbr[Metric]) %>%
  dplyr::select(Niche, Metric, treatment, cell_text) %>%
  pivot_wider(names_from = treatment, values_from = cell_text) %>%
  dplyr::select(Niche, Metric, CK, M, NPK) %>%
  arrange(Niche, factor(Metric, levels = unname(metric_abbr[metrics])))

write.csv(total_wide_table, "Fig4_FigS9_TableS3_TableS4/SubNetwork_Topology_ThreeLineTable_All.csv", row.names = FALSE)

# 每个Niche单独保存
for (niche in niche_levels) {
  niche_table <- total_wide_table %>%
    filter(Niche == niche) %>%
    dplyr::select(-Niche)
  write.csv(niche_table, paste0("Fig4_FigS9_TableS3_TableS4/TableS3_topology_", niche, ".csv"), row.names = FALSE)
}

# =============================================================================
# 3. 准备雷达图数据（使用缩写标签）
# =============================================================================

radar_data_list <- list()

for (niche in niche_levels) {
  summaries <- list()
  for (metric in metrics) {
    key <- paste0(niche, "_", metric)
    if (key %in% names(summary_list)) {
      summ <- summary_list[[key]]
      summ$Metric <- metric
      summaries[[metric]] <- summ
    }
  }
  if (length(summaries) > 0) {
    combined_summary <- bind_rows(summaries)
    wide_data <- combined_summary %>%
      dplyr::select(treatment, Metric, mean) %>%
      pivot_wider(names_from = Metric, values_from = mean) %>%
      arrange(factor(treatment, levels = treatment_levels))
    
    value_matrix <- as.matrix(wide_data[, metrics])
    scaled <- apply(value_matrix, 2, function(x) {
      max_val <- max(x, na.rm = TRUE)
      if (max_val == 0) return(rep(0, length(x)))
      x / max_val
    })
    scaled_df <- as.data.frame(scaled)
    scaled_df$treatment <- wide_data$treatment
    scaled_df <- scaled_df %>% dplyr::select(treatment, all_of(metrics))
    scaled_df$treatment <- factor(scaled_df$treatment, levels = treatment_levels)
    
    # 显著性星号
    significant_metrics <- stats_results %>%
      filter(Niche == niche, P_adj < 0.05) %>%
      pull(Metric)
    
    # 使用缩写作为列名，显著指标加星号
    labels <- unname(metric_abbr[metrics])
    for (i in seq_along(metrics)) {
      if (metrics[i] %in% significant_metrics) {
        labels[i] <- paste0(labels[i], " *")
      }
    }
    colnames(scaled_df)[match(metrics, colnames(scaled_df))] <- labels
    
    radar_data_list[[niche]] <- scaled_df
  }
}

# =============================================================================
# 4. 绘制雷达图
# =============================================================================

plot_radar <- function(data, title) {
  p <- ggRadar(
    data = data,
    aes(color = treatment, fill = treatment),
    rescale = FALSE,
    legend.position = "bottom",
    size = 0.1,
    alpha = 0.3
  ) +
    scale_fill_manual(values = trt_colors, breaks = treatment_levels) +
    scale_color_manual(values = trt_colors, breaks = treatment_levels) +
    scale_y_continuous(limits = c(0, 1), breaks = c(0.25, 0.5, 0.75, 1), expand = c(0,0)) +
    labs(title = title) +
    theme_bw(base_size = 6, base_family = "sans") +
    theme(
      panel.background = element_blank(),
      panel.border = element_rect(linewidth = 0.1, color = "black", fill = NA),
      panel.grid.major = element_line(linewidth = 0.1, color = "grey75"),
      panel.grid.minor = element_blank(),
      axis.text = element_text(size = 6, family = "sans", color = "grey30"),
      axis.text.y = element_blank(),
      axis.title = element_blank(),
      axis.ticks = element_blank(),
      plot.title = element_text(size = 6, family = "sans", hjust = 0.5, margin = margin(b = 2)),
      legend.position = "bottom",
      legend.title = element_blank(),
      legend.text = element_text(size = 6, family = "sans"),
      legend.key.size = unit(7, "pt"),
      text = element_text(size = 6, family = "sans")
    )
  return(p)
}

# 生成单个雷达图并保存
radar_plot_list <- list()
for (niche in niche_levels) {
  if (!is.null(radar_data_list[[niche]])) {
    p <- plot_radar(radar_data_list[[niche]], title = niche)
    radar_plot_list[[niche]] <- p
    # 保存单个图
    ggsave(paste0("Fig4_FigS9_TableS3_TableS4/Fig4EFGH_radar_", niche, ".pdf"), plot = p, device = cairo_pdf,
           width = 60, height = 60, units = "mm")
  }
}

# =============================================================================
# 5. 拼接四个雷达图为一行
# =============================================================================

if (length(radar_plot_list) == 4) {
  combined_radar <- wrap_plots(
    radar_plot_list[["Rootzone"]],
    radar_plot_list[["Rhizosphere"]],
    radar_plot_list[["Root"]],
    radar_plot_list[["Nodule"]],
    nrow = 1
  )
  
  # 保存组合图
  ggsave("Fig4_FigS9_TableS3_TableS4/Fig4EFGH_radar_Combined_4Niches.pdf", plot = combined_radar, device = cairo_pdf,
         width = 210, height = 55, units = "mm")
  
  print(combined_radar)
} else {
  warning("雷达图数量不足4个，未生成组合图。")
}
