# ==============================================================================
# AMF 与根瘤菌二分网络分析（最终版：补齐全局指标，添加正负内聚力比值）
# 功能：
#   1. 循环处理4个生态位
#   2. 构建全局二分网络（仅跨域边）
#   3. 导出节点/边文件（含分类信息和节点度）
#   4. 计算全局网络拓扑参数（与子网络指标一致 + 正负内聚力比值）
#   5. 提取每个样本的子网络拓扑（含鲁棒性、正负内聚力比值）
#   6. 合并所有生态位的子网络拓扑
# 参数：Spearman相关，r_threshold = 0.6，p_threshold = 0.05
# ==============================================================================

# 0. 环境设置与包加载
rm(list = ls())
gc()
packages <- c("tidyverse", "igraph", "WGCNA", "agricolae", "car", "patchwork")
for (p in packages) {
  if (!require(p, character.only = TRUE)) {
    install.packages(p)
    library(p, character.only = TRUE)
  }
}
set.seed(123)

# ==============================================================================
# 1. 数据导入
# ==============================================================================
setwd("E:/Github/Soil-legacy-effect-figures/")
source_dir <- "RawData/ASV_tables/"
amf_asv <- read.csv(file.path(source_dir, "AMF_ASV.csv"), header = TRUE, row.names = 1, check.names = FALSE)
amf_tax <- read.csv(file.path(source_dir, "AMF_tax.csv"), header = TRUE, row.names = 1, check.names = FALSE)
rhi_asv <- read.csv(file.path(source_dir, "Rhizobia_ASV.csv"), header = TRUE, row.names = 1, check.names = FALSE)
rhi_tax <- read.csv(file.path(source_dir, "Rhizobia_tax.csv"), header = TRUE, row.names = 1, check.names = FALSE)
group_info <- read.csv("RawData/Metadata/group.csv", header = TRUE, row.names = 1, check.names = FALSE)

# 2. 数据预处理
group_info$Sample <- rownames(group_info)
group_col <- "Niche"   
if (!group_col %in% colnames(group_info)) {
  stop("分组列名 '", group_col, "' 不存在，请检查 group.csv 的列名。")
}
group_info$Group <- group_info[[group_col]]
if ("Niche" %in% colnames(group_info)) {
  group_info <- group_info[!grepl("Original", group_info$Niche), ]
}
niches <- unique(group_info$Niche)
cat("生态位列表:", paste(niches, collapse = ", "), "\n")

all_subnet_topology <- data.frame()
global_topology_list <- list()

# ==============================================================================
# 辅助函数
# ==============================================================================
# 自然连通度（鲁棒性指标）
get_natural_connectivity <- function(g) {
  if (vcount(g) < 2) return(NA)
  adj <- as_adjacency_matrix(g, sparse = FALSE)
  adj[adj != 0] <- 1  # 二值化
  evals <- tryCatch(eigen(adj, only.values = TRUE)$values, error = function(e) NA)
  if (all(is.na(evals))) return(NA)
  log(mean(exp(evals)))
}

# 简化拓扑计算函数（子网络用，添加正负内聚力比值）
calc_topology_simple <- function(sub_g, sample_name) {
  num_nodes <- vcount(sub_g)
  num_edges <- ecount(sub_g)
  if (num_nodes < 3 || num_edges == 0) return(NULL)
  
  density_val <- edge_density(sub_g)
  avg_degree <- mean(degree(sub_g), na.rm = TRUE)
  
  # 模块度（使用 louvain 算法，较稳健）
  mod_obj <- tryCatch(cluster_louvain(as_undirected(sub_g)), error = function(e) NULL)
  modularity_val <- if (!is.null(mod_obj)) tryCatch(modularity(mod_obj), error = function(e) NA) else NA
  
  # 正负边权重和
  if ("weight" %in% edge_attr_names(sub_g)) {
    weights <- E(sub_g)$weight
    cohesion_pos <- sum(weights[weights > 0], na.rm = TRUE)
    cohesion_neg <- abs(sum(weights[weights < 0], na.rm = TRUE))
    # 正负内聚力比值，若负内聚力为0则设为NA
    cohesion_ratio <- ifelse(cohesion_neg == 0, NA, cohesion_pos / cohesion_neg)
  } else {
    cohesion_pos <- NA
    cohesion_neg <- NA
    cohesion_ratio <- NA
  }
  
  # 鲁棒性（自然连通度）
  robustness <- tryCatch(get_natural_connectivity(sub_g), error = function(e) NA)
  
  data.frame(
    Sample = sample_name,
    Node = num_nodes,
    Edge = num_edges,
    Density = density_val,
    Degree = avg_degree,
    Modularity = modularity_val,
    Cohesion_Positive = cohesion_pos,
    Cohesion_Negative = cohesion_neg,
    Cohesion_Ratio = cohesion_ratio,
    Robustness_NaturalConn = robustness
  )
}

# ==============================================================================
# 3. 循环处理每个生态位
# ==============================================================================
for (niche in niches) {
  cat("\n========== 正在处理生态位:", niche, "==========\n")
  
  group_sub <- group_info[group_info$Niche == niche, , drop = FALSE]
  sample_ids <- rownames(group_sub)
  
  amf_sub <- amf_asv[, sample_ids, drop = FALSE]
  rhi_sub <- rhi_asv[, sample_ids, drop = FALSE]
  
  amf_sub <- amf_sub[rowSums(amf_sub) > 0, , drop = FALSE]
  rhi_sub <- rhi_sub[rowSums(rhi_sub) > 0, , drop = FALSE]
  
  min_samples <- 0.5 * ncol(amf_sub)
  amf_keep <- rowSums(amf_sub > 0) >= min_samples
  rhi_keep <- rowSums(rhi_sub > 0) >= min_samples
  amf_sub <- amf_sub[amf_keep, , drop = FALSE]
  rhi_sub <- rhi_sub[rhi_keep, , drop = FALSE]
  
  amf_tax_sub <- amf_tax[rownames(amf_sub), , drop = FALSE]
  rhi_tax_sub <- rhi_tax[rownames(rhi_sub), , drop = FALSE]
  
  rownames(amf_sub) <- paste0("AMF_", rownames(amf_sub))
  rownames(rhi_sub) <- paste0("Rhi_", rownames(rhi_sub))
  rownames(amf_tax_sub) <- paste0("AMF_", rownames(amf_tax_sub))
  rownames(rhi_tax_sub) <- paste0("Rhi_", rownames(rhi_tax_sub))
  
  otu_combined <- rbind(amf_sub, rhi_sub)
  tax_combined <- rbind(amf_tax_sub, rhi_tax_sub)
  tax_combined$Type <- c(rep("AMF", nrow(amf_sub)), rep("Rhizobia", nrow(rhi_sub)))
  
  common_taxa <- intersect(rownames(otu_combined), rownames(tax_combined))
  otu_combined <- otu_combined[common_taxa, , drop = FALSE]
  tax_combined <- tax_combined[common_taxa, , drop = FALSE]
  
  cat("节点数:", nrow(otu_combined), " 样本数:", ncol(otu_combined), "\n")
  
  otu_mat <- as.matrix(otu_combined)
  
  # 构建全局二分网络
  node_types <- tax_combined$Type
  amf_idx <- which(node_types == "AMF")
  rhi_idx <- which(node_types == "Rhizobia")
  amf_mat <- otu_mat[amf_idx, , drop = FALSE]
  rhi_mat <- otu_mat[rhi_idx, , drop = FALSE]
  
  cat("计算 Spearman 相关性矩阵...\n")
  cor_result <- WGCNA::corAndPvalue(t(amf_mat), t(rhi_mat), method = "spearman")
  cor_cross <- cor_result$cor
  p_cross <- cor_result$p
  
  r_threshold <- 0.6
  p_threshold <- 0.05
  
  significant_idx <- which(abs(cor_cross) >= r_threshold & p_cross <= p_threshold, arr.ind = TRUE)
  if (nrow(significant_idx) == 0) {
    cat("警告: 没有找到显著的跨域边，跳过该生态位。\n")
    next
  }
  
  edge_list <- data.frame(
    from = rownames(amf_mat)[significant_idx[, 1]],
    to = rownames(rhi_mat)[significant_idx[, 2]],
    weight = cor_cross[significant_idx],
    stringsAsFactors = FALSE
  )
  
  # 顶点数据框（保持字符串类型）
  tax_cols <- c("Kingdom", "Phylum", "Class", "Order", "Family", "Genus", "Species")
  available_tax_cols <- tax_cols[tax_cols %in% colnames(tax_combined)]
  
  vertices <- data.frame(
    name = rownames(otu_combined),
    type = node_types,
    stringsAsFactors = FALSE
  )
  if (length(available_tax_cols) > 0) {
    vertices <- cbind(vertices, tax_combined[rownames(vertices), available_tax_cols, drop = FALSE])
  }
  
  g_global <- graph_from_data_frame(edge_list, directed = FALSE, vertices = vertices)
  cat("全局网络边数:", ecount(g_global), "\n")
  
  V(g_global)$degree <- degree(g_global)
  
  # 导出节点和边文件
  node_export <- data.frame(
    Id = V(g_global)$name,
    Label = V(g_global)$name,
    Type = V(g_global)$type,
    Degree = V(g_global)$degree,
    stringsAsFactors = FALSE
  )
  if (length(available_tax_cols) > 0) {
    tax_attr <- as_data_frame(g_global, what = "vertices")[available_tax_cols]
    node_export <- cbind(node_export, tax_attr)
  }
  write.csv(node_export, paste0("Fig4_FigS9_TableS3_TableS4/Network_Nodes_", niche, ".csv"), row.names = FALSE)
  
  edge_export <- data.frame(
    Source = ends(g_global, E(g_global))[, 1],
    Target = ends(g_global, E(g_global))[, 2],
    Spearman_r = E(g_global)$weight,
    Correlation = ifelse(E(g_global)$weight > 0, "Positive", "Negative"),
    stringsAsFactors = FALSE
  )
  write.csv(edge_export, paste0("Fig4_FigS9_TableS3_TableS4/Network_Edges_", niche, ".csv"), row.names = FALSE)
  cat("节点和边文件已导出。\n")
  
  # 全局网络拓扑参数（补齐所有指标）
  global_weights <- E(g_global)$weight
  global_cohesion_pos <- sum(global_weights[global_weights > 0], na.rm = TRUE)
  global_cohesion_neg <- abs(sum(global_weights[global_weights < 0], na.rm = TRUE))
  global_cohesion_ratio <- ifelse(global_cohesion_neg == 0, NA, global_cohesion_pos / global_cohesion_neg)
  global_robustness <- tryCatch(get_natural_connectivity(g_global), error = function(e) NA)
  
  global_topology <- data.frame(
    Niche = niche,
    Node = vcount(g_global),
    Edge = ecount(g_global),
    Density = edge_density(g_global),
    Avg_Degree = mean(degree(g_global)),
    Modularity = tryCatch(modularity(cluster_louvain(as_undirected(g_global))), error = function(e) NA),
    Cohesion_Positive = global_cohesion_pos,
    Cohesion_Negative = global_cohesion_neg,
    Cohesion_Ratio = global_cohesion_ratio,
    Robustness_NaturalConn = global_robustness,
    Positive_Edges = sum(global_weights > 0),
    Negative_Edges = sum(global_weights < 0),
    stringsAsFactors = FALSE
  )
  global_topology_list[[niche]] <- global_topology
  
  # 子网络拓扑提取
  sample_names <- colnames(otu_mat)
  otu_binary <- otu_mat
  otu_binary[otu_binary > 0] <- 1
  otu_binary[otu_binary <= 0] <- 0
  
  results_list <- list()
  for (i in seq_along(sample_names)) {
    s_name <- sample_names[i]
    present_otus <- rownames(otu_binary)[otu_binary[, i] == 1]
    valid_nodes <- intersect(present_otus, V(g_global)$name)
    if (length(valid_nodes) > 5) {
      sub_g <- induced_subgraph(g_global, valid_nodes)
      stats <- calc_topology_simple(sub_g, s_name)
      if (!is.null(stats)) results_list[[s_name]] <- stats
    }
  }
  
  if (length(results_list) > 0) {
    subnet_topology <- do.call(rbind, results_list)
    subnet_topology[is.na(subnet_topology)] <- 0
    subnet_topology$Niche <- niche
    all_subnet_topology <- rbind(all_subnet_topology, subnet_topology)
    write.csv(subnet_topology, paste0("Fig4_FigS9_TableS3_TableS4/SubNetwork_Topology_", niche, ".csv"), row.names = FALSE)
    cat("子网络拓扑计算完成，样本数:", nrow(subnet_topology), "\n")
  } else {
    cat("警告: 没有样本产生有效的子网络，跳过。\n")
  }
}

# ==============================================================================
# 4. 导出汇总结果
# ==============================================================================
if (length(global_topology_list) > 0) {
  global_topology_all <- do.call(rbind, global_topology_list)
  write.csv(global_topology_all, "Fig4_FigS9_TableS3_TableS4/Global_Network_Topology_All_Niches.csv", row.names = FALSE)
  cat("\n全局网络拓扑参数已保存至 'Global_Network_Topology_All_Niches.csv'\n")
}

if (nrow(all_subnet_topology) > 0) {
  write.csv(all_subnet_topology, "Fig4_FigS9_TableS3_TableS4/All_SubNetwork_Topology_4Niches.csv", row.names = FALSE)
  cat("所有生态位的子网络拓扑参数已合并保存至 'All_SubNetwork_Topology_4Niches.csv'\n")
} else {
  cat("没有合并到任何子网络拓扑数据。\n")
}

cat("\n全部处理完成！\n")
##########网络拓扑参数的可视化###################
# ==============================================================================
# 子网络拓扑参数箱线图可视化
# ==============================================================================

library(tidyverse)

# 读取合并后的子网络拓扑数据
all_subnet <- read.csv("Fig4_FigS9_TableS3_TableS4/All_SubNetwork_Topology_4Niches.csv", check.names = FALSE)
all_subnet$Niche <- NULL
# 读取分组信息（假设 group.csv 中包含 Sample 和 Treatment 列）
group_info <- read.csv("RawData/Metadata/group.csv", 
                       header = TRUE, row.names = 1, check.names = FALSE)
group_info$Sample <- rownames(group_info)

# 合并 Treatment 信息
all_subnet <- merge(group_info,all_subnet,by = "Sample",all.y = T)

# 将 Treatment 转换为因子并指定顺序
all_subnet$treatment <- factor(all_subnet$treatment, levels = c("CK", "M", "NPK"))

# 定义需要绘制的指标（按顺序）
metrics <- c("Node", "Edge", "Density", "Degree", "Modularity",
             "Cohesion_Positive", "Cohesion_Negative", "Cohesion_Ratio",
             "Robustness_NaturalConn")

# 转换为长格式
all_subnet_long <- all_subnet %>%
  pivot_longer(cols = all_of(metrics), names_to = "Metric", values_to = "Value") %>%
  mutate(Metric = factor(Metric, levels = metrics),
         Niche = factor(Niche, levels = c("Rootzone", "Rhizosphere", "Root", "Nodule")))

# 指定处理配色
trt_colors <- c(
  CK  = "#3162A0",
  M   = "#3FBDA7",
  NPK = "#F08080"
)
# 绘图：行 = 指标，列 = 生态位
p <- ggplot(all_subnet_long, aes(x = treatment, y = Value, fill = treatment)) +
  geom_boxplot(
    width = 0.6,
    outlier.size = 0.5,
    linewidth = 0.5,          # 线宽0.5pt
    alpha = 0.8
  ) +
  facet_grid(Metric ~ Niche, scales = "free_y") +   # 行：Metric，列：Niche
  scale_fill_manual(values = trt_colors) +
  theme_bw() +
  theme(
    text = element_text(size = 6, family = "sans", face = "plain"),
    axis.text = element_text(size = 6, color = "black"),
    axis.title = element_text(size = 6),
    legend.text = element_text(size = 6),
    legend.title = element_text(size = 6),
    strip.text = element_text(size = 6),
    panel.grid.major = element_line(linewidth = 0.3),
    panel.grid.minor = element_blank(),
    axis.line = element_line(linewidth = 0.5),
    legend.position = "right",
    legend.key.size = unit(0.4, "cm")
  ) +
  labs(x = "Treatment", y = "Value")

# 显示图
print(p)

# 保存为PDF（矢量图，dpi参数对PDF影响小，但保留）
#ggsave("SubNetwork_Topology_Boxplots_byNiche.pdf", plot = p,  width = 10, height = 14, dpi = 300, device = "pdf")
