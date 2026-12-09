# =============================================================================
# AMF-根瘤菌二分网络：类群角色分析（最终版）
# 步骤1 + Wilcoxon（BH校正，星号）+ 步骤2（比例+计数）+ 步骤3（Table S4）
# =============================================================================

library(tidyverse)
library(igraph)
library(patchwork)

setwd("E:/Github/Soil-legacy-effect-figures/")
output_dir <- "Fig4_FigS9_TableS3_TableS4/"
if (!dir.exists(output_dir)) dir.create(output_dir, recursive = TRUE)

niche_levels <- c("Rootzone", "Rhizosphere", "Root", "Nodule")
type_colors  <- c("AMF" = "#F7BE6C", "Rhizobia" = "#93D4EB")

# =============================================================================
# 1. 读入并重建每个生态位的全局网络
# =============================================================================
network_list     <- list()
centrality_df_list <- list()
node_tax_list    <- list()

for (niche in niche_levels) {
  node_file <- file.path(output_dir, paste0("Network_Nodes_", niche, ".csv"))
  edge_file <- file.path(output_dir, paste0("Network_Edges_", niche, ".csv"))
  if (!file.exists(node_file) || !file.exists(edge_file)) {
    warning("文件缺失: ", niche); next
  }
  nodes <- read.csv(node_file, check.names = FALSE, stringsAsFactors = FALSE)
  edges <- read.csv(edge_file, check.names = FALSE, stringsAsFactors = FALSE)
  
  g <- graph_from_data_frame(edges, directed = FALSE, vertices = nodes)
  V(g)$degree      <- degree(g)
  V(g)$betweenness <- betweenness(g, directed = FALSE, normalized = TRUE)
  V(g)$closeness   <- closeness(g, normalized = TRUE)
  V(g)$eigen       <- eigen_centrality(g)$vector
  
  network_list[[niche]] <- g
  centrality_df_list[[niche]] <- data.frame(
    Niche = niche,
    Node  = V(g)$name,
    Type  = V(g)$Type,
    degree = V(g)$degree,
    betweenness = V(g)$betweenness,
    closeness = V(g)$closeness,
    eigen = V(g)$eigen,
    stringsAsFactors = FALSE
  )
  nodes$Niche <- niche
  node_tax_list[[niche]] <- nodes
  cat("生态位", niche, "：节点数 =", vcount(g), "，边数 =", ecount(g), "\n")
}

centrality_df <- bind_rows(centrality_df_list) %>%
  mutate(Niche = factor(Niche, levels = niche_levels),
         Type  = factor(Type,  levels = c("AMF", "Rhizobia")))
node_tax <- bind_rows(node_tax_list)

write.csv(centrality_df, file.path(output_dir,"Centrality_By_Type_AllNiches.csv"), row.names = FALSE)

# =============================================================================
# 2. 步骤1：类群分层的中心性比较（描述统计 + Wilcoxon + 星号）
# =============================================================================
centrality_metrics <- c("degree", "betweenness", "closeness", "eigen")
centrality_long <- centrality_df %>%
  pivot_longer(cols = all_of(centrality_metrics),
               names_to = "Metric", values_to = "Value") %>%
  mutate(Metric = factor(Metric, levels = centrality_metrics))

# 描述统计
desc_stats <- centrality_long %>%
  group_by(Niche, Metric, Type) %>%
  summarise(
    n      = n(),
    mean   = mean(Value, na.rm = TRUE),
    median = median(Value, na.rm = TRUE),
    Q1     = quantile(Value, 0.25, na.rm = TRUE),
    Q3     = quantile(Value, 0.75, na.rm = TRUE),
    max    = max(Value, na.rm = TRUE),
    .groups = "drop"
  )
desc_stats
write.csv(desc_stats, file.path(output_dir, "Centrality_Descriptive_Stats.csv"), row.names = FALSE)

# Wilcoxon 检验（网络内结构性比较，非处理效应），BH 校正
wilcox_results <- centrality_long %>%
  group_by(Niche, Metric) %>%
  summarise(
    AMF_median = median(Value[Type == "AMF"], na.rm = TRUE),
    Rhi_median = median(Value[Type == "Rhizobia"], na.rm = TRUE),
    AMF_n      = sum(Type == "AMF"),
    Rhi_n      = sum(Type == "Rhizobia"),
    P_value    = tryCatch(
      wilcox.test(Value ~ Type, exact = FALSE)$p.value,
      error = function(e) NA
    ),
    .groups = "drop"
  ) %>%
  mutate(P_adj = p.adjust(P_value, method = "BH"))
wilcox_results
write.csv(wilcox_results, file.path(output_dir, "Centrality_Wilcoxon_Results.csv"), row.names = FALSE)

# 为星号标注准备每个面板的最大值位置
panel_tops <- centrality_long %>%
  group_by(Niche, Metric) %>%
  summarise(y_top = max(Value, na.rm = TRUE), .groups = "drop")

wilcox_anno <- wilcox_results %>%
  left_join(panel_tops, by = c("Niche", "Metric")) %>%
  mutate(
    label = case_when(
      is.na(P_adj)   ~ "ns",
      P_adj < 0.001  ~ "***",
      P_adj < 0.01   ~ "**",
      P_adj < 0.05   ~ "*",
      TRUE           ~ "ns"
    ),
    y_star = ifelse(y_top == 0, 0.05, y_top * 1.08)
  )

# 箱线图（附图 Fig.S9）
p_centrality <- ggplot(centrality_long, aes(x = Type, y = Value, fill = Type)) +
  geom_boxplot(width = 0.6, outlier.size = 0.1, linewidth = 0.1, alpha = 0.9) +
  geom_text(data = wilcox_anno,
            aes(x = 1.5, y = y_star, label = label),
            inherit.aes = FALSE, size = 2.0) +
  facet_grid(Metric ~ Niche, scales = "free_y") +
  scale_fill_manual(values = type_colors) +
  theme_bw(base_size = 7, base_family = "sans") +
  theme(
    legend.position = "bottom",
    strip.text      = element_text(size = 7),
    axis.text       = element_text(size = 6),
    axis.title      = element_text(size = 7),
    panel.grid.minor = element_blank()
  ) +
  labs(x = NULL, y = "Centrality value", fill = "Type",
       caption = "Wilcoxon rank-sum tests within each network; * P < 0.05, ** P < 0.01, *** P < 0.001 (BH-adjusted); ns = not significant.")

p_centrality
ggsave(file.path(output_dir, "FigS9_centrality.pdf"), p_centrality,
       device = cairo_pdf, width = 120, height = 100, units = "mm")

# =============================================================================
# 3. 步骤2：关键节点的类群偏倚（超几何检验）
# =============================================================================
top_pct     <- 0.05
top_pct_min <- 5

key_nodes_list <- list()
for (niche in niche_levels) {
  df <- centrality_df_list[[niche]]
  if (is.null(df)) next
  for (met in c("degree", "betweenness")) {
    n_top <- max(top_pct_min, ceiling(top_pct * nrow(df)))
    n_top <- min(n_top, nrow(df))
    key <- df %>% arrange(desc(.data[[met]])) %>% slice_head(n = n_top)
    key$Metric <- met
    key_nodes_list[[paste0(niche, "_", met)]] <- key
  }
}
key_nodes <- bind_rows(key_nodes_list)

key_bias <- key_nodes %>%
  group_by(Niche, Metric) %>%
  summarise(n_key = n(),
            n_AMF = sum(Type == "AMF"),
            n_Rhi = sum(Type == "Rhizobia"),
            .groups = "drop") %>%
  left_join(
    centrality_df %>%
      group_by(Niche) %>%
      summarise(total_AMF = sum(Type == "AMF"),
                total_Rhi = sum(Type == "Rhizobia"),
                .groups = "drop"),
    by = "Niche"
  ) %>%
  mutate(
    total_nodes   = total_AMF + total_Rhi,
    prop_AMF_key  = n_AMF / n_key,
    expected_AMF  = total_AMF / total_nodes,
    P_hyper_upper = phyper(n_AMF - 1, total_AMF, total_Rhi, n_key, lower.tail = FALSE),
    P_hyper_lower = phyper(n_AMF,     total_AMF, total_Rhi, n_key, lower.tail = TRUE),
    P_hyper_2side = pmin(2 * pmin(P_hyper_upper, P_hyper_lower), 1),
    Bias = case_when(
      P_hyper_2side >= 0.05 ~ "None",
      prop_AMF_key > expected_AMF ~ "AMF-enriched",
      prop_AMF_key < expected_AMF ~ "Rhizobia-enriched"
    )
  )
write.csv(key_bias, file.path(output_dir, "Key_Node_Type_Bias.csv"), row.names = FALSE)

# 转换为长格式（同时保留 count 用于文本标注）
key_bias_long <- key_bias %>%
  dplyr::select(Niche, Metric, n_AMF, n_Rhi) %>%
  pivot_longer(cols = c("n_AMF", "n_Rhi"),
               names_to = "Type", values_to = "Count") %>%
  mutate(
    Type = case_when(
      Type == "n_AMF" ~ "AMF",
      Type == "n_Rhi" ~ "Rhizobia",
      TRUE ~ Type
    ),
    Type = factor(Type, levels = c("AMF", "Rhizobia")),
    Niche = factor(Niche, levels = niche_levels)
  )

# 堆叠比例柱状图 + 计数标注（既展示占比又展示绝对计数）
p_bias <- ggplot(key_bias_long, aes(x = Niche, y = Count, fill = Type)) +
  geom_bar(stat = "identity", position = "fill", width = 0.7) +
  geom_text(aes(label = Count),
            position = position_fill(vjust = 0.5),
            size = 2.0, color = "black") +
  facet_wrap(~ Metric, nrow = 1) +
  scale_fill_manual(values = type_colors) +
  theme_bw(base_size = 7, base_family = "sans") +
  theme(
    legend.position = "bottom",
    strip.text      = element_text(size = 7),
    axis.text.x     = element_text(size = 6, angle = 30, hjust = 1),
    axis.text.y     = element_text(size = 6),
    panel.grid.minor = element_blank()
  ) +
  labs(x = NULL, y = "Proportion of key nodes", fill = "Type")

p_bias
ggsave(file.path(output_dir, "Fig4IJ_key_nodes.pdf"), p_bias,
       device = cairo_pdf, width = 55, height = 55, units = "mm")


# =============================================================================
# 4. 步骤3：关键节点的属级汇总（Table S4，保留未注释行）
# =============================================================================
source_dir <- "E:/Github/Soil-legacy-effect-figures/RawData/ASV_tables/"
amf_tax_raw <- read.csv(file.path(source_dir, "AMF_tax.csv"), header = TRUE, row.names = 1, check.names = FALSE)
rhi_tax_raw <- read.csv(file.path(source_dir, "Rhizobia_tax.csv"), header = TRUE, row.names = 1, check.names = FALSE)

amf_tax_raw$Type <- "AMF"
rhi_tax_raw$Type <- "Rhizobia"
rownames(amf_tax_raw) <- paste0("AMF_", rownames(amf_tax_raw))
rownames(rhi_tax_raw) <- paste0("Rhi_", rownames(rhi_tax_raw))
tax_full <- rbind(amf_tax_raw, rhi_tax_raw)
tax_full$Id <- rownames(tax_full)

cat("分类表可用列名：", paste(colnames(tax_full), collapse = ", "), "\n")

top_n <- 10
top_nodes_list <- list()
for (niche in niche_levels) {
  df <- centrality_df_list[[niche]]
  if (is.null(df)) next
  top_nodes_list[[niche]] <- bind_rows(
    df %>% arrange(desc(degree))      %>% slice_head(n = top_n) %>% mutate(Ranking = "TopDegree"),
    df %>% arrange(desc(betweenness)) %>% slice_head(n = top_n) %>% mutate(Ranking = "TopBetweenness")
  )
}
top_nodes <- bind_rows(top_nodes_list)

tax_cols <- intersect(c("Kingdom", "Phylum", "Class", "Order",
                        "Family", "Genus", "Species"), colnames(tax_full))

top_nodes_tax <- top_nodes %>%
  left_join(tax_full %>% dplyr::select(Id, all_of(tax_cols)), by = c("Node" = "Id"))
write.csv(top_nodes_tax, file.path(output_dir, "Top10_Nodes_with_Taxonomy.csv"), row.names = FALSE)

# 属水平汇总：把未注释到属的节点统一标记为 "Unclassified"
if ("Genus" %in% colnames(top_nodes_tax)) {
  genus_summary <- top_nodes_tax %>%
    mutate(
      Genus = trimws(Genus),
      Genus = ifelse(is.na(Genus) | Genus == "", "Unclassified", Genus)
    ) %>%
    group_by(Niche, Ranking, Type, Genus) %>%
    summarise(n_top = n(), .groups = "drop") %>%
    arrange(factor(Niche, levels = niche_levels),
            Ranking,
            Type,
            desc(n_top))
} else {
  genus_summary <- data.frame()
  warning("分类表中没有 Genus 列。")
}

write.csv(genus_summary, file.path(output_dir, "TableS4_key_nodes_genus.csv"), row.names = FALSE)
cat("\n分析完成！输出文件：\n",
    "  - FigS9_Centrality_Comparison.pdf/png（附图 Fig.S9，含 Wilcoxon 星号）\n",
    "  - Centrality_Descriptive_Stats.csv\n",
    "  - Centrality_Wilcoxon_Results.csv（含 BH 校正 P 值）\n",
    "  - Key_Node_Bias.pdf/png（主图候选，比例+计数）\n",
    "  - Key_Node_Type_Bias.csv\n",
    "  - TableS4_Genus_Level_Key_Nodes.csv（附表 Table S4）\n",
    "  - Top10_Nodes_with_Taxonomy.csv\n")
# =============================================================================
# Table S4：属水平关键节点三线表
# =============================================================================

library(tidyverse)
library(flextable)
library(officer)

setwd("E:/Github/Soil-legacy-effect-figures/")
output_dir <- "Fig4_FigS9_TableS3_TableS4/"

# -----------------------------------------------------------------------------
# 1. 整理数据
# -----------------------------------------------------------------------------
genus_clean <- genus_summary %>%
  mutate(
    Genus = trimws(Genus),
    # 空字符串替换为 "Unclassified"
    Genus = ifelse(is.na(Genus) | Genus == "", "Unclassified", Genus),
    Type  = factor(Type,    levels = c("AMF", "Rhizobia")),
    Niche = factor(Niche,   levels = c("Rootzone", "Rhizosphere", "Root", "Nodule")),
    Ranking = factor(Ranking, levels = c("TopDegree", "TopBetweenness")),
    # 组合列名：<Niche>_<Deg/Btw>
    Col = paste0(Niche, "_", ifelse(Ranking == "TopDegree", "Deg", "Btw"))
  )

# 宽表：行 = 属，列 = 生态位_指标
table_wide <- genus_clean %>%
  dplyr::select(Genus, Type, Col, n_top) %>%
  pivot_wider(names_from = Col, values_from = n_top, values_fill = 0)

# 保证列顺序
col_order <- c(
  "Rootzone_Deg",   "Rootzone_Btw",
  "Rhizosphere_Deg","Rhizosphere_Btw",
  "Root_Deg",       "Root_Btw",
  "Nodule_Deg",     "Nodule_Btw"
)
col_order <- intersect(col_order, colnames(table_wide))
table_wide <- table_wide %>%
  dplyr::select(Genus, Type, all_of(col_order)) %>%
  arrange(Type, Genus)

# 0 显示为空白（三线表习惯）
table_display <- table_wide
for (col in col_order) {
  table_display[[col]] <- ifelse(
    table_display[[col]] == 0, "",
    as.character(table_display[[col]])
  )
}

# -----------------------------------------------------------------------------
# 2. 生成三线表（flextable）
# -----------------------------------------------------------------------------
ft <- flextable(table_display) %>%
  set_header_labels(
    Genus            = "Genus",
    Type             = "Type",
    Rootzone_Deg     = "Degree",
    Rootzone_Btw     = "Betweenness",
    Rhizosphere_Deg  = "Degree",
    Rhizosphere_Btw  = "Betweenness",
    Root_Deg         = "Degree",
    Root_Btw         = "Betweenness",
    Nodule_Deg       = "Degree",
    Nodule_Btw       = "Betweenness"
  ) %>%
  # 添加第一级表头：生态位分组
  add_header_row(
    values    = c("", "", "Rootzone", "Rhizosphere", "Root", "Nodule"),
    colwidths = c(1, 1, 2, 2, 2, 2)
  ) %>%
  # 三线表样式
  theme_booktabs() %>%
  # 字体
  font(fontname = "Times New Roman", part = "all") %>%
  fontsize(size = 8, part = "all") %>%
  bold(part = "header") %>%
  # 列宽自适应
  autofit() %>%
  # 表头居中，数值列居中
  align(align = "center", part = "all") %>%
  align(j = 1:2, align = "left", part = "body") %>%
  # 合并第一级表头中的空白单元格
  merge_at(i = 1, j = 1:2, part = "header") %>%
  # 加粗第一级表头
  bold(i = 1, part = "header") %>%
  # 加线
  hline_top(border = fp_border(width = 1.5), part = "header") %>%
  hline_bottom(border = fp_border(width = 1.5), part = "body")

ft

# -----------------------------------------------------------------------------
# 3. 导出 Word 和 CSV
# -----------------------------------------------------------------------------
# 保存为 Word 三线表（可直接插入论文附件）
doc <- read_docx() %>%
  body_add_par("Table S4. Genera of AMF and rhizobia contributing to the top 10 nodes by degree or betweenness within each niche bipartite network.", style = "heading 3") %>%
  body_add_flextable(ft) %>%
  body_add_par("Note: Numbers indicate the count of top-10 nodes assigned to each genus within each niche × ranking criterion. AMF nodes without genus-level annotation are labeled as 'Unclassified'. Blank cells indicate the genus was not present among the top-10 nodes for that niche × metric combination.", style = "Normal")

print(doc, target = file.path(output_dir, "TableS4_key_nodes.docx"))

# 同时保存宽表 CSV，方便手工调整
write.csv(table_display, file.path(output_dir, "TableS4_key_nodes.csv"), row.names = FALSE)

cat("\nTable S4 已导出：\n",
    "  - TableS4_key_nodes.docx（三线表 Word 版）\n",
    "  - TableS4_Genus_Key_Nodes.csv（宽表，可手工调整）\n")
###########全局网络拓扑参数柱形图绘制################
# =============================================================================
# 全局网络拓扑参数柱状图（1行分面，排除 Modularity）
# 横轴缩写：RZS / RS / RE / NE（按此顺序）
# 指标缩写与雷达图一致
# 配色：低饱和度清新柔和
# =============================================================================

library(tidyverse)

setwd("E:/Github/Soil-legacy-effect-figures/")
output_dir <- "Fig4_FigS9_TableS3_TableS4/"

# 读取全局拓扑参数
global_topo <- read.csv(
  file.path(output_dir, "Global_Network_Topology_All_Niches.csv"),
  check.names = FALSE, stringsAsFactors = FALSE
)

# ---- 1. 生态位缩写映射（顺序：RZS / RS / RE / NE）----
niche_levels <- c("Rootzone", "Rhizosphere", "Root", "Nodule")
niche_abbr   <- c(
  "Rootzone"    = "RZS",
  "Rhizosphere" = "RS",
  "Root"        = "RE",
  "Nodule"      = "NE"
)
niche_levels_abbr <- c("RZS", "RS", "RE", "NE")

global_topo$Niche <- factor(global_topo$Niche, levels = niche_levels)

# ---- 2. 指标缩写映射（与雷达图一致；额外指标给合理缩写）----
metric_abbr <- c(
  "Node"                   = "Nod",
  "Edge"                   = "Edg",
  "Density"                = "Den",
  "Avg_Degree"             = "Deg",
  "Cohesion_Positive"      = "Coh.pos",
  "Cohesion_Negative"      = "Coh.neg",
  "Cohesion_Ratio"         = "Coh.ratio",
  "Robustness_NaturalConn" = "Robust",
  "Positive_Edges"         = "Pos.Edg",
  "Negative_Edges"         = "Neg.Edg"
)
metrics_plot <- names(metric_abbr)

# ---- 3. 转为长格式，Niche_a 转为因子并固定顺序 RZS/RS/RE/NE ----
global_long <- global_topo %>%
  dplyr::select(Niche, all_of(metrics_plot)) %>%
  pivot_longer(cols = all_of(metrics_plot),
               names_to = "Metric", values_to = "Value") %>%
  mutate(
    Metric  = factor(Metric, levels = metrics_plot),
    Niche   = factor(Niche,  levels = niche_levels),
    Niche_a = niche_abbr[as.character(Niche)]
  )

global_long$Niche_a <- factor(global_long$Niche_a, levels = niche_levels_abbr)

# 数值标注格式：≥100 取整；<1 取 3 位；其余 2 位
format_value <- function(x) {
  ifelse(x >= 100, sprintf("%.0f", x),
         ifelse(x < 1, sprintf("%.3f", x),
                sprintf("%.2f", x)))
}
global_long$Value_label <- format_value(global_long$Value)

# ---- 4. 配色：低饱和度、清新柔和 ----
# 与主图已有粉彩色系整体协调，但不重复
niche_colors <- c(
  "RZS" = "#94BFD8",   # 柔和天蓝
  "RS"  = "#9FD1BD",   # 清新薄荷
  "RE"  = "#E8A9AE",   # 柔和玫瑰
  "NE"  = "#B8A8CF"    # 柔和薰衣草紫
)

# ---- 5. 绘图 ----
p <- ggplot(global_long, aes(x = Niche_a, y = Value, fill = Niche_a)) +
  geom_col(width = 0.7, color = "grey25", linewidth = 0.2) +
  geom_text(aes(label = Value_label),
            vjust = -0.4, size = 1.9, family = "sans") +
  facet_wrap(~ Metric, scales = "free_y", nrow = 1,
             labeller = labeller(Metric = metric_abbr)) +
  scale_fill_manual(values = niche_colors, breaks = niche_levels_abbr) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.20))) +
  theme_bw(base_size = 7, base_family = "sans") +
  theme(
    legend.position    = "none",
    strip.text         = element_text(size = 7, face = "plain"),
    axis.text.x        = element_text(size = 6, color = "black"),
    axis.text.y        = element_text(size = 6, color = "black"),
    axis.title         = element_text(size = 7),
    panel.grid.minor   = element_blank(),
    panel.grid.major.x = element_blank()
  ) +
  labs(x = NULL, y = NULL)

p

# ---- 6. 输出 ----
ggsave(file.path(output_dir, "Fig4K_global_topology.pdf"), p,
       device = cairo_pdf, width = 240, height = 35, units = "mm")
cat("\n全局拓扑柱状图已导出：\n",
    "  - Global_Network_Topology_Bar.pdf/png\n")
