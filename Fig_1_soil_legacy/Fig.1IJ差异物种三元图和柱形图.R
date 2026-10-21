# ==============================================================================
# 三元相图绘制脚本（适用于三个处理组的扩增子数据）
# 数据：Rhizobia 和 AMF 的 ASV 表、分类表、样本信息及系统发育树
# 分组：CK.O、M.O、NPK.O（均为 Original 生境）
# 差异分析：DESeq2，显著性阈值 padj < 0.05
# 颜色：基于属水平（使用预设颜色映射，其他归为 Others）
# 形状：显著富集于某处理的 ASV 为三角形，否则为圆形
# 绘图：使用 ggtern
# ==============================================================================

rm(list = ls())
setwd("E:/施肥类型的遗留效应")

# 加载包
library(phyloseq)
library(DESeq2)
library(ggplot2)
library(ggtern)
library(RColorBrewer)  # 可能不再需要，但保留
library(ape)

# 创建输出目录
output_dir <- "08_Figures/Fig_1_soil_legacy"
if (!dir.exists(output_dir)) {
  dir.create(output_dir, recursive = TRUE)
}

# 加载预设的颜色映射文件
load("Rhizobia_Genus_color_mapping.RData")
rhi_cols <- CS_cols  # 重命名
load("AMF_Genus_color_mapping.RData")
amf_cols <- CS_cols

# ==============================================================================
# 1. 读取数据
# ==============================================================================
rhi_asv <- read.csv("00_RawData/ASV_tables/Rhizobia_ASV.csv", header = TRUE, row.names = 1)
rhi_tax <- read.csv("00_RawData/ASV_tables/Rhizobia_tax.csv", header = TRUE, row.names = 1)
amf_asv <- read.csv("00_RawData/ASV_tables/AMF_ASV.csv", header = TRUE, row.names = 1)
amf_tax <- read.csv("00_RawData/ASV_tables/AMF_tax.csv", header = TRUE, row.names = 1)

group <- read.csv("00_RawData/Metadata/group.csv", header = TRUE, row.names = 1)
group_o <- group[grepl("Original", group$Niche), ]

rhi_asv_o <- rhi_asv[, rownames(group_o)]
amf_asv_o <- amf_asv[, rownames(group_o)]

rhi_asv_mat <- as.matrix(rhi_asv_o)
amf_asv_mat <- as.matrix(amf_asv_o)
rhi_tax_mat <- as.matrix(rhi_tax)
amf_tax_mat <- as.matrix(amf_tax)

rhi_tree <- read.tree("00_RawData/ASV_tables/Rhizobia_tree.nwk")
amf_tree <- read.tree("00_RawData/ASV_tables/AMF_tree.nwk")

# ==============================================================================
# 2. 构建 phyloseq 对象
# ==============================================================================
sample_data_rhi <- sample_data(data.frame(
  treatment = factor(group_o$treatment, levels = c("CK", "M", "NPK")),
  row.names = rownames(group_o)
))
sample_data_amf <- sample_data(data.frame(
  treatment = factor(group_o$treatment, levels = c("CK", "M", "NPK")),
  row.names = rownames(group_o)
))

phy_rhi <- phyloseq(
  otu_table(rhi_asv_mat, taxa_are_rows = TRUE),
  sample_data(sample_data_rhi),
  tax_table(rhi_tax_mat),
  phy_tree(rhi_tree)
)
phy_amf <- phyloseq(
  otu_table(amf_asv_mat, taxa_are_rows = TRUE),
  sample_data(sample_data_amf),
  tax_table(amf_tax_mat),
  phy_tree(amf_tree)
)

# 过滤总读数为 0 的 ASV
phy_rhi <- filter_taxa(phy_rhi, function(x) sum(x) > 0, TRUE)
phy_amf <- filter_taxa(phy_amf, function(x) sum(x) > 0, TRUE)

# ==============================================================================
# 3. DESeq2 分析与三元图绘制函数
# ==============================================================================
run_deseq2_ternary <- function(physeq, output_prefix, genus_cols) {
  
  dds <- phyloseq_to_deseq2(physeq, ~ treatment)
  dds <- DESeq(dds, test = "Wald", fitType = "local")
  
  cat("Results names for", output_prefix, ":\n")
  print(resultsNames(dds))
  
  # 提取两两比较结果
  res_CK_vs_M <- results(dds, contrast = c("treatment", "CK", "M"), alpha = 0.05)
  res_M_vs_NPK <- results(dds, contrast = c("treatment", "M", "NPK"), alpha = 0.05)
  res_NPK_vs_CK <- results(dds, contrast = c("treatment", "NPK", "CK"), alpha = 0.05)
  
  tax_df <- as.data.frame(tax_table(physeq))
  
  res_CK_vs_M_df <- as.data.frame(res_CK_vs_M)
  res_CK_vs_M_df$Genus <- tax_df[rownames(res_CK_vs_M_df), "Genus"]
  res_M_vs_NPK_df <- as.data.frame(res_M_vs_NPK)
  res_M_vs_NPK_df$Genus <- tax_df[rownames(res_M_vs_NPK_df), "Genus"]
  res_NPK_vs_CK_df <- as.data.frame(res_NPK_vs_CK)
  res_NPK_vs_CK_df$Genus <- tax_df[rownames(res_NPK_vs_CK_df), "Genus"]
  
  # 输出差异分析结果（保存到 output_dir）
  write.csv(res_CK_vs_M_df, file = file.path(output_dir, paste0(output_prefix, "_DESeq2_CK_vs_M.csv")))
  write.csv(res_M_vs_NPK_df, file = file.path(output_dir, paste0(output_prefix, "_DESeq2_M_vs_NPK.csv")))
  write.csv(res_NPK_vs_CK_df, file = file.path(output_dir, paste0(output_prefix, "_DESeq2_NPK_vs_CK.csv")))
  
  # 显著富集集合
  alpha <- 0.05
  CK_taxa <- unique(c(
    rownames(subset(res_CK_vs_M_df, padj < alpha & log2FoldChange > 0)),
    rownames(subset(res_NPK_vs_CK_df, padj < alpha & log2FoldChange < 0))
  ))
  M_taxa <- unique(c(
    rownames(subset(res_CK_vs_M_df, padj < alpha & log2FoldChange < 0)),
    rownames(subset(res_M_vs_NPK_df, padj < alpha & log2FoldChange > 0))
  ))
  NPK_taxa <- unique(c(
    rownames(subset(res_M_vs_NPK_df, padj < alpha & log2FoldChange < 0)),
    rownames(subset(res_NPK_vs_CK_df, padj < alpha & log2FoldChange > 0))
  ))
  
  # 归一化计数均值矩阵
  norm_counts <- counts(dds, normalized = TRUE)
  baseMean_per_group <- sapply(
    levels(dds$treatment),
    function(lvl) rowMeans(norm_counts[, dds$treatment == lvl, drop = FALSE])
  )
  colnames(baseMean_per_group) <- levels(dds$treatment)  # CK, M, NPK
  
  # 过滤归一化后总和为 0 的 ASV
  baseMean_per_group <- baseMean_per_group[rowSums(baseMean_per_group) > 0, , drop = FALSE]
  kept_ASVs <- rownames(baseMean_per_group)
  
  # 转换为比例（三元图坐标）
  prop_mat <- baseMean_per_group / rowSums(baseMean_per_group)
  prop_df <- as.data.frame(prop_mat)
  colnames(prop_df) <- c("CK", "M", "NPK")
  prop_df$ASV <- rownames(prop_df)
  
  # 计算相对丰度（用于点大小）
  total_mean <- rowMeans(baseMean_per_group)
  max_total <- max(total_mean)
  prop_df$RelAbund <- total_mean / max_total
  
  # 提取属信息，并将未在颜色映射中的属归为 "Others"
  genus_all <- tax_df[kept_ASVs, "Genus"]
  genus_all[is.na(genus_all)] <- "Others"   # 先处理 NA
  # 不在映射中的属名（包括 "Others" 本身？）统一归为 "Others"
  valid_genera <- names(genus_cols)  # 包含 "Others"
  genus_all[!(genus_all %in% valid_genera)] <- "Others"
  
  # 构建颜色分组因子，顺序与颜色映射一致
  ColorGroup <- factor(genus_all, levels = valid_genera)
  
  # 调色板直接使用传入的颜色映射（包含 Others）
  palette_with_others <- genus_cols
  
  # 形状
  tax_shapes <- rep(19, length(kept_ASVs))
  names(tax_shapes) <- kept_ASVs
  tax_shapes[CK_taxa] <- 17
  tax_shapes[M_taxa] <- 17
  tax_shapes[NPK_taxa] <- 17
  prop_df$Shape <- factor(tax_shapes[prop_df$ASV], levels = c(17, 19))
  
  # 将 ColorGroup 和 Shape 添加到 prop_df
  prop_df$ColorGroup <- ColorGroup
  
  # 绘制三元图
  p <- ggtern(data = prop_df, aes(x = CK, y = M, z = NPK)) +
    geom_point(aes(color = ColorGroup, shape = Shape, size = RelAbund)) +
    scale_color_manual(values = palette_with_others, name = "Genus") +
    scale_shape_manual(values = c("17" = 17, "19" = 19),
                       labels = c("17" = "Significant", "19" = "Not significant"),
                       name = "Significance") +
    scale_size_continuous(name = "Relative abundance", range = c(0.1, 5)) +
    labs(x = "CK", y = "M", z = "NPK",
         title = paste0(output_prefix, " ternary plot")) +
    theme_bw() +
    theme(legend.position = "right")
  
  # 保存 PDF
  pdf_file <- file.path(output_dir, paste0(output_prefix, "_ternary.pdf"))
  ggsave(pdf_file, p, width = 6, height = 5)
  cat("三元图已保存至:", pdf_file, "\n")
  
  return(list(
    dds = dds,
    prop_df = prop_df,
    genus_cols = genus_cols
  ))
}

# ==============================================================================
# 4. 运行分析
# ==============================================================================
cat("\n========== 分析 Rhizobia 数据 ==========\n")
result_rhi <- run_deseq2_ternary(phy_rhi, "Rhizobia", genus_cols = rhi_cols)

cat("\n========== 分析 AMF 数据 ==========\n")
result_amf <- run_deseq2_ternary(phy_amf, "AMF", genus_cols = amf_cols)

# 保存会话信息（到输出目录）
sink(file.path(output_dir, "sessionInfo_ternary.txt"))
sessionInfo()
sink()
cat("\n分析完成！所有输出已保存至:", output_dir, "\n")
############### 堆叠柱形图（美化版） ##################
# ==============================================================================
# 绘制显著富集 ASV 的属水平堆叠柱形图（接续三元图分析）
# 美化参考自用户提供的示例脚本
# ==============================================================================

library(ggplot2)
library(dplyr)

# 确保输出目录存在
if (!dir.exists(output_dir)) dir.create(output_dir, recursive = TRUE)

# 定义绘图参数（若环境中已有这些变量，可删除以下定义）
line_width_mm <- 0.5          # 线条宽度（毫米）
base_font_family <- "sans"   # 字体家族
base_font_size_pt <- 6        # 基础字号（磅）

# 定义绘图函数
plot_significant_bar <- function(physeq, dds, genus_cols, output_prefix) {
  
  # 提取两两比较结果
  res_CK_vs_M <- results(dds, contrast = c("treatment", "CK", "M"), alpha = 0.05)
  res_M_vs_NPK <- results(dds, contrast = c("treatment", "M", "NPK"), alpha = 0.05)
  res_NPK_vs_CK <- results(dds, contrast = c("treatment", "NPK", "CK"), alpha = 0.05)
  
  tax_df <- as.data.frame(tax_table(physeq))
  
  res_CK_vs_M_df <- as.data.frame(res_CK_vs_M)
  res_CK_vs_M_df$Genus <- tax_df[rownames(res_CK_vs_M_df), "Genus"]
  res_M_vs_NPK_df <- as.data.frame(res_M_vs_NPK)
  res_M_vs_NPK_df$Genus <- tax_df[rownames(res_M_vs_NPK_df), "Genus"]
  res_NPK_vs_CK_df <- as.data.frame(res_NPK_vs_CK)
  res_NPK_vs_CK_df$Genus <- tax_df[rownames(res_NPK_vs_CK_df), "Genus"]
  
  alpha <- 0.05
  CK_taxa <- unique(c(
    rownames(subset(res_CK_vs_M_df, padj < alpha & log2FoldChange > 0)),
    rownames(subset(res_NPK_vs_CK_df, padj < alpha & log2FoldChange < 0))
  ))
  M_taxa <- unique(c(
    rownames(subset(res_CK_vs_M_df, padj < alpha & log2FoldChange < 0)),
    rownames(subset(res_M_vs_NPK_df, padj < alpha & log2FoldChange > 0))
  ))
  NPK_taxa <- unique(c(
    rownames(subset(res_M_vs_NPK_df, padj < alpha & log2FoldChange < 0)),
    rownames(subset(res_NPK_vs_CK_df, padj < alpha & log2FoldChange > 0))
  ))
  
  # 构建显著 ASV 列表及处理分配
  sig_list <- list(
    CK = CK_taxa,
    M = M_taxa,
    NPK = NPK_taxa
  )
  
  # 提取每个 ASV 的属，并归为 Others（如果不在颜色映射中）
  genus_of_asv <- tax_df$Genus
  names(genus_of_asv) <- rownames(tax_df)
  genus_of_asv[is.na(genus_of_asv)] <- "Others"
  valid_genera <- names(genus_cols)  # 颜色映射中包含 "Others"
  genus_of_asv[!(genus_of_asv %in% valid_genera)] <- "Others"
  
  # 创建数据框：每个显著 ASV 一行，包含处理分配和属
  all_sig_df <- data.frame(
    ASV = unlist(sig_list),
    Treatment = rep(names(sig_list), sapply(sig_list, length)),
    stringsAsFactors = FALSE
  )
  all_sig_df$Genus <- genus_of_asv[all_sig_df$ASV]
  all_sig_df$Genus <- factor(all_sig_df$Genus, levels = valid_genera)
  
  # 统计每个处理中各属的计数（含 0 填充）
  count_df <- all_sig_df %>%
    group_by(Treatment, Genus) %>%
    summarise(Count = n(), .groups = "drop") %>%
    tidyr::complete(Treatment = c("CK", "M", "NPK"), Genus = valid_genera, fill = list(Count = 0)) %>%
    mutate(Genus = factor(Genus, levels = valid_genera))
  
  # 绘图（应用美化参数）
  p <- ggplot(count_df, aes(x = Treatment, y = Count, fill = Genus)) +
    geom_col(position = "stack", width = 0.6) +  # 黑色边框
    scale_fill_manual(values = genus_cols, name = "Genus") +
    labs(x = NULL, y = "Number of significantly enriched ASVs") +
    theme(panel.grid = element_blank(),
          panel.background = element_rect(color = 'black', fill = 'transparent',
                                          linewidth = line_width_mm),
      strip.text = element_text(family = base_font_family, size = base_font_size_pt,
                                colour = "black"),
      axis.text = element_text(family = base_font_family, size = base_font_size_pt,
                               colour = "black"),
      axis.title = element_text(family = base_font_family, size = base_font_size_pt,
                                colour = "black"),
      axis.ticks = element_line(linewidth = line_width_mm, color = "black"),
      legend.position = "none"
    )
  
  # 保存 PDF
  pdf_file <- file.path(output_dir, paste0(output_prefix, "_significant_barplot.pdf"))
  ggsave(pdf_file, p, width = 25, height = 50,device = "pdf",units = "mm",dpi = 300)
  cat("柱形图已保存至:", pdf_file, "\n")
  
  return(p)
}

# ==============================================================================
# 运行绘图
# ==============================================================================
cat("\n========== 绘制 Rhizobia 显著 ASV 柱形图 ==========\n")
p_rhi <- plot_significant_bar(phy_rhi, result_rhi$dds, rhi_cols, "Rhizobia")

cat("\n========== 绘制 AMF 显著 ASV 柱形图 ==========\n")
p_amf <- plot_significant_bar(phy_amf, result_amf$dds, amf_cols, "AMF")

cat("\n柱形图绘制完成！\n")

# ==============================================================================
# 提取显著富集 ASV 的属水平统计信息
# 依赖：已在工作环境中存在 phy_rhi, result_rhi$dds, phy_amf, result_amf$dds
#      以及颜色映射 rhi_cols, amf_cols
# 输出：CSV 文件，包含每个处理中各属的显著 ASV 数量
# ==============================================================================

library(DESeq2)
library(phyloseq)
library(dplyr)
library(tidyr)

# 确保输出目录存在
output_dir <- "08_Figures/Fig_1_soil_legacy"
if (!dir.exists(output_dir)) dir.create(output_dir, recursive = TRUE)

# 定义提取函数
extract_significant_genus_counts <- function(physeq, dds, genus_cols, prefix) {
  
  # 获取分类表
  tax_df <- as.data.frame(tax_table(physeq))
  
  # 提取两两比较结果（与之前一致）
  res_CK_vs_M <- results(dds, contrast = c("treatment", "CK", "M"), alpha = 0.05)
  res_M_vs_NPK <- results(dds, contrast = c("treatment", "M", "NPK"), alpha = 0.05)
  res_NPK_vs_CK <- results(dds, contrast = c("treatment", "NPK", "CK"), alpha = 0.05)
  
  # 转换为数据框并添加属信息
  res_CK_vs_M_df <- as.data.frame(res_CK_vs_M)
  res_CK_vs_M_df$Genus <- tax_df[rownames(res_CK_vs_M_df), "Genus"]
  res_M_vs_NPK_df <- as.data.frame(res_M_vs_NPK)
  res_M_vs_NPK_df$Genus <- tax_df[rownames(res_M_vs_NPK_df), "Genus"]
  res_NPK_vs_CK_df <- as.data.frame(res_NPK_vs_CK)
  res_NPK_vs_CK_df$Genus <- tax_df[rownames(res_NPK_vs_CK_df), "Genus"]
  
  alpha <- 0.05
  # 定义显著富集于各处理的 ASV
  CK_taxa <- unique(c(
    rownames(subset(res_CK_vs_M_df, padj < alpha & log2FoldChange > 0)),
    rownames(subset(res_NPK_vs_CK_df, padj < alpha & log2FoldChange < 0))
  ))
  M_taxa <- unique(c(
    rownames(subset(res_CK_vs_M_df, padj < alpha & log2FoldChange < 0)),
    rownames(subset(res_M_vs_NPK_df, padj < alpha & log2FoldChange > 0))
  ))
  NPK_taxa <- unique(c(
    rownames(subset(res_M_vs_NPK_df, padj < alpha & log2FoldChange < 0)),
    rownames(subset(res_NPK_vs_CK_df, padj < alpha & log2FoldChange > 0))
  ))
  
  # 构建显著 ASV 数据框
  sig_list <- list(CK = CK_taxa, M = M_taxa, NPK = NPK_taxa)
  all_sig_df <- data.frame(
    ASV = unlist(sig_list),
    Treatment = rep(names(sig_list), sapply(sig_list, length)),
    stringsAsFactors = FALSE
  )
  
  # 获取 ASV 对应的属，统一未匹配的属为 "Others"
  genus_of_asv <- tax_df$Genus
  names(genus_of_asv) <- rownames(tax_df)
  genus_of_asv[is.na(genus_of_asv)] <- "Others"
  valid_genera <- names(genus_cols)   # 颜色映射中包含 "Others"
  genus_of_asv[!(genus_of_asv %in% valid_genera)] <- "Others"
  
  all_sig_df$Genus <- genus_of_asv[all_sig_df$ASV]
  all_sig_df$Genus <- factor(all_sig_df$Genus, levels = valid_genera)
  
  # 统计每个处理中各属的数量（包含0）
  count_df <- all_sig_df %>%
    group_by(Treatment, Genus) %>%
    summarise(Count = n(), .groups = "drop") %>%
    tidyr::complete(Treatment = c("CK", "M", "NPK"),
                    Genus = valid_genera,
                    fill = list(Count = 0)) %>%
    mutate(Genus = factor(Genus, levels = valid_genera))
  
  # 保存 CSV
  out_file <- file.path(output_dir, paste0(prefix, "_significant_genus_counts.csv"))
  write.csv(count_df, out_file, row.names = FALSE)
  cat("数据已保存至:", out_file, "\n")
  
  # 打印摘要
  cat("\n=====", prefix, "显著 ASV 属水平统计 =====\n")
  print(count_df %>% pivot_wider(names_from = Treatment, values_from = Count))
  
  return(count_df)
}

# 提取 Rhizobia 数据
count_rhi <- extract_significant_genus_counts(phy_rhi, result_rhi$dds, rhi_cols, "Rhizobia")

# 提取 AMF 数据
count_amf <- extract_significant_genus_counts(phy_amf, result_amf$dds, amf_cols, "AMF")
