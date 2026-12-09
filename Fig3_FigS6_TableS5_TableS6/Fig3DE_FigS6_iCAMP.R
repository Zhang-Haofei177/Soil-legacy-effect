# =============================================================================
# iCAMP 群落构建过程贡献堆叠柱形图 — 直接操作，无自定义函数
# 需求：
#   (1) OFS：横轴 CK/M/NPK，展示三个处理的过程贡献
#   (2) SSC：分面（RZS / RS / RE / NE），每个分面内横轴 CK/M/NPK
# 颜色方案：HeS=#5a8fd4, HoS=#f39c12, DL=#1abc9c, HD=#e74c3c, DR=#7f4f2f
# =============================================================================
rm(list = ls())
library(readr)
library(dplyr)
library(tidyr)
library(ggplot2)
library(patchwork)
library(scales)

setwd("E:/Github/Soil-legacy-effect-figures/")

# ----------------------------- 颜色与顺序 -----------------------------
color_ap <- c(
  "HeS" = "#325E98",
  "HoS" = "#EBAA3B",
  "DL"  = "#42B4A0",
  "HD"  = "#E47C7B",
  "DR"  = "#D9D9D9"
)
process_order <- c("HoS", "HeS", "DL", "HD", "DR")
process_labels <- c(
  "HoS" = "Homogeneous\nSelection",
  "HeS" = "Heterogeneous\nSelection",
  "DL"  = "Dispersal\nLimitation",
  "HD"  = "Homogenizing\nDispersal",
  "DR"  = "Drift & Others"
)

treat_levels <- c("CK", "M", "NPK")
niche_levels <- c("Original", "Rootzone", "Rhizosphere", "Root", "Nodule")
niche_abbr <- c("O" = "Original", "Z" = "Rootzone", "RH" = "Rhizosphere", 
                "RT" = "Root", "N" = "Nodule")

# 主题修改：字体全部 sans，6pt，plain；线条 0.5pt
theme_base <- theme_classic() +
  theme(panel.grid = element_blank(),
        panel.background = element_rect(color = 'black', fill = 'transparent',
                                        linewidth = 0.5),
    axis.line = element_blank(),                                          # 移除坐标轴轴线
    plot.title = element_text(size = 6, hjust = 0.5, face = "plain", 
                              margin = margin(b = 10)),
    axis.text.x = element_text(size = 6, angle = 0, vjust = 0.5, face = "plain"),
    axis.text.y = element_text(size = 6, face = "plain"),
    axis.title = element_text(size = 6, face = "plain"),
    strip.background = element_rect(fill = "white", color = "black", size = 0.5),  # 添加白色背景和边框
    strip.text = element_text(size = 6, face = "plain"),
    legend.position = "bottom",
    legend.title = element_blank(),
    legend.text = element_text(size = 6, face = "plain"),
    text = element_text(family = "sans")
  )
# ============================================================
# Load data
# ============================================================
amf_proc <- read_csv("RawData/iCAMP/AMF_Output/AMF_CKMN.ProcessImportance_EachGroup.csv", show=F)
rhi_proc <- read_csv("RawData/iCAMP/Rhizobia_Output/Rhi_CKMN.ProcessImportance_EachGroup.csv", show=F)
amf_bin  <- read_csv("RawData/iCAMP/AMF_Output/AMF_CKMN.BinContributeToProcess_EachGroup.csv", show=F)
rhi_bin  <- read_csv("RawData/iCAMP/Rhizobia_Output/Rhi_CKMN.BinContributeToProcess_EachGroup.csv", show=F)
amf_turn <- read_csv("RawData/iCAMP/AMF_Output/AMF_CKMN.ProcessImportance_EachTurnover.csv", show=F)
rhi_turn <- read_csv("RawData/iCAMP/Rhizobia_Output/Rhi_CKMN.ProcessImportance_EachTurnover.csv", show=F)
amf_taxbin <- read_csv("RawData/iCAMP/AMF_Output/AMF_CKMN.Taxon_Bin.csv", show=F)
rhi_taxbin <- read_csv("RawData/iCAMP/Rhizobia_Output/Rhi_CKMN.Taxon_Bin.csv", show=F)
group_df <- read_csv("RawData/Metadata/group.csv", show=F)

# OFS绘制#
OFS_group <- c("CK.O","M.O","NPK.O")
amf_o_proc <- amf_proc[amf_proc$Group %in% OFS_group,-(1:2)]
head(amf_o_proc)
write.csv(amf_o_proc,"RawData/iCAMP/AMF_OFS_Process.csv")
SSC_group <- c( "CK.Z","M.Z","NPK.Z",
                "CK.RH","M.RH","NPK.RH",
                "CK.RT","M.RT","NPK.RT",
                "CK.N","M.N","NPK.N")
amf_ssc_proc <- amf_proc[amf_proc$Group %in% SSC_group,-(1:2)]
head(amf_ssc_proc)
write.csv(amf_ssc_proc,"RawData/iCAMP/AMF_SSC_Process.csv")
####################
# ===================== 继续后续脚本 =====================

# ----------------------------- 辅助函数：宽→长格式 -----------------------------
prepare_plot_data <- function(df) {
  # 输入 df 必须包含 Group, HeS, HoS, DL, HD, DR 六列
  df_long <- df %>%
    pivot_longer(cols = all_of(process_order), 
                 names_to = "Process", 
                 values_to = "Proportion") %>%
    mutate(
      treatment = sub("\\..*", "", Group),          # 提取 "CK","M","NPK"
      niche_abbr = sub(".*\\.", "", Group),         # 提取 "O","Z","RH","RT","N"
      niche = recode(niche_abbr, !!!niche_abbr)     # 转为全称
    ) %>%
    mutate(
      treatment = factor(treatment, levels = treat_levels),
      niche = factor(niche, levels = niche_levels),
      Process = factor(Process, levels = process_order)
    ) %>%
    select(-niche_abbr, -Group)
  return(df_long)
}

# ----------------------------- 准备 AMF 数据 -----------------------------
amf_o_long <- prepare_plot_data(amf_o_proc)
amf_ssc_long <- prepare_plot_data(amf_ssc_proc)

# ----------------------------- 准备根瘤菌数据 -----------------------------
rhi_o_proc <- rhi_proc[rhi_proc$Group %in% OFS_group, ]
rhi_ssc_proc <- rhi_proc[rhi_proc$Group %in% SSC_group, ]
rhi_o_long <- prepare_plot_data(rhi_o_proc)
rhi_ssc_long <- prepare_plot_data(rhi_ssc_proc)
head(rhi_o_proc)
write.csv(rhi_o_proc,"RawData/iCAMP/Rhi_OFS_Process.csv")
head(rhi_ssc_proc)
write.csv(rhi_ssc_proc,"RawData/iCAMP/Rhi_SSC_Process.csv")
# ----------------------------- 绘图函数 -----------------------------
# OFS：仅显示 Original 生态位
plot_ofs <- function(long_df, microbe_name) {
  df_sub <- long_df %>% filter(niche == "Original")
  p <- ggplot(df_sub, aes(x = treatment, y = Proportion * 100, fill = Process)) +
    geom_col(position = "stack", width = 0.6) +
    scale_fill_manual(values = color_ap, labels = process_labels) +
    labs(
      title = paste(microbe_name, "— OFS (Original)"),
      x = NULL,
      y = "Relative importance (%)"
    ) +
    coord_cartesian(ylim = c(0, 100)) +
    theme_base +
    theme(axis.text.x = element_text(angle = 0))
  return(p)
}

# SSC：排除 Original，按四个生态位分面
plot_ssc <- function(long_df, microbe_name) {
  df_sub <- long_df %>%
    filter(niche != "Original") %>%
    mutate(niche = factor(niche, levels = c("Rootzone", "Rhizosphere", "Root", "Nodule")))
  p <- ggplot(df_sub, aes(x = treatment, y = Proportion * 100, fill = Process)) +
    geom_col(position = "stack", width = 0.6) +
    scale_fill_manual(values = color_ap, labels = process_labels) +
    facet_wrap(~ niche, nrow = 1, scales = "free_x") +
    labs(
      title = paste(microbe_name, "— SSC (Rootzone → Nodule)"),
      x = NULL,
      y = "Relative importance (%)"
    ) +
    coord_cartesian(ylim = c(0, 100)) +
    theme_base +
    theme(axis.text.x = element_text(angle = 0))   # strip.text 已在 theme_base 中定义
  return(p)
}

# ----------------------------- 绘制并保存 OFS 组合图 -----------------------------
p_OFS_amf <- plot_ofs(amf_o_long, "AMF")
p_OFS_rhi <- plot_ofs(rhi_o_long, "Rhizobia")

combined_OFS <- p_OFS_rhi + p_OFS_amf + 
  plot_annotation(tag_levels = "A") &
  theme(legend.position = "bottom")
combined_OFS
ggsave("FigS6/FigS6_iCAMP_OFS.pdf", 
       combined_OFS, width = 60, height = 60, device = "pdf", dpi = 300,units = "mm")

# ----------------------------- 绘制并保存 SSC 组合图 -----------------------------
p_SSC_amf <- plot_ssc(amf_ssc_long, "AMF")
p_SSC_rhi <- plot_ssc(rhi_ssc_long, "Rhizobia")

combined_SSC <- p_SSC_amf / p_SSC_rhi + 
  plot_annotation(tag_levels = "A") &
  theme(legend.position = "bottom")
combined_SSC
ggsave("Fig3_FigS6_TableS5_TableS6/Fig3DE_iCAMP.pdf", 
       combined_SSC, width = 80, height = 125, device = "pdf", dpi = 300,units = "mm")