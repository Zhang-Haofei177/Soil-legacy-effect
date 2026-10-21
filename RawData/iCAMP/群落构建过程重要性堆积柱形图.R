#setwd("D:/科研数据/分析方法/ICAMP/细菌/Out")
library(reshape2)
library(ggplot2)
setwd("D:/科研数据/分析方法/ICAMP/可视化/Bacteria/群落构建过程贡献可视化")
a<-read.csv("Bacteria_1.ProcessImportance_EachGroup.csv",header = T)
group <- read.csv("group.csv",header = T,row.names = 1)
colnames(group)[3] <- "Group"
treat_name <- group$Group
a2 <- a[a$Group %in% treat_name,]
a2 <- a2[3:8]
a2_l <- melt(a2,id.vars = c("Group"),variable.name = "Assembly Process")
#a2_l$Niche <- factor(a2_l$Niche,levels = c("Original","Rootzone","Rhizosphere","Root","Nodule"))
#a2_l$treatment <- factor(a2_l$treatment,levels = c("N0","N2","N4","N6"))
a2_l$`Assembly Process` <- factor(a2_l$`Assembly Process`,levels = c("HoS","HeS","DL","HD","DR"))
a2_l$Group <- factor(a2_l$Group,levels = c("N0.O","N2.O","N4.O","N6.O",
                                           "N0.Z","N2.Z","N4.Z","N6.Z",
                                           "N0.RH","N2.RH","N4.RH","N6.RH",
                                           "N0.RT","N2.RT","N4.RT","N6.RT",
                                           "N0.N","N2.N","N4.N","N6.N"))
unique(a2_l$Group)
#设置各个群落组装过程的配色
color_assembly_Process <- c(
  "HeS" = "#5a8fd4",    # 稍微明亮的深蓝色
  "HoS" = "#f39c12",    # 温暖的金黄色
  "DL" = "#1abc9c",     # 清新的浅绿色
  "HD" = "#e74c3c",     # 鲜红色
  "DR" = "#7f4f2f"      # 更柔和的褐色
)
#colnames(a2_l)
p <- ggplot(a2_l, aes(Group, value*100, fill = `Assembly Process`)) +
  geom_rect(aes(xmin = 0,xmax = 4.5,ymin = -Inf,ymax =Inf),fill = "#f0f7ff",alpha=1)+
  geom_rect(aes(xmin = 4.5,xmax = 8.5,ymin = -Inf,ymax = Inf),fill = "#fffde7",alpha=1)+
  geom_rect(aes(xmin = 8.5,xmax = 12.5,ymin = -Inf,ymax = Inf),fill = "#f0f7ff",alpha=1)+
  geom_rect(aes(xmin =12.5, xmax = 16.5, ymin = -Inf, ymax = Inf), fill = "#fffde7", alpha = 1)+
  geom_rect(aes(xmin = 16.5,xmax = 21,ymin = -Inf,ymax = Inf),fill = "#f0f7ff",alpha=1)+
  geom_col(position = 'stack', width = 0.6) +
  scale_fill_manual(values = color_assembly_Process) +  # 使用颜色映射
  labs(x = '', y = "Relative importance(%)", fill = 'Assembly Process') +
  theme_classic() +
  theme(
    panel.border = element_rect(color = "black", fill = NA, size = 1),
    plot.title = element_text(size = 14, hjust = 0.5, color = "#333333", face = "bold", margin = margin(b = 10)),
    axis.text.x = element_text(angle = 0, vjust = 0.5, face = "bold", color = "#333333"),
    plot.margin = margin(10, 10, 10, 10, unit = "pt"),
    legend.position = "none",
    text = element_text(family = "serif")
  )
p
ggsave(plot = p,filename = "细菌群落构建过程重要性.pdf",device = "pdf",dpi = 300,width = 5,height = 3)
#绘制图例
# 创建单独的图例图形
legend_plot <- ggplot(a2_l, aes(x = 1, y = 1, fill = `Assembly Process`)) +
  geom_bar(stat = "identity") +
  scale_fill_manual(values = color_assembly_Process) +
  theme_void() +  # 不需要背景和坐标轴
  theme(
    legend.title = element_text(size = 12, family = "serif" ,face = "bold"),
  legend.text = element_text(size = 10, family = "serif",face = "bold"),
    legend.position = "right"
  ) +
  guides(fill = guide_legend(title = "Assembly Process"))

# 显示单独的图例
legend_plot
ggsave(plot = legend_plot,filename = "图例_群落构建过程重要性.pdf",device = "pdf",dpi = 300,width = 4,height = 3)
# 创建横向放置的图例图形，图例在底部
legend_plot_bottom <- ggplot(a2_l, aes(x = 1, y = 1, fill = `Assembly Process`)) +
  geom_bar(stat = "identity") +
  scale_fill_manual(values = color_assembly_Process) +
  theme_void() +  # 不需要背景和坐标轴
  theme(
    legend.title = element_text(size = 12, family = "serif", face = "bold"),
    legend.text = element_text(size = 10, family = "serif", face = "bold"),
    legend.position = "bottom",  # 图例放在底部
    legend.direction = "horizontal",  # 图例横向排列
    legend.box = "horizontal",  # 图例框也是横向排列
    legend.box.just = "center"  # 图例居中对齐
  ) +
  guides(fill = guide_legend(title = "Assembly Process"))

# 显示横向放置的图例
legend_plot_bottom
ggsave(plot = legend_plot_bottom,filename = "横置图例_群落构建过程重要性.pdf",device = "pdf",dpi = 300,width =7,height = 3)
########################画单独施氮量###########
a<-read.csv("Bacteria_1.ProcessImportance_EachGroup.csv",header = T)
group <- read.csv("group.csv",header = T,row.names = 1)
colnames(group)[3] <- "Group"
treat_name <- c("N0","N2","N4","N6")
a2 <- a[a$Group %in% treat_name,]
a2 <- a2[3:8]

a2_l <- melt(a2,id.vars = c("Group"),variable.name = "Assembly Process")
a2_l$`Assembly Process` <- factor(a2_l$`Assembly Process`,levels = c("HoS","HeS","DL","HD","DR"))
a2_l$Group <- factor(a2_l$Group,levels = c("N0","N2","N4","N6"))
unique(a2_l$Group)
#设置各个群落组装过程的配色
color_assembly_Process <- c(
  "HeS" = "#5a8fd4",    # 稍微明亮的深蓝色
  "HoS" = "#f39c12",    # 温暖的金黄色
  "DL" = "#1abc9c",     # 清新的浅绿色
  "HD" = "#e74c3c",     # 鲜红色
  "DR" = "#7f4f2f"      # 更柔和的褐色
)
#colnames(a2_l)
p <- ggplot(a2_l, aes(Group, value*100, fill = `Assembly Process`)) +
  geom_rect(aes(xmin = 0,xmax = 5,ymin = -Inf,ymax =Inf),fill = "#f0f7ff",alpha=1)+
  geom_col(position = 'stack', width = 0.6) +
  scale_fill_manual(values = color_assembly_Process) +  # 使用颜色映射
  labs(x = '', y = "Relative importance(%)", fill = 'Assembly Process') +
  theme_classic() +
  theme(
    panel.border = element_rect(color = "black", fill = NA, size = 1),
    plot.title = element_text(size = 14, hjust = 0.5, color = "#333333", face = "bold", margin = margin(b = 10)),
    axis.text.x = element_text(angle = 0, vjust = 0.5, face = "bold", color = "#333333"),
    plot.margin = margin(10, 10, 10, 10, unit = "pt"),
    legend.position = "none",
    text = element_text(family = "serif")
  )
p
ggsave(plot = p,filename = "4个氮梯度_群落构建过程重要性.pdf",device = "pdf",dpi = 300,width = 2,height = 3)
########################画不同部位###########
a<-read.csv("Bacteria_1.ProcessImportance_EachGroup.csv",header = T)
group <- read.csv("group.csv",header = T,row.names = 1)
colnames(group)[3] <- "Group"
treat_name <- c("Original","Rootzone","Rhizosphere","Root","Nodule")
a2 <- a[a$Group %in% treat_name,]
a2 <- a2[3:8]

a2_l <- melt(a2,id.vars = c("Group"),variable.name = "Assembly Process")
a2_l$`Assembly Process` <- factor(a2_l$`Assembly Process`,levels = c("HoS","HeS","DL","HD","DR"))
a2_l$Group <- factor(a2_l$Group,levels = c("Original","Rootzone","Rhizosphere","Root","Nodule"))
unique(a2_l$Group)
#设置各个群落组装过程的配色
color_assembly_Process <- c(
  "HeS" = "#5a8fd4",    # 稍微明亮的深蓝色
  "HoS" = "#f39c12",    # 温暖的金黄色
  "DL" = "#1abc9c",     # 清新的浅绿色
  "HD" = "#e74c3c",     # 鲜红色
  "DR" = "#7f4f2f"      # 更柔和的褐色
)
#colnames(a2_l)
p <- ggplot(a2_l, aes(Group, value*100, fill = `Assembly Process`)) +
  geom_rect(aes(xmin = 0,xmax = 6,ymin = -Inf,ymax =Inf),fill = "#f0f7ff",alpha=1)+
  geom_col(position = 'stack', width = 0.6) +
  scale_fill_manual(values = color_assembly_Process) +  # 使用颜色映射
  labs(x = '', y = "Relative importance(%)", fill = 'Assembly Process') +
  theme_classic() +
  theme(
    panel.border = element_rect(color = "black", fill = NA, size = 1),
    plot.title = element_text(size = 14, hjust = 0.5, color = "#333333", face = "bold", margin = margin(b = 10)),
    axis.text.x = element_text(angle = 0, vjust = 0.5, face = "bold", color = "#333333"),
    plot.margin = margin(10, 10, 10, 10, unit = "pt"),
    legend.position = "none",
    text = element_text(family = "serif")
  )
p
ggsave(plot = p,filename = "5个部位_群落构建过程重要性.pdf",device = "pdf",dpi = 300,width = 2.5,height = 3)
########################施氮量和不同部位，9个柱子画一张图上###########
a<-read.csv("Bacteria_1.ProcessImportance_EachGroup.csv",header = T)
group <- read.csv("group.csv",header = T,row.names = 1)
colnames(group)[3] <- "Group"
treat_name <- c("Original","Rootzone","Rhizosphere","Root","Nodule")
a2 <- a[a$Group %in% treat_name,]
a2 <- a2[3:8]

a2_l <- melt(a2,id.vars = c("Group"),variable.name = "Assembly Process")
a2_l$`Assembly Process` <- factor(a2_l$`Assembly Process`,levels = c("HoS","HeS","DL","HD","DR"))
a2_l$Group <- factor(a2_l$Group,levels = c("Original","Rootzone","Rhizosphere","Root","Nodule"))
unique(a2_l$Group)
#设置各个群落组装过程的配色
color_assembly_Process <- c(
  "HeS" = "#5a8fd4",    # 稍微明亮的深蓝色
  "HoS" = "#f39c12",    # 温暖的金黄色
  "DL" = "#1abc9c",     # 清新的浅绿色
  "HD" = "#e74c3c",     # 鲜红色
  "DR" = "#7f4f2f"      # 更柔和的褐色
)
#colnames(a2_l)
p <- ggplot(a2_l, aes(Group, value*100, fill = `Assembly Process`)) +
  geom_rect(aes(xmin = 0,xmax = 6,ymin = -Inf,ymax =Inf),fill = "#f0f7ff",alpha=1)+
  geom_col(position = 'stack', width = 0.6) +
  scale_fill_manual(values = color_assembly_Process) +  # 使用颜色映射
  labs(x = '', y = "Relative importance(%)", fill = 'Assembly Process') +
  theme_classic() +
  theme(
    panel.border = element_rect(color = "black", fill = NA, size = 1),
    plot.title = element_text(size = 14, hjust = 0.5, color = "#333333", face = "bold", margin = margin(b = 10)),
    axis.text.x = element_text(angle = 0, vjust = 0.5, face = "bold", color = "#333333"),
    plot.margin = margin(10, 10, 10, 10, unit = "pt"),
    legend.position = "none",
    text = element_text(family = "serif")
  )
p
ggsave(plot = p,filename = "施氮量和部位_群落构建过程重要性.pdf",device = "pdf",dpi = 300,width = 2.5,height = 3)
