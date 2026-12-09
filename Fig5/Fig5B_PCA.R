suppressMessages({
  library(readr); library(dplyr); library(ggplot2); library(patchwork); library(vegan)
})
setwd("E:/Github/Soil-legacy-effect-figures")
out <- "Fig5"
treat_colors <- c("CK" = "#3162A0", "M" = "#3FBDA7", "NPK" = "#F08080")
treatment_levels <- c("CK", "M", "NPK")

ph <- read_csv("RawData/SoybeanProperties.csv", show_col_types = FALSE) %>%
  filter(group %in% treatment_levels) %>%
  mutate(treatment = factor(group, levels = treatment_levels),
         Shoot_DW = `Aboveground dry weight(g)`, Root_DW = `Root dry weight(g)`,
         Root_L = `Length(cm)`, Root_V = `RootVolume(cm3)`, Root_D = `AvgDiam(mm)`,
         Plant_N = `Total Nitrogen(mg/g)`,
         SRL = (Root_L/100)/Root_DW, RTD = Root_DW/Root_V, RD = Root_D, RN = Plant_N,
         RS = Root_DW/Shoot_DW)
res_traits <- c("SRL","RTD","RD","RN","RS")
res_log <- ph %>% mutate(across(all_of(res_traits), ~log10(.x)))
pca <- prcomp(res_log[, res_traits], center = TRUE, scale. = TRUE)
pca_var <- summary(pca)$importance
scores <- as.data.frame(pca$x[, 1:2]) %>% mutate(treatment = ph$treatment)
loadings <- as.data.frame(pca$rotation[, 1:2]) %>% tibble::rownames_to_column("trait")
perm <- adonis2(dist(scale(res_log[, res_traits])) ~ ph$treatment, permutations = 999)
asc <- 0.8*min((max(scores$PC1)-min(scores$PC1))/max(abs(loadings$PC1)),
               (max(scores$PC2)-min(scores$PC2))/max(abs(loadings$PC2)))
loadings <- loadings %>% mutate(ax = PC1*asc, ay = PC2*asc)
xl <- c(min(scores$PC1)-0.9, max(scores$PC1)+0.9)
yl <- c(min(scores$PC2)-0.9, max(scores$PC2)+0.9)

tuk_letters <- function(v) {
  tk <- TukeyHSD(aov(v ~ ph$treatment))$`ph$treatment`
  lv <- levels(ph$treatment); m <- tapply(v, ph$treatment, mean)
  o <- setNames(rep("a", length(lv)), lv)
  for (i in rownames(tk)) { pr <- strsplit(i, "-")[[1]]
    if (tk[i, "p adj"] < 0.05) o[pr[which.min(m[pr])]] <- "b" }
  o
}
lab1 <- tuk_letters(scores$PC1); lab2 <- tuk_letters(scores$PC2)

p_main <- ggplot(scores, aes(PC1, PC2, colour = treatment)) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "grey70", linewidth = 0.2) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "grey70", linewidth = 0.2) +
  stat_ellipse(aes(fill = treatment), geom = "polygon", alpha = 0.15, linewidth = 0.25, level = 0.95) +
  geom_point(aes(fill = treatment), shape = 21, size = 2, color = "black", stroke = 0.3) +
  geom_segment(data = loadings, aes(x = 0, y = 0, xend = ax, yend = ay),
               arrow = arrow(length = unit(1.2, "mm")), color = "grey30", linewidth = 0.3,
               inherit.aes = FALSE) +
  geom_text(data = loadings, aes(x = ax*1.18, y = ay*1.18, label = trait), size = 6/.pt,
            family = "sans", colour = "black", inherit.aes = FALSE) +
  scale_fill_manual(values = treat_colors) + scale_colour_manual(values = treat_colors) +
  labs(x = paste0("PC1 (", round(pca_var[2,"PC1"]*100,1), "%)"),
       y = paste0("PC2 (", round(pca_var[2,"PC2"]*100,1), "%)")) +
  coord_cartesian(xlim = xl, ylim = yl, expand = FALSE) +
  theme_bw(base_size = 6, base_family = "sans") +
  theme(text = element_text(size = 6, family = "sans", color = "black"),
        axis.text = element_text(size = 6, family = "sans", color = "black"),
        axis.title = element_text(size = 6, family = "sans", color = "black"),
        legend.position = "none", panel.grid = element_blank(),
        panel.border = element_rect(color = "black", fill = NA, linewidth = 0.3),
        axis.ticks = element_line(color = "black", linewidth = 0.2),
        axis.ticks.length = unit(0.8, "mm"), plot.margin = margin(0, 0, 0, 0))

p_top <- ggplot(scores, aes(PC1, treatment, fill = treatment)) +
  geom_violin(trim = FALSE, linewidth = 0.25, colour = "black", alpha = 0.4, width = 0.9) +
  geom_point(position = position_jitter(height = 0.05, width = 0), size = 0.65, alpha = 0.8) +
  geom_text(data = data.frame(treatment = factor(names(lab1), levels = treatment_levels),
                              lab = lab1, PC1 = xl[2]),
            aes(x = PC1, y = treatment, label = lab), inherit.aes = FALSE,
            hjust = 1.1, size = 5.6/.pt, family = "sans") +
  scale_fill_manual(values = treat_colors) +
  scale_x_continuous(limits = xl, expand = c(0,0)) +
  labs(x = NULL, y = NULL) +
  theme_bw(base_size = 6, base_family = "sans") +
  theme(panel.grid = element_blank(),
        panel.border = element_rect(color = "black", linewidth = 0.3, fill = NA),
        axis.text.x = element_blank(), axis.ticks.x = element_blank(),
        axis.text.y = element_text(size = 5.4, color = "black"),
        axis.ticks.y = element_line(color = "black", linewidth = 0.2),
        legend.position = "none", plot.margin = margin(1, 0, 0, 26))

p_right <- ggplot(scores, aes(treatment, PC2, fill = treatment)) +
  geom_violin(trim = FALSE, linewidth = 0.25, colour = "black", alpha = 0.4, width = 0.9) +
  geom_point(position = position_jitter(width = 0.05, height = 0), size = 0.65, alpha = 0.8) +
  geom_text(data = data.frame(treatment = factor(names(lab2), levels = treatment_levels),
                              lab = lab2, PC2 = yl[2]),
            aes(x = treatment, y = PC2, label = lab), inherit.aes = FALSE,
            vjust = 1.2, size = 5.6/.pt, family = "sans") +
  scale_fill_manual(values = treat_colors) +
  scale_y_continuous(limits = yl, expand = c(0,0)) +
  labs(x = NULL, y = NULL) +
  theme_bw(base_size = 6, base_family = "sans") +
  theme(panel.grid = element_blank(),
        panel.border = element_rect(color = "black", linewidth = 0.3, fill = NA),
        axis.text = element_blank(), axis.ticks = element_blank(),
        legend.position = "none", plot.margin = margin(0, 1, 25, 1))

fig <- p_top + plot_spacer() + p_main + p_right +
  plot_layout(design = "AB\nCD", widths = c(5, 1.15), heights = c(1, 4.3))
ggsave(file.path(out, "Fig5B_PCA.pdf"), fig, width = 95, height = 88, units = "mm", device = cairo_pdf)
ggsave(file.path(out, "Fig5B_PCA.png"), fig, width = 95, height = 88, units = "mm", dpi = 400)
cat("saved\n")