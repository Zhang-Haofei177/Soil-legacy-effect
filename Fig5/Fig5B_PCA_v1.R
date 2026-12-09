suppressMessages({
  library(readr); library(dplyr); library(ggplot2); library(ggExtra); library(vegan)
})
setwd("E:/Github/Soil-legacy-effect-figures")
out <- "Fig5"
treat_colors <- c("CK" = "#3162A0", "M" = "#3FBDA7", "NPK" = "#F08080")
treatment_levels <- c("CK", "M", "NPK")

ph <- read_csv("RawData/SoybeanProperties.csv", show_col_types = FALSE) %>%
  filter(group %in% treatment_levels) %>%
  mutate(treatment = factor(group, levels = treatment_levels),
         Root_DW = `Root dry weight(g)`, Root_L = `Length(cm)`, Root_V = `RootVolume(cm3)`,
         Root_D = `AvgDiam(mm)`, Plant_N = `Total Nitrogen(mg/g)`,
         Shoot_DW = `Aboveground dry weight(g)`,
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

p_b <- ggplot(scores, aes(PC1, PC2, colour = treatment)) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "grey70", linewidth = 0.2) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "grey70", linewidth = 0.2) +
  stat_ellipse(aes(fill = treatment, colour = treatment), geom = "polygon",
               alpha = 0.15, linewidth = 0.25, level = 0.95) +
  geom_point(aes(fill = treatment), shape = 21, size = 2, color = "black", stroke = 0.3) +
  geom_segment(data = loadings, aes(x = 0, y = 0, xend = ax, yend = ay),
               arrow = arrow(length = unit(1.2, "mm")), color = "grey30", linewidth = 0.3,
               inherit.aes = FALSE) +
  geom_text(data = loadings, aes(x = ax*1.18, y = ay*1.18, label = trait),
            size = 6/.pt, family = "sans", colour = "black", inherit.aes = FALSE) +
  scale_fill_manual(values = treat_colors) + scale_colour_manual(values = treat_colors) +
  labs(x = paste0("PC1 (", round(pca_var[2,"PC1"]*100,1), "%)"),
       y = paste0("PC2 (", round(pca_var[2,"PC2"]*100,1), "%)"),
       title = "Root economics space",
       subtitle = sprintf("PERMANOVA R\u00b2 = %.3f, p = %.3f | PC1: CK > M, NPK (Tukey P < 0.05); PC2: n.s.",
                          round(perm$R2[1],3), round(perm$`Pr(>F)`[1],3))) +
  theme_bw(base_size = 6, base_family = "sans") +
  theme(text = element_text(size = 6, family = "sans", color = "black"),
        axis.text = element_text(size = 6, family = "sans", color = "black"),
        axis.title = element_text(size = 6, family = "sans", color = "black"),
        plot.title = element_text(size = 6, family = "sans", hjust = 0.5),
        plot.subtitle = element_text(size = 5.2, family = "sans", hjust = 0.5),
        legend.position = "none", panel.grid = element_blank(),
        panel.border = element_rect(color = "black", fill = NA, linewidth = 0.3),
        axis.ticks = element_line(color = "black", linewidth = 0.2),
        axis.ticks.length = unit(0.8, "mm"), plot.margin = unit(c(2,2,2,2), "mm"))

p_full <- ggMarginal(p_b, type = "violin", groupColour = TRUE, groupFill = TRUE,
                     size = 1.1, alpha = 0.4, linewidth = 0.25)
ggsave(file.path(out, "Fig5B_PCA.pdf"), p_full, width = 95, height = 95, units = "mm", device = cairo_pdf)
ggsave(file.path(out, "Fig5B_PCA.png"), p_full, width = 95, height = 95, units = "mm", dpi = 400)
cat("panel b saved\n")