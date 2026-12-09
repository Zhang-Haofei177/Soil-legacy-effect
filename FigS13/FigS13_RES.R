suppressMessages({
  library(readr); library(dplyr); library(ggplot2); library(patchwork); library(vegan)
})
setwd("E:/Github/Soil-legacy-effect-figures")
out <- "FigS13"
treat_colors <- c("CK" = "#3162A0", "M" = "#3FBDA7", "NPK" = "#F08080")
tl <- c("CK", "M", "NPK")

ph <- read_csv("RawData/SoybeanProperties.csv", show_col_types = FALSE) %>%
  filter(group %in% tl) %>%
  mutate(treatment = factor(group, levels = tl),
         Shoot_DW = `Aboveground dry weight(g)`, Root_DW = `Root dry weight(g)`,
         Root_L = `Length(cm)`, Root_V = `RootVolume(cm3)`, Root_D = `AvgDiam(mm)`,
         Plant_N = `Total Nitrogen(mg/g)`, Nodule_FW = `Fresh weight of nodules(g)`,
         SRL = (Root_L/100)/Root_DW, RTD = Root_DW/Root_V, RD = Root_D, RN = Plant_N,
         RS = Root_DW/Shoot_DW, Nod_root = Nodule_FW/Root_DW,
         Nod_inv = Nodule_FW/(Shoot_DW + Root_DW))

make_panel <- function(traits, tag) {
  X <- ph %>% mutate(across(all_of(traits), ~log10(.x)))
  pca <- prcomp(X[, traits], center = TRUE, scale. = TRUE)
  vp <- summary(pca)$importance
  sc <- as.data.frame(pca$x[,1:2]) %>% mutate(treatment = ph$treatment)
  ld <- as.data.frame(pca$rotation[,1:2]) %>% tibble::rownames_to_column("trait")
  pm <- adonis2(dist(scale(X[, traits])) ~ ph$treatment, permutations = 999)
  r2 <- sapply(1:2, function(k) summary(lm(sc[[k]] ~ ph$treatment))$r.squared)
  asc <- 0.8*min((max(sc$PC1)-min(sc$PC1))/max(abs(ld$PC1)),
                 (max(sc$PC2)-min(sc$PC2))/max(abs(ld$PC2)))
  ld <- ld %>% mutate(ax = PC1*asc, ay = PC2*asc)
  sub <- sprintf("PERMANOVA R\u00b2 = %.3f; PC1 R\u00b2 = %.2f; PC2 R\u00b2 = %.2f",
                 pm$R2[1], r2[1], r2[2])
  ggplot(sc, aes(PC1, PC2, colour = treatment)) +
    geom_hline(yintercept = 0, linetype = "dashed", color = "grey78", linewidth = 0.2) +
    geom_vline(xintercept = 0, linetype = "dashed", color = "grey78", linewidth = 0.2) +
    stat_ellipse(aes(fill = treatment), geom = "polygon", alpha = 0.15, linewidth = 0.25, level = 0.95) +
    geom_point(aes(fill = treatment), shape = 21, size = 1.8, color = "black", stroke = 0.3) +
    geom_segment(data = ld, aes(x = 0, y = 0, xend = ax, yend = ay),
                 arrow = arrow(length = unit(1.1, "mm")), color = "grey30", linewidth = 0.3,
                 inherit.aes = FALSE) +
    geom_text(data = ld, aes(x = ax*1.22, y = ay*1.22, label = trait), size = 6/.pt,
              family = "sans", colour = "black", inherit.aes = FALSE) +
    scale_fill_manual(values = treat_colors) + scale_colour_manual(values = treat_colors) +
    scale_x_continuous(expand = expansion(mult = 0.07)) +
    scale_y_continuous(expand = expansion(mult = 0.07)) +
    labs(x = paste0("PC1 (", round(vp[2,"PC1"]*100,1), "%)"),
         y = paste0("PC2 (", round(vp[2,"PC2"]*100,1), "%)"),
         subtitle = sub, tag = tag) +
    theme_bw(base_size = 6, base_family = "sans") +
    theme(text = element_text(size = 6, family = "sans", color = "black"),
          axis.text = element_text(size = 6, color = "black"),
          axis.title = element_text(size = 6, color = "black"),
          plot.subtitle = element_text(size = 6, family = "sans", hjust = 0, lineheight = 1.05),
          plot.tag = element_text(size = 6, face = "bold"),
          legend.position = "none", panel.grid = element_blank(),
          panel.border = element_rect(color = "black", fill = NA, linewidth = 0.3),
          axis.ticks = element_line(color = "black", linewidth = 0.2),
          axis.ticks.length = unit(0.7, "mm"),
          plot.margin = margin(3,4,3,10))
}

p1 <- make_panel(c("SRL","RTD","RD","RN","RS"), "a")
p2 <- make_panel(c("SRL","RTD","RN","RS","Nod_root"), "b")
p3 <- make_panel(c("SRL","RTD","RN","RS","Nod_inv"), "c")

fig <- p1 | p2 | p3
ggsave(file.path(out, "FigS13_RES.pdf"), fig, width = 150, height = 55, units = "mm", device = cairo_pdf)
ggsave(file.path(out, "FigS13_RES.png"), fig, width = 150, height = 55, units = "mm", dpi = 500)
cat("saved\n")