suppressMessages({
  library(readr); library(dplyr); library(tidyr); library(ggplot2)
  library(ggiraphExtra); library(patchwork); library(vegan)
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
         Plant_N = `Total Nitrogen(mg/g)`, Nodule_num = `Number of nodules`,
         Nodule_FW = `Fresh weight of nodules(g)`,
         SRL = (Root_L/100)/Root_DW, RTD = Root_DW/Root_V, RD = Root_D, RN = Plant_N,
         RS = Root_DW/Shoot_DW, Nodule_to_root = Nodule_FW/Root_DW,
         Nodule_single_mg = Nodule_FW*1000/Nodule_num,
         Nodule_per_length = Nodule_num/Root_L,
         Nodule_invest = Nodule_FW/(Shoot_DW + Root_DW),
         rep = as.integer(sub(".*_", "", sample)))

## (a) radar
radar_metrics <- c("RD","RTD","RS","SRL","RN","Nodule_to_root","Nodule_single_mg","Nodule_per_length")
radar_labels <- c(RD = "RD (mm)", RTD = "RTD (g/cm\u00b3)", RS = "R:S", SRL = "SRL (m/g)",
                  RN = "Root N", Nodule_to_root = "Nod:R", Nodule_single_mg = "Nod wt",
                  Nodule_per_length = "Nod dens")
radar_mean <- ph %>% group_by(treatment) %>%
  summarise(across(all_of(radar_metrics), ~ mean(.x, na.rm = TRUE)), .groups = "drop")
sig_p <- sapply(radar_metrics, function(v) {
  sub <- ph[, c("treatment", v)]; colnames(sub)[2] <- "Value"
  norm_p <- tryCatch(min(tapply(sub$Value, sub$treatment, function(x) shapiro.test(x)$p.value)),
                     error = function(e) NA)
  if (!is.na(norm_p) && norm_p > 0.05) summary(aov(Value ~ treatment, data = sub))[[1]]$`Pr(>F)`[1]
  else kruskal.test(Value ~ treatment, data = sub)$p.value
})
sig_p_adj <- p.adjust(sig_p, method = "BH")
scaled <- as.data.frame(apply(as.matrix(radar_mean[, radar_metrics]), 2,
                              function(x) x/max(x, na.rm = TRUE)))
scaled$treatment <- radar_mean$treatment
star <- ifelse(sig_p_adj < 0.001, "***", ifelse(sig_p_adj < 0.01, "**",
               ifelse(sig_p_adj < 0.05, "*", "")))
colnames(scaled)[seq_along(radar_metrics)] <- paste0(unname(radar_labels[radar_metrics]), " ", star)

p_a <- ggRadar(scaled, aes(color = treatment, fill = treatment), rescale = FALSE,
               legend.position = "right", size = 0.1, alpha = 0.3) +
  scale_fill_manual(values = treat_colors, breaks = treatment_levels) +
  scale_color_manual(values = treat_colors, breaks = treatment_levels) +
  scale_y_continuous(limits = c(0,1), breaks = c(0.25,0.5,0.75,1), expand = c(0,0)) +
  labs(title = "RES + nodulation traits", tag = "a") +
  theme_bw(base_size = 6, base_family = "sans") +
  theme(panel.background = element_blank(),
        panel.border = element_rect(linewidth = 0.1, color = "black", fill = NA),
        panel.grid.major = element_line(linewidth = 0.1, color = "grey75"),
        panel.grid.minor = element_blank(),
        axis.text = element_text(size = 5.4, family = "sans", color = "grey25"),
        axis.text.y = element_blank(), axis.title = element_blank(), axis.ticks = element_blank(),
        plot.title = element_text(size = 6, family = "sans", hjust = 0.5, margin = margin(b = 2)),
        plot.tag = element_text(size = 8, face = "bold", family = "sans"),
        legend.position = "bottom", legend.title = element_blank(),
        legend.direction = "horizontal",
        legend.text = element_text(size = 6, family = "sans"),
        legend.key.size = unit(7, "pt"), text = element_text(size = 6, family = "sans"),
        plot.margin = margin(2, 10, 2, 18))

## (c) treatment R2
res_traits <- c("SRL","RTD","RD","RN","RS")
res_log <- ph %>% mutate(across(all_of(res_traits), ~log10(.x)))
pca <- prcomp(res_log[, res_traits], center = TRUE, scale. = TRUE)
scores <- as.data.frame(pca$x[, 1:2]) %>% mutate(treatment = ph$treatment)
cand <- tibble(
  axis = c("PC1 (conservation)", "PC2 (collaboration)", "Nodule:root mass ratio (g/g)",
           "Nodule fresh weight (g)", "Nodule investment (nodule/plant mass)", "Nodule number"),
  value = list(scores$PC1, scores$PC2, log10(ph$Nodule_to_root), log10(ph$Nodule_FW),
               log10(ph$Nodule_invest), log10(ph$Nodule_num))
) %>% mutate(R2 = sapply(value, function(v) summary(lm(v ~ ph$treatment))$r.squared),
             axis = factor(axis, levels = axis[order(R2)]))
pc2_r2 <- cand$R2[cand$axis == "PC2 (collaboration)"]
fills <- c("PC1 (conservation)" = "#E7B46B", "PC2 (collaboration)" = "#8EC5DA",
           "Nodule:root mass ratio (g/g)" = "#1F5C46", "Nodule fresh weight (g)" = "#3F8E6B",
           "Nodule investment (nodule/plant mass)" = "#77BFA0", "Nodule number" = "#C2E0D0")
p_c <- ggplot(cand, aes(R2, axis, fill = axis)) +
  geom_col(width = 0.62, colour = NA) +
  geom_vline(xintercept = pc2_r2, linetype = "dashed", color = "grey35", linewidth = 0.25) +
  geom_text(aes(label = sprintf("%.2f", R2)), hjust = -0.18, size = 6/.pt, family = "sans") +
  scale_fill_manual(values = fills) +
  scale_x_continuous(limits = c(0, 1.0), breaks = seq(0, 1, 0.2), expand = c(0,0)) +
  labs(x = expression("Treatment "*R^2*" (one-way ANOVA)"), y = NULL, tag = "c") +
  theme_bw(base_size = 6, base_family = "sans") +
  theme(text = element_text(size = 6, family = "sans", color = "black"),
        axis.text = element_text(size = 6, family = "sans", color = "black"),
        axis.title = element_text(size = 6, family = "sans", color = "black"),
        plot.tag = element_text(size = 8, face = "bold", family = "sans"),
        legend.position = "none", panel.grid = element_blank(),
        panel.border = element_rect(color = "black", fill = NA, linewidth = 0.3),
        axis.ticks = element_line(color = "black", linewidth = 0.2),
        axis.ticks.length = unit(0.8, "mm"), plot.margin = unit(c(2,2,2,2), "mm"))

## (d) quantity vs quality
gene <- read_csv("RawData/GeneAbundance/N genes.csv", show_col_types = FALSE) %>%
  filter(Niches == "Nodules", sub("\\..*","",group) %in% treatment_levels) %>%
  mutate(treatment = factor(sub("\\..*","",group), levels = treatment_levels),
         rep = as.integer(sub(".*\\.","",sample)), per16S = nifH/rRNA)
dd <- ph %>% select(treatment, rep, Nodule_invest) %>%
  inner_join(gene %>% select(treatment, rep, per16S), by = c("treatment","rep")) %>%
  mutate(x = log10(Nodule_invest), y = log10(per16S))
rr <- cor(dd$x, dd$y); pp <- cor.test(dd$x, dd$y)$p.value

p_d <- ggplot(dd, aes(x, y)) +
  geom_point(aes(color = treatment), size = 1.5, alpha = 0.9) +
  geom_smooth(aes(group = 1), method = "lm", formula = y ~ x, se = TRUE, color = "black",
              fill = "grey70", linewidth = 0.4, alpha = 0.3) +
  annotate("text", x = -Inf, y = Inf, hjust = -0.08, vjust = 1.6,
           label = sprintf("r = %.2f, P = %.3f", rr, pp), size = 6/.pt, family = "sans") +
  scale_color_manual(values = treat_colors) +
  labs(x = expression(log[10]*"(nodule mass / plant mass)"),
       y = expression(log[10]*"(nifH / 16S)"), tag = "d") +
  theme_bw(base_size = 6) +
  theme(panel.grid = element_blank(),
        panel.border = element_rect(color = "black", linewidth = 0.3, fill = NA),
        axis.text = element_text(size = 6, color = "black"),
        axis.ticks = element_line(color = "black", linewidth = 0.3),
        plot.tag = element_text(size = 8, face = "bold"),
        legend.position = "right", legend.title = element_blank(),
        legend.text = element_text(size = 6), legend.key.size = unit(3, "mm"),
        plot.margin = margin(5,5,5,5))

fig <- (p_a | p_c) / p_d + plot_layout(heights = c(1, 0.62), widths = c(1.3, 1))
ggsave(file.path(out, "Fig5AC_main_R2.pdf"), fig, width = 170, height = 140, units = "mm", device = cairo_pdf)
ggsave(file.path(out, "Fig5AC_main_R2.png"), fig, width = 170, height = 140, units = "mm", dpi = 400)
cat("main saved\n")