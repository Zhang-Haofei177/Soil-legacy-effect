suppressMessages({library(readr); library(dplyr); library(tidyr); library(ggplot2); library(patchwork)})
setwd("E:/Github/Soil-legacy-effect-figures")
out <- "FigS14"

## ---- soil ----
soil <- read_csv("Fig5_TableS7_TableS8_TableS9_FigS10_FigS14/Tables/RES_soil_correlations_BH.csv", show_col_types = FALSE) %>%
  mutate(r = as.numeric(r), sig = ifelse(is.na(sig), "", sig),
         Row_label = factor(Row_label, levels = c("PC1 (Conservation)", "PC2 (Collaboration)")))
p_a <- ggplot(soil, aes(Col_label, Row_label, fill = r)) +
  geom_tile(colour = "white", linewidth = 0.3) +
  geom_text(aes(label = sig), size = 5/.pt, vjust = 0.75) +
  scale_fill_gradient2(low = "#3162A0", mid = "white", high = "#C0392B", midpoint = 0, limits = c(-1,1)) +
  labs(x = NULL, y = NULL, fill = "r", tag = "a") +
  theme_bw(base_size = 6, base_family = "sans") +
  theme(axis.text.x = element_text(size = 5, angle = 45, hjust = 1, vjust = 1, color = "black"),
        axis.text.y = element_text(size = 5.5, color = "black"),
        panel.grid = element_blank(), legend.position = "right",
        legend.key.size = unit(2.5, "mm"), legend.title = element_text(size = 5.5),
        legend.text = element_text(size = 5), plot.tag = element_text(size = 8, face = "bold"),
        plot.margin = margin(2,2,2,2))

## ---- helper for niche tables ----
mk <- function(file, tag, ncol_vars) {
  d <- read_csv(file, show_col_types = FALSE) %>%
    mutate(across(c(PC1_r, PC2_r), as.numeric),
           PC1_sig = ifelse(is.na(PC1_sig), "", PC1_sig),
           PC2_sig = ifelse(is.na(PC2_sig), "", PC2_sig))
  long <- bind_rows(
    d %>% transmute(Niche, Label, axis = "PC1", r = PC1_r, sig = PC1_sig),
    d %>% transmute(Niche, Label, axis = "PC2", r = PC2_r, sig = PC2_sig))
  long$Niche <- factor(long$Niche, levels = c("Rootzone", "Rhizosphere", "Root", "Nodule"))
  ggplot(long, aes(Label, Niche, fill = r)) +
    geom_tile(colour = "white", linewidth = 0.3) +
    geom_text(aes(label = sig), size = 4.6/.pt, vjust = 0.75) +
    facet_wrap(~ axis, ncol = 1) +
    scale_fill_gradient2(low = "#3162A0", mid = "white", high = "#C0392B", midpoint = 0, limits = c(-1,1)) +
    labs(x = NULL, y = NULL, tag = tag) +
    theme_bw(base_size = 6, base_family = "sans") +
    theme(axis.text.x = element_text(size = 4.6, angle = 45, hjust = 1, vjust = 1, color = "black"),
          axis.text.y = element_text(size = 5, color = "black"),
          strip.background = element_rect(fill = "grey95", colour = "black", linewidth = 0.2),
          strip.text = element_text(size = 5.5),
          panel.grid = element_blank(), legend.position = "none",
          plot.tag = element_text(size = 8, face = "bold"), plot.margin = margin(2,2,2,2))
}
p_b <- mk("Fig5_TableS7_TableS8_TableS9_FigS10_FigS14/FigS14_support/FigS14_heatmap_microbes.csv", "b")
p_c <- mk("Fig5_TableS7_TableS8_TableS9_FigS10_FigS14/FigS14_support/FigS14_heatmap_network.csv", "c")

fig <- p_a / p_b / p_c + plot_layout(heights = c(1, 2.2, 1.6))
ggsave(file.path(out, "FigS14_correlates.pdf"), fig, width = 80, height = 125, units = "mm", device = cairo_pdf)
ggsave(file.path(out, "FigS14_correlates.png"), fig, width = 80, height = 125, units = "mm", dpi = 400)
cat("saved S14\n")
