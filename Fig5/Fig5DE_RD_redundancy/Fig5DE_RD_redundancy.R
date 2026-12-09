# ------------------------------------------------------------------------------
# Fig5DE_RD_redundancy.R
# Purpose :  (i) visualize that root diameter (RD) is already encoded in SRL and
#                RTD (log-log regression, R2 ~ 0.99);
#            (ii) compare the RES PCA space (a) as originally defined,
#                (b) after removing RD, and (c) after replacing RD with a
#                measured nodulation trait (nodule:root mass ratio).
# Input   :  RawData/SoybeanProperties.csv
# Output  :  Fig6_FigS11/Fig5DE_RD_redundancy/
#              Fig5DE_regression.png / .pdf
#              Fig5DE_RES_PCA.png / .pdf
#              Fig5DE_RD_redundancy_stats.csv
# Run     :  Rscript Fig5DE_RD_redundancy.R   (from the repository root,
#            i.e. "E:/Github/Soil-legacy-effect-figures")
# ------------------------------------------------------------------------------
suppressMessages({
  library(readr); library(dplyr); library(ggplot2); library(patchwork)
  library(vegan); library(tibble); library(ggrepel)
})

setwd("E:/Github/Soil-legacy-effect-figures")
out <- "Fig5/Fig5DE_RD_redundancy"
dir.create(out, showWarnings = FALSE, recursive = TRUE)

treat_colors <- c("CK" = "#3162A0", "PM" = "#3FBDA7", "NPK" = "#F08080")
tl <- c("CK", "PM", "NPK")

# ---- data -------------------------------------------------------------------
ph <- read_csv("RawData/SoybeanProperties.csv", show_col_types = FALSE) %>%
  filter(group %in% c("CK", "M", "NPK")) %>%
  mutate(treatment = factor(if_else(group == "M", "PM", group), levels = tl),
         Shoot_DW = `Aboveground dry weight(g)`,
         Root_DW  = `Root dry weight(g)`,
         Root_L   = `Length(cm)`,
         Root_V   = `RootVolume(cm3)`,
         Root_D   = `AvgDiam(mm)`,
         Plant_N  = `Total Nitrogen(mg/g)`,
         Nodule_FW = `Fresh weight of nodules(g)`,
         SRL = (Root_L / 100) / Root_DW,
         RTD = Root_DW / Root_V,
         RD  = Root_D,
         RN  = Plant_N,
         RS  = Root_DW / Shoot_DW,
         Nod_root = Nodule_FW / Root_DW,
         Nod_inv  = Nodule_FW / (Shoot_DW + Root_DW))

stopifnot(nrow(ph) == 15, !anyNA(ph[, c("SRL","RTD","RD","RN","RS","Nod_root","Nod_inv")]))

# ---- panel A: is RD encoded in SRL and RTD? ---------------------------------
Xrd <- ph %>% transmute(y = log10(RD), x1 = log10(SRL), x2 = log10(RTD))
m   <- lm(y ~ x1 + x2, data = Xrd)
r2  <- summary(m)$r.squared
sd_res <- sd(resid(m)); sd_raw <- sd(Xrd$y)

df_reg <- tibble(obs = Xrd$y, fit = fitted(m), res = resid(m))

theme_pub <- theme_bw(base_size = 6, base_family = "sans") +
  theme(text = element_text(size = 6, family = "sans", colour = "black"),
        axis.text = element_text(size = 5.4, colour = "black"),
        axis.title = element_text(size = 6, colour = "black"),
        plot.tag = element_text(size = 8, face = "bold"),
        panel.grid = element_blank(),
        panel.border = element_rect(colour = "black", fill = NA, linewidth = 0.3),
        axis.ticks = element_line(colour = "black", linewidth = 0.2),
        axis.ticks.length = unit(0.7, "mm"),
        plot.margin = margin(3, 4, 3, 6))

p_reg <- ggplot(df_reg, aes(fit, obs)) +
  geom_abline(slope = 1, intercept = 0, linetype = 2, linewidth = 0.3, colour = "grey45") +
  geom_point(shape = 21, size = 2.2, fill = "#3FBDA7", colour = "black", stroke = 0.35) +
  annotate("text", x = min(df_reg$fit), y = max(df_reg$obs), hjust = 0, vjust = 1,
           label = sprintf("R\u00b2 = %.3f\nresidual SD = %.3f (raw SD = %.3f)", r2, sd_res, sd_raw),
           size = 6.2 / .pt, lineheight = 1.1) +
  labs(x = expression("Predicted log"[10]*" root diameter (mm; from SRL + RTD)"),
       y = expression("Observed log"[10]*" root diameter (mm)"),
       tag = "a") +
  theme_pub

p_res <- ggplot(df_reg, aes(fit, res)) +
  geom_hline(yintercept = 0, linetype = 2, linewidth = 0.3, colour = "grey45") +
  geom_point(shape = 21, size = 2.2, fill = "#3FBDA7", colour = "black", stroke = 0.35) +
  labs(x = expression("Fitted log"[10]*" root diameter"),
       y = "Residual", tag = "b") +
  theme_pub

fig_reg <- p_reg | p_res
ggsave(file.path(out, "Fig5DE_regression.pdf"), fig_reg, width = 140, height = 58,
       units = "mm", device = cairo_pdf)
ggsave(file.path(out, "Fig5DE_regression.png"), fig_reg, width = 140, height = 58,
       units = "mm", dpi = 500)

# ---- panels B: PCA with / without RD, and with a nodulation trait -----------
make_space <- function(traits) {
  X <- ph %>% mutate(across(all_of(traits), ~log10(.x)))
  pca <- prcomp(X[, traits], center = TRUE, scale. = TRUE)
  vp  <- summary(pca)$importance
  sc  <- as.data.frame(pca$x[, 1:2]); names(sc) <- c("PC1", "PC2")
  sc$treatment <- ph$treatment
  ld  <- as.data.frame(pca$rotation[, 1:2]) %>%
    tibble::rownames_to_column("trait")
  pm  <- adonis2(dist(scale(X[, traits])) ~ ph$treatment, permutations = 999)
  r2  <- sapply(1:2, function(k) summary(lm(sc[[k]] ~ ph$treatment))$r.squared)
  list(traits = traits, sc = sc, ld = ld, vp = vp, perm = pm$R2[1],
       r2 = r2, p_perm = pm$`Pr(>F)`[1])
}

sp_a <- make_space(c("SRL", "RTD", "RD", "RN", "RS"))            # original
sp_b <- make_space(c("SRL", "RTD", "RN", "RS"))                  # RD removed
sp_c <- make_space(c("SRL", "RTD", "RN", "RS", "Nod_root"))      # RD -> nodule:root
sp_d <- make_space(c("SRL", "RTD", "RN", "RS", "Nod_inv"))       # RD -> nodule investment

# align axis signs to the original space so that panels are comparable
align <- function(ref, sp) {
  for (k in c("PC1", "PC2")) {
    cc <- cor(ref$sc[[k]], sp$sc[[k]])
    if (cc < 0) {
      sp$sc[[k]] <- -sp$sc[[k]]
      sp$ld[[k]] <- -sp$ld[[k]]
    }
  }
  sp
}
sp_b <- align(sp_a, sp_b); sp_c <- align(sp_a, sp_c); sp_d <- align(sp_a, sp_d)

pro <- function(ref, alt) {
  A <- as.matrix(ref$sc[, c("PC1", "PC2")])
  B <- as.matrix(alt$sc[, c("PC1", "PC2")])
  pt <- protest(A, B, permutations = 999)
  c(r = as.numeric(pt$t0[1]), p = as.numeric(pt$signif),
    pc1 = cor(A[, 1], B[, 1]), pc2 = cor(A[, 2], B[, 2]))
}
pr_b <- pro(sp_a, sp_b); pr_c <- pro(sp_a, sp_c); pr_d <- pro(sp_a, sp_d)

panel <- function(sp, tag, title, procrustes = NULL) {
  sc <- sp$sc; ld <- sp$ld; vp <- sp$vp
  asc <- 0.8 * min((max(sc$PC1) - min(sc$PC1)) / max(abs(ld$PC1)),
                   (max(sc$PC2) - min(sc$PC2)) / max(abs(ld$PC2)))
  ld <- ld %>% mutate(ax = PC1 * asc, ay = PC2 * asc)
  sub <- sprintf("PERMANOVA R\u00b2 = %.3f; PC1 R\u00b2 = %.2f; PC2 R\u00b2 = %.2f",
                 sp$perm, sp$r2[1], sp$r2[2])
  if (!is.null(procrustes))
    sub <- paste0(sub, "\nPC1 vs (a): r = ", sprintf("%.3f", procrustes["pc1"]),
                  "; Procrustes r = ", sprintf("%.3f", procrustes["r"]),
                  ", P = ", sprintf("%.3f", procrustes["p"]))
  ggplot(sc, aes(PC1, PC2, colour = treatment)) +
    geom_hline(yintercept = 0, linetype = "dashed", colour = "grey78", linewidth = 0.2) +
    geom_vline(xintercept = 0, linetype = "dashed", colour = "grey78", linewidth = 0.2) +
    stat_ellipse(aes(fill = treatment), geom = "polygon", alpha = 0.15, linewidth = 0.25, level = 0.95) +
    geom_point(aes(fill = treatment), shape = 21, size = 1.8, colour = "black", stroke = 0.3) +
    geom_segment(data = ld, aes(x = 0, y = 0, xend = ax, yend = ay),
                 arrow = arrow(length = unit(1.1, "mm")), colour = "grey30",
                 linewidth = 0.3, inherit.aes = FALSE) +
    geom_text_repel(data = ld, aes(x = ax, y = ay, label = trait),
                    size = 5.4 / .pt, family = "sans", colour = "black",
                    min.segment.length = 0, segment.size = 0.15,
                    box.padding = 0.18, point.padding = 0.12, max.overlaps = Inf,
                    seed = 1, inherit.aes = FALSE) +
    scale_fill_manual(values = treat_colors, name = "Treatment") +
    scale_colour_manual(values = treat_colors, name = "Treatment") +
    scale_x_continuous(expand = expansion(mult = 0.09)) +
    scale_y_continuous(expand = expansion(mult = 0.12)) +
    labs(x = paste0("PC1 (", round(vp[2, "PC1"] * 100, 1), "%)"),
         y = paste0("PC2 (", round(vp[2, "PC2"] * 100, 1), "%)"),
         title = title, subtitle = sub, tag = tag) +
    theme_pub +
    theme(plot.title = element_text(size = 5.8, face = "bold", hjust = 0),
          plot.subtitle = element_text(size = 4.6, family = "sans", hjust = 0, lineheight = 1.05),
          legend.position = "bottom",
          legend.title = element_text(size = 5.2),
          legend.text = element_text(size = 5),
          legend.key.size = unit(2.2, "mm"),
          legend.margin = margin(0, 0, 0, 0),
          plot.margin = margin(3, 4, 3, 10))
}

pa <- panel(sp_a, "a", "Original RES (5 traits)")
pb <- panel(sp_b, "b", "Root diameter removed (4 traits)", pr_b)
pc <- panel(sp_c, "c", "Root diameter \u2192 nodule:root mass ratio", pr_c)

fig_pca <- (pa | pb | pc) + plot_layout(guides = "collect") &
  theme(legend.position = "bottom")
ggsave(file.path(out, "Fig5DE_RES_PCA.pdf"), fig_pca, width = 175, height = 72,
       units = "mm", device = cairo_pdf)
ggsave(file.path(out, "Fig5DE_RES_PCA.png"), fig_pca, width = 175, height = 72,
       units = "mm", dpi = 500)

# ---- stats table ------------------------------------------------------------
stats <- tibble(
  panel = c("a_original", "b_no_RD", "c_RD_to_nod_root", "d_RD_to_nod_inv"),
  traits = c(paste(sp_a$traits, collapse = "+"), paste(sp_b$traits, collapse = "+"),
             paste(sp_c$traits, collapse = "+"), paste(sp_d$traits, collapse = "+")),
  PC1_var_pct = c(sp_a$vp[2, 1], sp_b$vp[2, 1], sp_c$vp[2, 1], sp_d$vp[2, 1]) * 100,
  PC2_var_pct = c(sp_a$vp[2, 2], sp_b$vp[2, 2], sp_c$vp[2, 2], sp_d$vp[2, 2]) * 100,
  PERMANOVA_R2 = c(sp_a$perm, sp_b$perm, sp_c$perm, sp_d$perm),
  PERMANOVA_P  = c(sp_a$p_perm, sp_b$p_perm, sp_c$p_perm, sp_d$p_perm),
  PC1_treat_R2 = c(sp_a$r2[1], sp_b$r2[1], sp_c$r2[1], sp_d$r2[1]),
  PC2_treat_R2 = c(sp_a$r2[2], sp_b$r2[2], sp_c$r2[2], sp_d$r2[2]),
  Procrustes_r = c(NA, pr_b["r"], pr_c["r"], pr_d["r"]),
  Procrustes_P = c(NA, pr_b["p"], pr_c["p"], pr_d["p"]),
  cor_PC1_vs_a = c(1, pr_b["pc1"], pr_c["pc1"], pr_d["pc1"]),
  cor_PC2_vs_a = c(1, pr_b["pc2"], pr_c["pc2"], pr_d["pc2"])
)
write.csv(stats, file.path(out, "Fig5DE_RD_redundancy_stats.csv"), row.names = FALSE)

cat("RD ~ SRL + RTD : R2 =", round(r2, 4), "| residual SD =", round(sd_res, 4),
    "| raw SD =", round(sd_raw, 4), "\n")
print(as.data.frame(stats))
