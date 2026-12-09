# =============================================================================
# Fig. 6f  Composite functional potential of N-cycling pathways
#          (N fixation / nitrification / denitrification) across four niches
#
#   1. log10(x + 1) each gene
#   2. z-score each gene WITHIN each niche (15 samples = 3 treatments x 5 reps)
#      -> genes with different abundance and dynamic range weigh equally and the
#         large between-niche baseline does not drive the contrast
#   3. pathway composite = mean z across its genes
#   4. contrast vs CK = mean(PM or NPK) - mean(CK), in SD units
#      95% CI: bootstrap (2000 resamples within treatment)
#      P: Welch t-test, BH-adjusted across the 24 contrasts
#
# Genes   fixation        nifH
#         nitrification   amoA-AOA (AOA), amoA-AOB (AOB), comammoxA, nxrA
#         denitrification napA, nirS, nirK, qnorB, nosZ
#         hzsB (anammox) excluded: separate pathway
#         qnorB is below detection in all nodule samples -> omitted in NE
# =============================================================================

suppressPackageStartupMessages({
  library(ggplot2); library(dplyr); library(tidyr)
})

set.seed(2026)
dir <- "E:/Github/Soil-legacy-effect-figures/Fig6_FigS11/Fig6F_composite"
raw <- read.csv("E:/Github/Soil-legacy-effect-figures/RawData/GeneAbundance/N genes.csv",
                check.names = FALSE, stringsAsFactors = FALSE)

genes <- list(
  "N fixation"      = c("nifH"),
  "Nitrification"   = c("AOA", "AOB", "comammoxA", "nxrA"),
  "Denitrification" = c("napA", "nirS", "nirK", "qnorB", "nosZ")
)

niche_map <- c("Root zone" = "RZS", "Rhizosphere" = "RS", "Root" = "RE", "Nodules" = "NE")
trt_map   <- c("CK" = "CK", "M" = "PM", "NPK" = "NPK")

d <- raw %>%
  filter(grepl("^(CK|M|NPK)\\.", group)) %>%
  mutate(treatment = trt_map[sub("\\..*$", "", group)],
         niche     = factor(niche_map[Niches], levels = c("RZS", "RS", "RE", "NE"))) %>%
  filter(!is.na(treatment), !is.na(niche)) %>%
  select(sample, niche, treatment, all_of(unname(unlist(genes))))

stopifnot(nrow(d) == 60)

## 1-2. log transform and within-niche z-score ---------------------------------
zs <- d
for (g in unlist(genes)) {
  zs[[g]] <- NA_real_
  for (n in levels(d$niche)) {
    idx <- which(zs$niche == n)
    x <- log10(d[[g]][idx] + 1)
    s <- sd(x)
    if (is.finite(s) && s > 0) zs[[g]][idx] <- (x - mean(x)) / s
  }
}

## 3. composites ---------------------------------------------------------------
for (f in names(genes)) {
  zs[[f]] <- rowMeans(zs[, genes[[f]], drop = FALSE], na.rm = TRUE)
  zs[[f]][is.nan(zs[[f]])] <- NA
}
comp <- zs %>%
  select(sample, niche, treatment, all_of(names(genes))) %>%
  pivot_longer(all_of(names(genes)), names_to = "pathway", values_to = "z")

## 4. contrasts ----------------------------------------------------------------
boot_delta <- function(x_t, x_c, B = 2000) {
  x_t <- x_t[!is.na(x_t)]; x_c <- x_c[!is.na(x_c)]
  b <- replicate(B, mean(sample(x_t, replace = TRUE)) - mean(sample(x_c, replace = TRUE)))
  unname(quantile(b, c(0.025, 0.975)))
}

con <- comp %>% group_by(pathway, niche) %>%
  group_modify(function(df, key) {
    ck <- df$z[df$treatment == "CK"]
    bind_rows(lapply(c("PM", "NPK"), function(tr) {
      x  <- df$z[df$treatment == tr]
      ci <- boot_delta(x, ck)
      data.frame(contrast = paste0(tr, " \u2212 CK"),
                 delta_z  = mean(x, na.rm = TRUE) - mean(ck, na.rm = TRUE),
                 ci_lo    = ci[1], ci_hi = ci[2],
                 p_value  = tryCatch(t.test(x, ck)$p.value, error = function(e) NA_real_))
    }))
  }) %>% ungroup() %>%
  mutate(p_bh = p.adjust(p_value, method = "BH"),
         pathway  = factor(pathway, levels = names(genes)),
         niche    = factor(niche, levels = c("RZS", "RS", "RE", "NE")),
         contrast = factor(contrast, levels = c("PM \u2212 CK", "NPK \u2212 CK")),
         stars    = cut(p_bh, breaks = c(-Inf, 0.001, 0.01, 0.05, Inf),
                        labels = c("***", "**", "*", ""), right = FALSE))

write.csv(con, file.path(dir, "Fig6f_contrasts.csv"), row.names = FALSE)
write.csv(comp, file.path(dir, "Fig6f_sample_z.csv"), row.names = FALSE)

cat("\nFig. 6f contrasts (delta z vs CK):\n")
print(as.data.frame(con %>%
  select(pathway, niche, contrast, delta_z, ci_lo, ci_hi, p_value, p_bh, stars)) %>%
  mutate(across(where(is.numeric), ~ round(.x, 3))), row.names = FALSE)

## 5. panel figure -------------------------------------------------------------
pal <- c("PM \u2212 CK" = "#3FBDA7", "NPK \u2212 CK" = "#F08080")

p <- ggplot(con, aes(x = niche, y = delta_z, fill = contrast)) +
  geom_hline(yintercept = 0, linewidth = 0.3, colour = "grey20") +
  geom_col(position = position_dodge(width = 0.74), width = 0.68,
           colour = "grey15", linewidth = 0.22) +
  geom_errorbar(aes(ymin = ci_lo, ymax = ci_hi), position = position_dodge(width = 0.74),
                width = 0.16, linewidth = 0.28, colour = "grey15") +
  geom_text(aes(y = ifelse(delta_z >= 0, pmax(ci_hi, delta_z), pmin(ci_lo, delta_z)),
                label = stars, vjust = ifelse(delta_z >= 0, -0.5, 1.4)),
            position = position_dodge(width = 0.74), size = 2.5, colour = "grey10") +
  facet_wrap(~ pathway, nrow = 1) +
  scale_fill_manual(values = pal, name = NULL) +
  scale_y_continuous(expand = expansion(mult = c(0.18, 0.22))) +
  labs(x = NULL, y = expression(Delta ~ "pathway potential vs CK (z)"), tag = "f") +
  theme_bw(base_size = 7, base_family = "sans") +
  theme(
    panel.grid   = element_blank(),
    panel.border = element_rect(colour = "grey15", linewidth = 0.3),
    panel.spacing = unit(2.5, "mm"),
    strip.background = element_rect(fill = "white", colour = "grey15", linewidth = 0.3),
    strip.text   = element_text(face = "bold", size = 7, margin = margin(1.2, 0, 1.2, 0)),
    axis.text    = element_text(colour = "grey10", size = 6.5),
    axis.title.y = element_text(colour = "grey10", size = 7),
    axis.ticks   = element_line(linewidth = 0.25),
    legend.position = "top",
    legend.key.size = unit(0.26, "cm"),
    legend.text  = element_text(size = 6.5),
    legend.margin = margin(0, 0, -1, 0),
    plot.tag     = element_text(face = "bold", size = 10),
    plot.tag.position = c(0.005, 0.985),
    plot.margin  = margin(2, 4, 2, 2)
  )

W <- 174; H <- 62   # mm, full-width strip to sit under panels a-d of Fig. 6
ggsave(file.path(dir, "Fig6F_composite.png"),      p, width = W, height = H, units = "mm", dpi = 600)
ggsave(file.path(dir, "Fig6F_composite.pdf"),      p, width = W, height = H, units = "mm")
ggsave(file.path(dir, "Fig6F_composite.tiff"),     p, width = W, height = H, units = "mm", dpi = 600,
       compression = "lzw")
cat("\nPanel f written (174 x 62 mm).\n")