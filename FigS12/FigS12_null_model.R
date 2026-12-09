out <- "FigS12"
b <- readRDS(file.path(out, "baseline_pca.rds")); X <- b$X; PC <- b$pca$x[, 1:2]
d <- read.csv("E:/Github/Soil-legacy-effect-figures/RawData/SoybeanProperties.csv",
              check.names = FALSE, stringsAsFactors = FALSE)
d <- d[d$group %in% c("CK", "M", "NPK"), ]
L <- d[["Length(cm)"]]; N <- d[["Number of nodules"]]

set.seed(20261105)
obs  <- cor(N / L, PC[, 2])
null <- replicate(9999, cor(sample(N) / L, PC[, 2]))
p    <- (sum(abs(null) >= abs(obs)) + 1) / 10000

cat("observed:", round(obs, 3),
    "| null mean:", round(mean(null), 3),
    "| 95%:", round(quantile(null, .025), 3), round(quantile(null, .975), 3),
    "| P:", round(p, 4), "\n")

saveRDS(list(obs = obs, null = null, p = p),
        file.path(out, "null_model.rds"))

## ---------------- plotting ----------------
library(ggplot2)

df       <- data.frame(null = null)
h        <- hist(null, breaks = 40, plot = FALSE)
ymax     <- max(h$counts)
m_null   <- mean(null)

p_plot <- ggplot(df, aes(x = null)) +
  geom_histogram(breaks = h$breaks,
                 fill = "grey85", colour = "white", linewidth = 0.15) +
  geom_vline(xintercept = obs,   colour = "grey15", linewidth = 0.50, linetype = "solid") +
  geom_vline(xintercept = m_null, colour = "grey45", linewidth = 0.40, linetype = "dashed") +
  annotate("text",
           x = obs - 0.015, y = ymax * 0.55,
           label = sprintf("observed\nr = %.2f", obs),
           hjust = 1, vjust = 0.5, size = 6 / .pt, family = "sans") +
  annotate("text",
           x = m_null, y = ymax * 0.62,
           label = sprintf("null mean\nr = %.2f", m_null),
           hjust = 0, vjust = 0.5, size = 6 / .pt, family = "sans") +
  labs(x = "Correlation coefficient, r",
       y = "Frequency of randomized datasets",
       title = sprintf("P = %.2f", p)) +
  theme_bw(base_size = 6, base_family = "sans") +
  theme(
    panel.grid        = element_blank(),
    panel.border      = element_rect(colour = "black", linewidth = 0.3),
    axis.ticks        = element_line(linewidth = 0.3),
    axis.ticks.length = unit(1.5, "pt"),
    axis.text         = element_text(size = 6, colour = "black"),
    axis.title        = element_text(size = 6),
    plot.title        = element_text(size = 6, hjust = 0.5,
                                     margin = margin(b = 1.5, unit = "pt")),
    plot.title.position = "panel",
    plot.margin       = margin(3, 3, 2, 2, unit = "pt"),
    legend.position   = "none"
  )
p_plot
ggsave(file.path(out, "FigS12_null.pdf"), p_plot,
       width = 3.2, height = 2.3, device = cairo_pdf)
ggsave(file.path(out, "FigS12_null.png"), p_plot,
       width = 3.2, height = 2.3, dpi = 400)
cat("done\n")
