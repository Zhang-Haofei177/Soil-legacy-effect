# =============================================================================
# Neutral Community Model (NCM) for Rhizobia under CK/M/NPK treatments
# Adapted from original N0/N2/N4/N6 script.
# Now analyze by Niche (pooling treatments) and by Treatment (pooling niches)
# Excluding Original soil (ori) to match Mantel analysis.
# All plots: sans font, 6pt text, line width = 0.5pt.
# =============================================================================

rm(list = ls())

library(Hmisc)
library(minpack.lm)
library(stats4)
library(grid)
library(ggplot2)
library(gridExtra)

# Set working directory and paths
setwd("E:/Github/Soil-legacy-effect-figures/")
data_dir <- "RawData/ASV_tables/"
results_dir <- "FigS7_FigS8/"
if (!dir.exists(results_dir)) dir.create(results_dir, recursive = TRUE)

# -----------------------------------------------------------------------------
# Load and prepare data (Rhizobia ASV table, rarefied)
# -----------------------------------------------------------------------------
spp <- read.csv(file.path(data_dir, "Rhizobia_ASV.csv"),
                header = TRUE, stringsAsFactors = FALSE, row.names = 1)

# Select only CK, M, NPK samples (based on column names)
spp <- spp[, grepl("CK|M|NPK", colnames(spp))]

# Define niche subsets (same naming as original: O, Z, RH, RT, N.)
ori <- spp[, grepl("\\.O\\.", colnames(spp))]   # original soil (excluded later)
rz  <- spp[, grepl("\\.Z\\.", colnames(spp))]   # root-zone
rh  <- spp[, grepl("\\.RH\\.", colnames(spp))]  # rhizosphere
rt  <- spp[, grepl("\\.RT\\.", colnames(spp))]  # root interior
nod <- spp[, grepl("\\.N\\.", colnames(spp))]   # nodule (may be N.1, N.2, etc.)

# Define the four niches used for analysis (exclude ori)
niche_list <- list(rz = rz, rh = rh, rt = rt, nod = nod)
niche_names <- c("rz", "rh", "rt", "nod")

# Define treatment subsets (pooling all niches)
CK  <- spp[, grepl("CK", colnames(spp))]
M   <- spp[, grepl("M", colnames(spp))]
NPK <- spp[, grepl("NPK", colnames(spp))]
treatment_list <- list(CK = CK, M = M, NPK = NPK)
treatment_names <- c("CK", "M", "NPK")

# -----------------------------------------------------------------------------
# NCM analysis function (modified for plotting parameters)
# -----------------------------------------------------------------------------
run_ncm_analysis <- function(spp_data, group_name, fontsize = 6, lwd = 0.5) {
  # spp_data: columns = samples, rows = ASVs
  spp <- t(spp_data)
  
  # Mean total relative abundance per sample
  N <- mean(apply(spp, 1, sum))
  
  # Mean relative abundance per ASV
  p.m <- apply(spp, 2, mean)
  p.m <- p.m[p.m != 0]
  p <- p.m / N
  
  # Presence/absence
  spp.bi <- 1 * (spp > 0)
  freq <- apply(spp.bi, 2, mean)
  freq <- freq[freq != 0]
  
  # Merge and sort
  C <- merge(p, freq, by = 0)
  C <- C[order(C[, 2]), ]
  C <- as.data.frame(C)
  C.0 <- C[!(apply(C, 1, function(y) any(y == 0))), ]
  
  p <- C.0[, 2]
  freq <- C.0[, 3]
  names(p) <- names(freq) <- C.0[, 1]
  
  d <- 1 / N
  
  # Fit m using NLS
  m.fit <- tryCatch({
    nlsLM(freq ~ pbeta(d, N * m * p, N * m * (1 - p), lower.tail = FALSE),
          start = list(m = 0.1))
  }, error = function(e) {
    message("NLS failed for ", group_name, ": ", e$message)
    return(NULL)
  })
  
  if (is.null(m.fit)) return(NULL)
  
  m_coef <- coef(m.fit)
  m_ci <- confint(m.fit, 'm', level = 0.95)
  Nm <- m_coef * N
  Rsqr <- 1 - (sum((freq - pbeta(d, N * m_coef * p, N * m_coef * (1 - p), lower.tail = FALSE))^2)) /
    (sum((freq - mean(freq))^2))
  
  # Predicted frequencies
  freq.pred <- pbeta(d, N * m_coef * p, N * m_coef * (1 - p), lower.tail = FALSE)
  pred.ci <- binconf(freq.pred * nrow(spp), nrow(spp), alpha = 0.05,
                     method = "wilson", return.df = TRUE)
  
  bacnlsALL <- data.frame(p, freq, freq.pred, Lower = pred.ci[, 2], Upper = pred.ci[, 3])
  
  # Point colors
  inter.col <- rep('black', nrow(bacnlsALL))
  inter.col[bacnlsALL$freq <= bacnlsALL$Lower] <- '#00a4ac'
  inter.col[bacnlsALL$freq >= bacnlsALL$Upper] <- '#e06a5d'
  
  # ---- Start grid drawing ----
  grid.newpage()
  pushViewport(viewport(h = 0.6, w = 0.6))
  pushViewport(dataViewport(xData = range(log10(bacnlsALL$p)),
                            yData = c(0, 1.02),
                            extension = c(0.02, 0)))
  
  # Background rectangle with border (line width = lwd)
  grid.rect(gp = gpar(lwd = lwd, col = "black", fill = "white"))
  
  # Scatter points (cex remains 0.7, not modified)
  grid.points(log10(bacnlsALL$p), bacnlsALL$freq,
              pch = 20, gp = gpar(col = inter.col, cex = 0.15))
  
  # Axes
  grid.yaxis(gp = gpar(fontsize = fontsize, fontfamily = "sans"))
  grid.xaxis(gp = gpar(fontsize = fontsize, fontfamily = "sans"))
  
  # Prediction curve (solid) and confidence intervals (dashed)
  grid.lines(log10(bacnlsALL$p), bacnlsALL$freq.pred,
             gp = gpar(col = '#0a71b4', lwd = lwd, fontfamily = "sans"),
             default = 'native')
  grid.lines(log10(bacnlsALL$p), bacnlsALL$Lower,
             gp = gpar(col = '#0a71b4', lwd = lwd, lty = 2, fontfamily = "sans"),
             default = 'native')
  grid.lines(log10(bacnlsALL$p), bacnlsALL$Upper,
             gp = gpar(col = '#0a71b4', lwd = lwd, lty = 2, fontfamily = "sans"),
             default = 'native')
  
  # Labels
  grid.text(y = unit(0, 'npc') - unit(2.5, 'lines'),
            label = 'Mean Relative Abundance (log10)',
            gp = gpar(fontface = 2, fontsize = fontsize, fontfamily = "sans"))
  grid.text(x = unit(0, 'npc') - unit(3, 'lines'),
            label = 'Frequency of Occurrence',
            gp = gpar(fontface = 2, fontsize = fontsize, fontfamily = "sans"),
            rot = 90)
  
  # Group name and statistics
  stats_text <- paste0(group_name,
                       "\nRsqr = ", round(Rsqr, 3),
                       "\nm = ", round(m_coef, 4),
                       "\nNm = ", round(Nm, 2))
  grid.text(stats_text,
            x = unit(0.8, "npc"), y = unit(0.8, "npc"),
            just = c("centre", "centre"),
            gp = gpar(cex = fontsize/12, fontface = "plain", fontfamily = "sans"))
  
  # Capture plot
  current_plot <- grid.grab()
  
  # Return results and plot
  return(list(plot = current_plot,
              results = data.frame(group = group_name,
                                   m = m_coef,
                                   Nm = Nm,
                                   Rsqr = Rsqr,
                                   m_lower = m_ci[1],
                                   m_upper = m_ci[2])))
}

# -----------------------------------------------------------------------------
# 1. Analysis by Niche (pooling treatments)
# -----------------------------------------------------------------------------
cat("\n===== NCM by Niche (pooling CK+M+NPK) =====\n")
niche_plots <- list()
niche_results <- data.frame()

for (nm in niche_names) {
  cat("\nProcessing niche:", nm, "\n")
  res <- run_ncm_analysis(niche_list[[nm]], nm, fontsize = 6, lwd = 0.5)
  if (!is.null(res)) {
    niche_plots[[nm]] <- res$plot
    niche_results <- rbind(niche_results, res$results)
  } else {
    warning("NCM failed for niche: ", nm)
  }
}

# -----------------------------------------------------------------------------
# 2. Analysis by Treatment (pooling niches)
# -----------------------------------------------------------------------------
cat("\n===== NCM by Treatment (pooling rz+rh+rt+nod) =====\n")
treatment_plots <- list()
treatment_results <- data.frame()

for (trt in treatment_names) {
  cat("\nProcessing treatment:", trt, "\n")
  res <- run_ncm_analysis(treatment_list[[trt]], trt, fontsize = 6, lwd = 0.5)
  if (!is.null(res)) {
    treatment_plots[[trt]] <- res$plot
    treatment_results <- rbind(treatment_results, res$results)
  } else {
    warning("NCM failed for treatment: ", trt)
  }
}

# =============================================================================
# 补充导出：结果表格 + 横向拼图
# =============================================================================

# 1. 导出参数结果（如果尚未保存）
if (exists("niche_results") && nrow(niche_results) > 0) {
  write.csv(niche_results, file.path(results_dir, "FigS8A_NCM_rhizobia_niche_results.csv"), row.names = FALSE)
  cat("Niche results saved.\n")
}
if (exists("treatment_results") && nrow(treatment_results) > 0) {
  write.csv(treatment_results, file.path(results_dir, "FigS7A_NCM_rhizobia_treatment_results.csv"), row.names = FALSE)
  cat("Treatment results saved.\n")
}

# 2. 重新生成横向拼图（按指定顺序）
library(gridExtra)

# Niche 图：按 rz (RZS), rh (RS), rt (RE), nod (NE) 顺序，横向排列
if (length(niche_plots) == 4) {
  niche_order <- c("rz", "rh", "rt", "nod")   # 对应 RZS, RS, RE, NE
  ggsave(file.path(results_dir, "FigS8A_NCM_rhizobia_niche.pdf"),
         arrangeGrob(grobs = niche_plots[niche_order], ncol = 4),
         width = 180, height = 45,units = "mm",dpi = 300)   # 宽高根据实际情况调整
  cat("Niche横向拼图已保存: NCM_Rhizobia_Niche.pdf\n")
}

# Treatment 图：按 CK, M, NPK 顺序，横向排列
if (length(treatment_plots) == 3) {
  treatment_order <- c("CK", "M", "NPK")
  ggsave(file.path(results_dir, "FigS7A_NCM_rhizobia_treatment.pdf"),
         arrangeGrob(grobs = treatment_plots[treatment_order], ncol = 3),
         width = 135, height = 45,units = "mm",dpi = 300)
  cat("Treatment横向拼图已保存: NCM_Rhizobia_Treatment.pdf\n")
}
niche_results
##############AMF的NCM分析#####################
# =============================================================================
# Neutral Community Model (NCM) for AMF under CK/M/NPK treatments
# Adapted from Rhizobia NCM script.
# Analyze by Niche (pooling treatments) and by Treatment (pooling niches)
# Excluding Original soil (ori) to match Mantel analysis.
# All plots: sans font, 6pt text, line width = 0.5pt.
# =============================================================================

rm(list = ls())

library(Hmisc)
library(minpack.lm)
library(stats4)
library(grid)
library(ggplot2)
library(gridExtra)

# Set working directory and paths
setwd("E:/Github/Soil-legacy-effect-figures/")
data_dir <- "RawData/ASV_tables/"
results_dir <- "FigS7_FigS8/"
if (!dir.exists(results_dir)) dir.create(results_dir, recursive = TRUE)

# -----------------------------------------------------------------------------
# Load and prepare data (AMF ASV table)
# -----------------------------------------------------------------------------
spp <- read.csv(file.path(data_dir, "AMF_ASV.csv"),
                header = TRUE, stringsAsFactors = FALSE, row.names = 1)

# Select only CK, M, NPK samples (based on column names)
spp <- spp[, grepl("CK|M|NPK", colnames(spp))]

# Define niche subsets (same naming: O, Z, RH, RT, N.)
ori <- spp[, grepl("\\.O\\.", colnames(spp))]   # original soil (excluded later)
rz  <- spp[, grepl("\\.Z\\.", colnames(spp))]   # root-zone
rh  <- spp[, grepl("\\.RH\\.", colnames(spp))]  # rhizosphere
rt  <- spp[, grepl("\\.RT\\.", colnames(spp))]  # root interior
nod <- spp[, grepl("\\.N\\.", colnames(spp))]   # nodule

# Define the four niches used for analysis (exclude ori)
niche_list <- list(rz = rz, rh = rh, rt = rt, nod = nod)
niche_names <- c("rz", "rh", "rt", "nod")

# Define treatment subsets (pooling all niches)
CK  <- spp[, grepl("CK", colnames(spp))]
M   <- spp[, grepl("M", colnames(spp))]
NPK <- spp[, grepl("NPK", colnames(spp))]
treatment_list <- list(CK = CK, M = M, NPK = NPK)
treatment_names <- c("CK", "M", "NPK")

# -----------------------------------------------------------------------------
# NCM analysis function (identical to Rhizobia version)
# -----------------------------------------------------------------------------
run_ncm_analysis <- function(spp_data, group_name, fontsize = 6, lwd = 0.5) {
  spp <- t(spp_data)
  
  N <- mean(apply(spp, 1, sum))
  p.m <- apply(spp, 2, mean)
  p.m <- p.m[p.m != 0]
  p <- p.m / N
  
  spp.bi <- 1 * (spp > 0)
  freq <- apply(spp.bi, 2, mean)
  freq <- freq[freq != 0]
  
  C <- merge(p, freq, by = 0)
  C <- C[order(C[, 2]), ]
  C <- as.data.frame(C)
  C.0 <- C[!(apply(C, 1, function(y) any(y == 0))), ]
  
  p <- C.0[, 2]
  freq <- C.0[, 3]
  names(p) <- names(freq) <- C.0[, 1]
  
  d <- 1 / N
  
  m.fit <- tryCatch({
    nlsLM(freq ~ pbeta(d, N * m * p, N * m * (1 - p), lower.tail = FALSE),
          start = list(m = 0.1))
  }, error = function(e) {
    message("NLS failed for ", group_name, ": ", e$message)
    return(NULL)
  })
  
  if (is.null(m.fit)) return(NULL)
  
  m_coef <- coef(m.fit)
  m_ci <- confint(m.fit, 'm', level = 0.95)
  Nm <- m_coef * N
  Rsqr <- 1 - (sum((freq - pbeta(d, N * m_coef * p, N * m_coef * (1 - p), lower.tail = FALSE))^2)) /
    (sum((freq - mean(freq))^2))
  
  freq.pred <- pbeta(d, N * m_coef * p, N * m_coef * (1 - p), lower.tail = FALSE)
  pred.ci <- binconf(freq.pred * nrow(spp), nrow(spp), alpha = 0.05,
                     method = "wilson", return.df = TRUE)
  
  bacnlsALL <- data.frame(p, freq, freq.pred, Lower = pred.ci[, 2], Upper = pred.ci[, 3])
  
  inter.col <- rep('black', nrow(bacnlsALL))
  inter.col[bacnlsALL$freq <= bacnlsALL$Lower] <- '#00a4ac'
  inter.col[bacnlsALL$freq >= bacnlsALL$Upper] <- '#e06a5d'
  
  # ---- Start grid drawing ----
  grid.newpage()
  pushViewport(viewport(h = 0.6, w = 0.6))
  pushViewport(dataViewport(xData = range(log10(bacnlsALL$p)),
                            yData = c(0, 1.02),
                            extension = c(0.02, 0)))
  
  grid.rect(gp = gpar(lwd = lwd, col = "black", fill = "white"))
  grid.points(log10(bacnlsALL$p), bacnlsALL$freq,
              pch = 20, gp = gpar(col = inter.col, cex = 0.15))
  grid.yaxis(gp = gpar(fontsize = fontsize, fontfamily = "sans"))
  grid.xaxis(gp = gpar(fontsize = fontsize, fontfamily = "sans"))
  
  grid.lines(log10(bacnlsALL$p), bacnlsALL$freq.pred,
             gp = gpar(col = '#0a71b4', lwd = lwd, fontfamily = "sans"),
             default = 'native')
  grid.lines(log10(bacnlsALL$p), bacnlsALL$Lower,
             gp = gpar(col = '#0a71b4', lwd = lwd, lty = 2, fontfamily = "sans"),
             default = 'native')
  grid.lines(log10(bacnlsALL$p), bacnlsALL$Upper,
             gp = gpar(col = '#0a71b4', lwd = lwd, lty = 2, fontfamily = "sans"),
             default = 'native')
  
  grid.text(y = unit(0, 'npc') - unit(2.5, 'lines'),
            label = 'Mean Relative Abundance (log10)',
            gp = gpar(fontface = 2, fontsize = fontsize, fontfamily = "sans"))
  grid.text(x = unit(0, 'npc') - unit(3, 'lines'),
            label = 'Frequency of Occurrence',
            gp = gpar(fontface = 2, fontsize = fontsize, fontfamily = "sans"),
            rot = 90)
  
  stats_text <- paste0(group_name,
                       "\nRsqr = ", round(Rsqr, 3),
                       "\nm = ", round(m_coef, 4),
                       "\nNm = ", round(Nm, 2))
  grid.text(stats_text,
            x = unit(0.8, "npc"), y = unit(0.8, "npc"),
            just = c("centre", "centre"),
            gp = gpar(cex = fontsize/12, fontface = "plain", fontfamily = "sans"))
  
  current_plot <- grid.grab()
  
  return(list(plot = current_plot,
              results = data.frame(group = group_name,
                                   m = m_coef,
                                   Nm = Nm,
                                   Rsqr = Rsqr,
                                   m_lower = m_ci[1],
                                   m_upper = m_ci[2])))
}

# -----------------------------------------------------------------------------
# 1. Analysis by Niche (pooling treatments)
# -----------------------------------------------------------------------------
cat("\n===== NCM by Niche (pooling CK+M+NPK) for AMF =====\n")
niche_plots <- list()
niche_results <- data.frame()

for (nm in niche_names) {
  cat("\nProcessing niche:", nm, "\n")
  res <- run_ncm_analysis(niche_list[[nm]], nm, fontsize = 6, lwd = 0.5)
  if (!is.null(res)) {
    niche_plots[[nm]] <- res$plot
    niche_results <- rbind(niche_results, res$results)
  } else {
    warning("NCM failed for niche: ", nm)
  }
}

# -----------------------------------------------------------------------------
# 2. Analysis by Treatment (pooling niches)
# -----------------------------------------------------------------------------
cat("\n===== NCM by Treatment (pooling rz+rh+rt+nod) for AMF =====\n")
treatment_plots <- list()
treatment_results <- data.frame()

for (trt in treatment_names) {
  cat("\nProcessing treatment:", trt, "\n")
  res <- run_ncm_analysis(treatment_list[[trt]], trt, fontsize = 6, lwd = 0.5)
  if (!is.null(res)) {
    treatment_plots[[trt]] <- res$plot
    treatment_results <- rbind(treatment_results, res$results)
  } else {
    warning("NCM failed for treatment: ", trt)
  }
}

# -----------------------------------------------------------------------------
# Export results and horizontal panels
# -----------------------------------------------------------------------------
if (exists("niche_results") && nrow(niche_results) > 0) {
  write.csv(niche_results, file.path(results_dir, "FigS8B_NCM_AMF_niche_results.csv"), row.names = FALSE)
  cat("AMF Niche results saved.\n")
}
if (exists("treatment_results") && nrow(treatment_results) > 0) {
  write.csv(treatment_results, file.path(results_dir, "FigS7B_NCM_AMF_treatment_results.csv"), row.names = FALSE)
  cat("AMF Treatment results saved.\n")
}

library(gridExtra)

if (length(niche_plots) == 4) {
  niche_order <- c("rz", "rh", "rt", "nod")
  ggsave(file.path(results_dir, "FigS8B_NCM_AMF_niche.pdf"),
         arrangeGrob(grobs = niche_plots[niche_order], ncol = 4),
         width = 180, height = 45, units = "mm", dpi = 300)
  cat("AMF Niche panel saved.\n")
}

if (length(treatment_plots) == 3) {
  treatment_order <- c("CK", "M", "NPK")
  ggsave(file.path(results_dir, "FigS7B_NCM_AMF_treatment.pdf"),
         arrangeGrob(grobs = treatment_plots[treatment_order], ncol = 3),
         width = 135, height = 45, units = "mm", dpi = 300)
  cat("AMF Treatment panel saved.\n")
}

cat("\n========== AMF NCM ANALYSIS COMPLETE ==========\n")
niche_results
