suppressMessages({library(readr); library(dplyr)})
setwd("E:/Github/Soil-legacy-effect-figures")
ph <- read_csv("RawData/SoybeanProperties.csv", show_col_types = FALSE) %>%
  filter(group %in% c("CK", "M", "NPK")) %>%
  mutate(treatment = factor(if_else(group == "M", "PM", group), levels = c("CK", "PM", "NPK")),
         Shoot_DW = `Aboveground dry weight(g)`,
         Root_DW  = `Root dry weight(g)`,
         Root_L   = `Length(cm)`,
         Root_V   = `RootVolume(cm3)`,
         RD       = `AvgDiam(mm)`,
         RN       = `Total Nitrogen(mg/g)`,
         Nodule_FW = `Fresh weight of nodules(g)`,
         SRL = (Root_L/100)/Root_DW, RTD = Root_DW/Root_V, RS = Root_DW/Shoot_DW,
         Nod_root = Nodule_FW/Root_DW, Nod_inv = Nodule_FW/(Shoot_DW + Root_DW))

specs <- list(
  S3 = c("SRL", "RTD", "RN", "RS", "Nod_root"),
  S4 = c("SRL", "RTD", "RN", "RS", "Nod_inv")
)
for (nm in names(specs)) {
  tr <- specs[[nm]]
  X <- ph %>% mutate(across(all_of(tr), ~log10(.x)))
  p <- prcomp(X[, tr], center = TRUE, scale. = TRUE)
  cat("\n==", nm, paste(tr, collapse = "+"), "==\n")
  print(round(p$rotation[, 1:2], 3))
  for (v in c("Nod_root", "Nod_inv")) if (v %in% tr)
    cat("cor PC2 vs", v, ":", round(cor(p$x[, 2], X[[v]]), 3), "\n")
  cat("group means PC2:\n"); print(round(tapply(p$x[, 2], ph$treatment, mean), 2))
  cat("group means PC1:\n"); print(round(tapply(p$x[, 1], ph$treatment, mean), 2))
}
