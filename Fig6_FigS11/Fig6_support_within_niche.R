setwd("E:/Github/Soil-legacy-effect-figures")
out <- "Fig6_FigS11"
b <- readRDS(file.path(out,"baseline_pca.rds"))
pc <- data.frame(key = paste0(b$X$treatment, "_", sub(".*_","",b$X$sample)),
                 PC1 = b$pca$x[,1], PC2 = b$pca$x[,2])
gene <- read.csv("RawData/GeneAbundance/N genes.csv", check.names=FALSE, stringsAsFactors=FALSE)
gene$trt <- sub("\\..*","",gene$group); gene$rep <- sub(".*\\.","",gene$sample)
gene <- gene[gene$trt %in% c("CK","M","NPK"),]
gene$key <- paste0(gene$trt, "_", gene$rep)
wr <- function(x,y,g) cor(x-ave(x,g), y-ave(y,g))
for (n in c("Root zone","Nodules")) {
  m <- merge(gene[gene$Niches == n, c("key","trt","nifH","rRNA")], pc, by = "key")
  cat("\n==", n, "| n =", nrow(m), "==\n")
  cat("  nifH abs vs PC1 : raw", round(cor(m$nifH, m$PC1),3),
      "| log-log", round(cor(log10(m$nifH), m$PC1),3),
      "| within", round(wr(log10(m$nifH), m$PC1, m$trt),3), "\n")
  cat("  nifH rel vs PC1 : raw", round(cor(m$nifH/m$rRNA, m$PC1),3),
      "| within", round(wr(m$nifH/m$rRNA, m$PC1, m$trt),3), "\n")
  cat("  by treatment    :", round(tapply(1:nrow(m), m$trt, function(i) cor(log10(m$nifH[i]), m$PC1[i])),3), "\n")
}