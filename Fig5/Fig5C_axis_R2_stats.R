suppressMessages(library(vegan))
setwd("E:/Github/Soil-legacy-effect-figures")
out <- "Fig5"
b <- readRDS(file.path(out,"baseline_pca.rds")); X <- b$X
d <- read.csv("RawData/SoybeanProperties.csv", check.names=FALSE, stringsAsFactors=FALSE)
d <- d[d$group %in% c("CK","M","NPK"),]
g <- factor(d$group, levels=c("CK","M","NPK"))
n <- nrow(d)

PC <- b$pca$x[,1:2]; colnames(PC) <- c("PC1","PC2")
nodFW  <- log10(d[["Fresh weight of nodules(g)"]])
nodRoot<- log10(d[["Fresh weight of nodules(g)"]]/d[["Root dry weight(g)"]])
nodInv <- log10(d[["Fresh weight of nodules(g)"]]/(d[["Aboveground dry weight(g)"]]+d[["Root dry weight(g)"]]))
nodNum <- log10(d[["Number of nodules"]])

r2 <- function(v) summary(lm(v ~ g))$r.squared
axes <- list("PC1 (conservation)"=PC[,1], "PC2 (collaboration)"=PC[,2],
             "nodule mass"=nodFW, "nodule:root"=nodRoot, "nodule investment"=nodInv, "nodule number"=nodNum)
cat("== treatment R2 for each candidate axis (n=15) ==\n")
res <- data.frame(axis=names(axes), R2=round(sapply(axes, r2),3), F=round(sapply(axes, function(v) summary(lm(v~g))$fstatistic[1]),2))
print(res, row.names=FALSE)

cat("\n== pairwise Tukey (letters) for the two key axes ==\n")
for (nm in c("PC2 (collaboration)","nodule investment","nodule:root")) {
  v <- axes[[nm]]
  tuk <- TukeyHSD(aov(v ~ g))
  cat("\n--", nm, "--\n"); print(round(tuk$g, 3))
}
cat("\n== variance shared between the candidate axes ==\n")
M <- data.frame(PC1=PC[,1], PC2=PC[,2], nodInv=nodInv, nodRoot=nodRoot)
print(round(cor(M), 2))