suppressPackageStartupMessages({library(dplyr); library(tidyr)})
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
         niche = factor(niche_map[Niches], levels = c("RZS","RS","RE","NE"))) %>%
  filter(!is.na(treatment), !is.na(niche)) %>%
  select(sample, niche, treatment, all_of(unname(unlist(genes))))

# per-sample pathway index = mean log10(x+1) across genes (equal weight per gene)
for (f in names(genes)) {
  lg <- sapply(genes[[f]], function(g) log10(d[[g]] + 1))
  d[[f]] <- rowMeans(lg, na.rm = TRUE)
}

res <- d %>%
  pivot_longer(all_of(names(genes)), names_to = "pathway", values_to = "logidx") %>%
  group_by(pathway, niche) %>%
  group_modify(function(df, key) {
    ck <- df$logidx[df$treatment == "CK"]
    bind_rows(lapply(c("PM","NPK"), function(tr) {
      x <- df$logidx[df$treatment == tr]
      dl <- mean(x, na.rm = TRUE) - mean(ck, na.rm = TRUE)
      data.frame(contrast = paste0(tr, " - CK"),
                 dlog10 = dl, fold = 10^dl, pct = (10^dl - 1) * 100)
    }))
  }) %>% ungroup()

print(as.data.frame(res %>% mutate(across(c(dlog10, fold, pct), ~ round(.x, 3)))), row.names = FALSE)
