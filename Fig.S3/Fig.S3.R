# =============================================================================
# Fig.S2: Species composition stacked bar charts
# Exactly follows original script logic (C:\...Longterm N code\Fig.S2\Fig.S2.R)
# Only changes: treatments N0/N2/N4/N6 → CK/M/NPK
# Additional formatting (requested): output dir, font sans, size 6 pt, line width 0.1 pt
# =============================================================================

# ---------- Global settings (new) ----------

setwd("E:/Github/Soil legacy effect/")
output_dir <- "Fig.S3/"
base_font_family <- "sans"
base_font_size_pt <- 6
line_width_pt <- 0.1
line_width_mm <- line_width_pt / 2.83465   # convert pt to mm

# Bacteria Order level ==========================================================
library(dplyr)
library(reshape2)
library(ggplot2)
set.seed(123)


# Load data
otu <- read.csv("RawData/ASV_tables/Bacteria_ASV.csv", header = TRUE)
tax <- read.csv("RawData/ASV_tables/Bacteria_tax.csv", header = TRUE)
group <- read.csv("RawData/Metadata/group.csv", header = TRUE)

# Relative abundance (exact same as original)
df <- otu
df_rel <- df
df_rel[, 2:ncol(df)] <- 100 * df[, 2:ncol(df)] / colSums(df[, 2:ncol(df)])
otu <- df_rel

Order <- merge(otu, tax, by = "ASV")
Order <- Order[, grepl("CK|M|NPK|Order", colnames(Order))]

sum_Order <- group_by(Order, Order) %>%
  summarise_all(sum)
sum_Order$Order[is.na(sum_Order$Order) | sum_Order$Order == ""] <- "Others"

### Sort by total abundance
sum_Order$row_sum <- rowSums(sum_Order[, -1], na.rm = TRUE)
sorted_data <- sum_Order[order(-sum_Order$row_sum), ]
sorted_data$row_sum <- NULL

#### Top 20 + Others
Ord_20 <- sorted_data[c(1:21), ]
Ord_20 <- subset(Ord_20, Ord_20$Order != "Others")
name_20 <- Ord_20$Order

Ord_other <- subset(sorted_data, !grepl(paste(name_20, collapse = "|"), Order))
Ord_other <- colSums(Ord_other[2:ncol(Ord_other)])
Ord_other <- c("Others", Ord_other)

Ord_20_other <- rbind(Ord_20, Ord_other)
Ord_21_name <- Ord_20_other$Order

### Wide to long
Ord_long <- melt(Ord_20_other, id.vars = "Order", variable.name = "sample", value.name = "Value")
Ord_long_group <- merge(Ord_long, group, by = "sample")

### Factorize (CHANGED: treatments to CK/M/NPK)
Ord_long_group$treatment <- factor(Ord_long_group$treatment, levels = c("CK", "M", "NPK"))
Ord_long_group$location <- factor(Ord_long_group$Niche,
                                  levels = c("Original", "Rootzone", "Rhizosphere", "Root", "Nodule"),
                                  labels = c("MFS", "RZS", "RS", "RE", "NE"))
Ord_long_group$Order <- factor(Ord_long_group$Order, levels = Ord_21_name)

### Colors (exact same as original)
CS_cols <- c('#8dd3c7', '#ffffb3', '#bebada', '#fb8072', '#80b1d3',
             '#fdb462', '#b3de69', '#fccde5', '#ccebc5', '#bcf4f5',
             '#ffb6c1', '#00ffff', '#9400d3', '#228B22', '#FF6347',
             '#ffed6f', '#00FF7F', '#EEE8AA', '#4682B4', '#FFA500', 'gray')
names(CS_cols) <- c(Ord_21_name)
Ord_long_group$Value <- as.numeric(Ord_long_group$Value)

### Plot (exact same aesthetic as original, only style tweaked)
p_bac <- ggplot(Ord_long_group, aes(treatment, Value/5, fill = Order)) +
  geom_col(position = 'stack', width = 0.6) +
  facet_wrap(~location, scales = 'free_x', ncol = 5) +
  scale_fill_manual(values = CS_cols) +
  labs(x = NULL, y = 'Bacteria relative abundance (%)') +
  theme(panel.grid = element_blank(),
        panel.background = element_rect(color = 'black', fill = 'transparent',
                                        linewidth = line_width_mm),
        strip.text = element_text(family = base_font_family, size = base_font_size_pt),
        axis.text = element_text(family = base_font_family, size = base_font_size_pt),
        axis.title = element_text(family = base_font_family, size = base_font_size_pt),
        axis.ticks = element_line(linewidth = line_width_mm, color = "black"),
        legend.text = element_text(family = base_font_family, size = base_font_size_pt,
                                   face = "italic"),
        legend.position = "bottom",
        legend.key.size = unit(0.7, "lines"))
p_bac
#ggsave(file.path(output_dir, "Fig.1_Bacteria_Order_relative_abundance.pdf"),plot = p_bac, device = "pdf", width = 100, height = 80,dpi = 300,units = "mm")
#cat("Bacteria Order plot saved to", output_dir, "\n")
### 导出均值表（新增）
library(dplyr)
library(tidyr)

mean_table <- Ord_long_group %>%
  group_by(treatment, location, Order) %>%
  summarise(mean_abundance = mean(Value, na.rm = TRUE), .groups = "drop")

mean_table_wide <- mean_table %>%
  pivot_wider(names_from = Order, values_from = mean_abundance)

write.csv(mean_table, 
          file = file.path(output_dir, "Bacteria_Order_mean_abundance_long.csv"),
          row.names = FALSE)
write.csv(mean_table_wide, 
          file = file.path(output_dir, "Bacteria_Order_mean_abundance_wide.csv"),
          row.names = FALSE)

cat("Bacteria Order mean abundance table saved.\n")
# AMF Genus level ===============================================================

library(dplyr)
library(reshape2)
library(ggplot2)
set.seed(123)

setwd("E:/Github/Soil legacy effect/")

otu <- read.csv("RawData/ASV_tables/AMF_ASV.csv", header = TRUE)
tax <- read.csv("RawData/ASV_tables/AMF_tax.csv", header = TRUE)
group <- read.csv("RawData/Metadata/group.csv", header = TRUE)

# Relative abundance
df <- otu
df_rel <- df
df_rel[, 2:ncol(df)] <- 100 * df[, 2:ncol(df)] / colSums(df[, 2:ncol(df)])
otu <- df_rel

# Find Genus column
genus_col <- "Genus"
if (!genus_col %in% colnames(tax)) {
  possible_names <- grep("genus|Genus", colnames(tax), ignore.case = TRUE, value = TRUE)
  if (length(possible_names) > 0) genus_col <- possible_names[1]
}

Genus <- merge(otu, tax, by = "ASV")
Genus <- Genus[, grepl("CK|M|NPK|Genus", colnames(Genus))]
colnames(Genus)[colnames(Genus) == genus_col] <- "Genus"

sum_Genus <- group_by(Genus, Genus) %>% summarise_all(sum)

# Handle blanks
sum_Genus$Genus[is.na(sum_Genus$Genus) | trimws(as.character(sum_Genus$Genus)) == "" |
                  sum_Genus$Genus %in% c(" ", "NA", "N/A", "unknown", "unclassified")] <- "Others"

sum_Genus$row_sum <- rowSums(sum_Genus[, -1], na.rm = TRUE)
sorted_data <- sum_Genus[order(-sum_Genus$row_sum), ]
sorted_data$row_sum <- NULL

Genus_20 <- sorted_data[c(1:21), ]
Genus_20 <- subset(Genus_20, Genus_20$Genus != "Others")
name_20 <- Genus_20$Genus

Genus_other <- subset(sorted_data, !grepl(paste(name_20, collapse = "|"), Genus))
Genus_other <- colSums(Genus_other[2:ncol(Genus_other)])
Genus_other <- c("Others", Genus_other)

Genus_20_other <- rbind(Genus_20, Genus_other)
Genus_21_name <- Genus_20_other$Genus

Genus_long <- melt(Genus_20_other, id.vars = "Genus", variable.name = "sample", value.name = "Value")
Genus_long_group <- merge(Genus_long, group, by = "sample")

# Factorize (CHANGED)
Genus_long_group$treatment <- factor(Genus_long_group$treatment, levels = c("CK", "M", "NPK"))
Genus_long_group$location <- factor(Genus_long_group$Niche,
                                    levels = c("Original", "Rootzone", "Rhizosphere", "Root", "Nodule"),
                                    labels = c("MFS", "RZS", "RS", "RE", "NE"))
Genus_long_group$Genus <- factor(Genus_long_group$Genus, levels = Genus_21_name)

CS_cols <- c('#8dd3c7', '#ffffb3', '#bebada', '#fb8072', '#80b1d3',
             '#fdb462', '#b3de69', '#fccde5', 'gray')
names(CS_cols) <- Genus_21_name
Genus_long_group$Value <- as.numeric(Genus_long_group$Value)

p_amf <- ggplot(Genus_long_group, aes(treatment, Value/5, fill = Genus)) +
  geom_col(position = 'stack', width = 0.6) +
  facet_wrap(~location, scales = 'free_x', ncol = 5) +
  scale_fill_manual(values = CS_cols) +
  labs(x = NULL, y = 'AMF relative abundance (%)') +
  theme(panel.grid = element_blank(),
        panel.background = element_rect(color = 'black', fill = 'transparent',
                                        linewidth = line_width_mm),
        strip.text = element_text(family = base_font_family, size = base_font_size_pt),
        axis.text = element_text(family = base_font_family, size = base_font_size_pt),
        axis.title = element_text(family = base_font_family, size = base_font_size_pt),
        axis.ticks = element_line(linewidth = line_width_mm, color = "black"),
        legend.text = element_text(family = base_font_family, size = base_font_size_pt,
                                   face = "italic"),
        legend.position = "bottom",
        legend.key.size = unit(0.7, "lines"))
p_amf
ggsave(file.path(output_dir, "Fig.S3B_AMF_Genus_relative_abundance.pdf"),
       plot = p_amf, device = "pdf", width = 100, height = 60,dpi = 300,units = "mm")
cat("AMF Genus plot saved to", output_dir, "\n")
# 查看映射
print(CS_cols)
# 导出为CSV（推荐）
write.csv(data.frame(Taxon = names(CS_cols), Color = CS_cols),
          file = "AMF_Genus_color_mapping.csv", row.names = FALSE)

# 或导出为RData，便于下次加载
save(CS_cols, file = "AMF_Genus_color_mapping.RData")
# ---------- 导出 AMF Genus 均值表 ----------
library(tidyr)   # 若全局已加载可省略

mean_table_amf <- Genus_long_group %>%
  group_by(treatment, location, Genus) %>%
  summarise(mean_abundance = mean(Value, na.rm = TRUE), .groups = "drop")

mean_table_amf_wide <- mean_table_amf %>%
  pivot_wider(names_from = Genus, values_from = mean_abundance)

write.csv(mean_table_amf, 
          file = file.path(output_dir, "AMF_Genus_mean_abundance_long.csv"),
          row.names = FALSE)
write.csv(mean_table_amf_wide, 
          file = file.path(output_dir, "AMF_Genus_mean_abundance_wide.csv"),
          row.names = FALSE)

cat("AMF Genus mean abundance table saved to", output_dir, "\n")

# Rhizobia Genus level ==========================================================
library(dplyr)
library(reshape2)
library(ggplot2)
set.seed(123)

setwd("E:/Github/Soil legacy effect/")

otu <- read.csv("RawData/ASV_tables/Rhizobia_ASV.csv", header = TRUE)
tax <- read.csv("RawData/ASV_tables/Rhizobia_tax.csv", header = TRUE)
group <- read.csv("RawData/Metadata/group.csv", header = TRUE)

# Relative abundance
df <- otu
df_rel <- df
df_rel[, 2:ncol(df)] <- 100 * df[, 2:ncol(df)] / colSums(df[, 2:ncol(df)])
otu <- df_rel

# Find Genus column
genus_col <- "Genus"
if (!genus_col %in% colnames(tax)) {
  possible_names <- grep("genus|Genus|属", colnames(tax), ignore.case = TRUE, value = TRUE)
  if (length(possible_names) > 0) genus_col <- possible_names[1]
}

Genus <- merge(otu, tax, by = "ASV")
Genus <- Genus[, grepl("CK|M|NPK|Genus", colnames(Genus))]
colnames(Genus)[colnames(Genus) == genus_col] <- "Genus"

sum_Genus <- group_by(Genus, Genus) %>% summarise_all(sum)

# Handle blanks
sum_Genus$Genus[is.na(sum_Genus$Genus) | trimws(as.character(sum_Genus$Genus)) == "" |
                  sum_Genus$Genus %in% c(" ", "NA", "N/A", "unknown", "unclassified", "Unclassified")] <- "Others"

sum_Genus$row_sum <- rowSums(sum_Genus[, -1], na.rm = TRUE)
sorted_data <- sum_Genus[order(-sum_Genus$row_sum), ]
sorted_data$row_sum <- NULL

Genus_20 <- sorted_data[c(1:21), ]
Genus_20 <- subset(Genus_20, Genus_20$Genus != "Others")
name_20 <- Genus_20$Genus

Genus_other <- subset(sorted_data, !grepl(paste(name_20, collapse = "|"), Genus))
Genus_other <- colSums(Genus_other[2:ncol(Genus_other)])
Genus_other <- c("Others", Genus_other)

Genus_20_other <- rbind(Genus_20, Genus_other)
Genus_21_name <- Genus_20_other$Genus

Genus_long <- melt(Genus_20_other, id.vars = "Genus", variable.name = "sample", value.name = "Value")
Genus_long_group <- merge(Genus_long, group, by = "sample")

# Factorize (CHANGED)
Genus_long_group$treatment <- factor(Genus_long_group$treatment, levels = c("CK", "M", "NPK"))
Genus_long_group$location <- factor(Genus_long_group$Niche,
                                    levels = c("Original", "Rootzone", "Rhizosphere", "Root", "Nodule"),
                                    labels = c("MFS", "RZS", "RS", "RE", "NE"))
Genus_long_group$Genus <- factor(Genus_long_group$Genus, levels = Genus_21_name)

CS_cols <- c('#8dd3c7', '#ffffb3', '#bebada', '#fb8072', '#80b1d3',
             '#fdb462', '#b3de69', '#fccde5', '#ccebc5', '#bcf4f5',
             '#ffb6c1', '#00ffff', '#9400d3', '#228B22', '#FF6347',
             '#ffed6f', '#00FF7F', '#EEE8AA', '#4682B4', '#FFA500', 'gray')
names(CS_cols) <- Genus_21_name
Genus_long_group$Value <- as.numeric(Genus_long_group$Value)

p_rhi <- ggplot(Genus_long_group, aes(treatment, Value/5, fill = Genus)) +
  geom_col(position = 'stack', width = 0.6) +
  facet_wrap(~location, scales = 'free_x', ncol = 5) +
  scale_fill_manual(values = CS_cols) +
  labs(x = NULL, y = 'Rhizobia relative abundance (%)') +
  theme(panel.grid = element_blank(),
        panel.background = element_rect(color = 'black', fill = 'transparent',
                                        linewidth = line_width_mm),
        strip.text = element_text(family = base_font_family, size = base_font_size_pt),
        axis.text = element_text(family = base_font_family, size = base_font_size_pt),
        axis.title = element_text(family = base_font_family, size = base_font_size_pt),
        axis.ticks = element_line(linewidth = line_width_mm, color = "black"),
        legend.text = element_text(family = base_font_family, size = base_font_size_pt,
                                   face = "italic"),
        legend.position = "bottom",
        legend.key.size = unit(0.7, "lines"))
p_rhi
ggsave(file.path(output_dir, "Fig.S3A_Rhizobia_Genus_relative_abundance.pdf"),
       plot = p_rhi, device = "pdf", width = 100, height = 80,dpi = 300,units = "mm")
cat("Rhizobia Genus plot saved to", output_dir, "\n")
# 查看映射
print(CS_cols)

# 导出为CSV（推荐）
write.csv(data.frame(Taxon = names(CS_cols), Color = CS_cols),
          file = "Rhizobia_Genus_color_mapping.csv", row.names = FALSE)

# 或导出为RData，便于下次加载
save(CS_cols, file = "Rhizobia_Genus_color_mapping.RData")
cat("\n========== Fig.S2 COMPLETE ==========\n")

# ---------- 导出 Rhizobia Genus 均值表 ----------
library(tidyr)   # 若全局已加载可省略

mean_table_rhi <- Genus_long_group %>%
  group_by(treatment, location, Genus) %>%
  summarise(mean_abundance = mean(Value, na.rm = TRUE), .groups = "drop")

mean_table_rhi_wide <- mean_table_rhi %>%
  pivot_wider(names_from = Genus, values_from = mean_abundance)

write.csv(mean_table_rhi, 
          file = file.path(output_dir, "Rhizobia_Genus_mean_abundance_long.csv"),
          row.names = FALSE)
write.csv(mean_table_rhi_wide, 
          file = file.path(output_dir, "Rhizobia_Genus_mean_abundance_wide.csv"),
          row.names = FALSE)

cat("Rhizobia Genus mean abundance table saved to", output_dir, "\n")
