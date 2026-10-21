# =============================================================================
# Original soil legacy:
# 1. Soil nutrient bar charts
# 2. Enzyme activity bar charts
# 3. Standalone pH bar chart
# 4. Standalone EMF bar chart
#
# No enzyme stoichiometric ratios are calculated or plotted.
# Font: sans, 6 pt
# Line width: 0.5 pt
# Treatment order: CK, M, NPK
# =============================================================================

# 1. Load packages
library(readr)
library(dplyr)
library(ggplot2)
library(agricolae)
library(patchwork)

# 2. Set project directory
setwd("E:/施肥类型的遗留效应")

# 3. Define output directory
output_dir <- "08_Figures/Fig_1_soil_legacy"

if (!dir.exists(output_dir)) {
  dir.create(output_dir, recursive = TRUE)
}

# 4. Global settings
treatment_levels <- c("CK", "M", "NPK")

treat_colors <- c(
  "CK"  = "#3162A0",
  "M"   = "#3FBDA7",
  "NPK" = "#F08080"
)

base_font_family <- "sans"
base_font_size <- 6
base_linewidth <- 0.5

# 5. Read soil property data
soil_file <- "00_RawData/SoilProperties/土壤性质.csv"

if (!file.exists(soil_file)) {
  stop("Input file does not exist: ", soil_file)
}

soil <- read_csv(soil_file, show_col_types = FALSE)

# 6. Filter original soil samples
required_metadata <- c("Niche", "Treatment")
missing_metadata <- setdiff(required_metadata, names(soil))

if (length(missing_metadata) > 0) {
  stop(
    "Missing required metadata columns: ",
    paste(missing_metadata, collapse = ", ")
  )
}

soil_O <- soil %>%
  filter(
    Niche == "Original",
    Treatment %in% treatment_levels
  ) %>%
  mutate(
    Treatment = factor(Treatment, levels = treatment_levels)
  )

if (nrow(soil_O) == 0) {
  stop("No Original soil samples were found for CK, M, and NPK.")
}

message("Original soil sample numbers:")

print(
  soil_O %>%
    count(Treatment, .drop = FALSE)
)

# =============================================================================
# 7. Define variables and full y-axis labels
# =============================================================================

# 7a. Soil nutrients
# pH is deliberately excluded and plotted separately.
nutrient_vars <- c(
  "TN", "TP", "AP", "TC", "OM",
  "NO3_N", "NH4_N", "MBC", "MBN", "AK", "TK"
)

nutrient_labels <- c(
  "TN"    = "Total nitrogen (mg/kg)",
  "TP"    = "Total phosphorus (mg/kg)",
  "AP"    = "Available phosphorus (mg/kg)",
  "TC"    = "Total carbon (g/kg)",
  "OM"    = "Organic matter (g/kg)",
  "NO3_N" = "Nitrate nitrogen (mg/kg)",
  "NH4_N" = "Ammonium nitrogen (mg/kg)",
  "MBC"   = "Microbial biomass carbon (mg/kg)",
  "MBN"   = "Microbial biomass nitrogen (mg/kg)",
  "AK"    = "Available potassium (mg/kg)",
  "TK"    = "Total potassium (g/kg)"
)

# 7b. Enzyme activities
enzyme_vars <- c(
  "BG", "CBH", "BX", "APP",
  "LAP", "NAG", "Urease", "AKP"
)

enzyme_labels <- c(
  "BG"     = "BG activity (nmol/g/h)",
  "CBH"    = "CBH activity (nmol/g/h)",
  "BX"     = "BX activity (nmol/g/h)",
  "APP"    = "APP activity (nmol/g/h)",
  "LAP"    = "LAP activity (nmol/g/h)",
  "NAG"    = "NAG activity (nmol/g/h)",
  "Urease" = "Urease activity (\u00b5g/g/h)",
  "AKP"    = "AKP activity (nmol/g/h)"
)

# 7c. Variables plotted separately
standalone_labels <- c(
  "pH"  = "pH",
  "EMF" = "Ecosystem multifunctionality"
)

# =============================================================================
# 8. Check whether required variables exist
# =============================================================================

all_plot_vars <- c(nutrient_vars, enzyme_vars, names(standalone_labels))
missing_vars <- setdiff(all_plot_vars, names(soil_O))

if (length(missing_vars) > 0) {
  stop(
    "The following required variables are absent from the soil data: ",
    paste(missing_vars, collapse = ", ")
  )
}

non_numeric_vars <- all_plot_vars[
  !vapply(soil_O[all_plot_vars], is.numeric, logical(1))
]

if (length(non_numeric_vars) > 0) {
  stop(
    "The following variables are not numeric: ",
    paste(non_numeric_vars, collapse = ", ")
  )
}

# =============================================================================
# 9. Compute means, SEs, ANOVA, and Tukey HSD letters
# =============================================================================

compute_letters <- function(data, variable) {
  analysis_data <- data %>%
    select(Treatment, all_of(variable)) %>%
    rename(Value = all_of(variable)) %>%
    filter(!is.na(Treatment), is.finite(Value))
  
  treatment_n <- analysis_data %>%
    count(Treatment, .drop = FALSE)
  
  if (any(treatment_n$n < 2)) {
    stop(
      "Variable ", variable,
      " has fewer than two valid observations in at least one treatment."
    )
  }
  
  model <- aov(Value ~ Treatment, data = analysis_data)
  
  hsd <- agricolae::HSD.test(
    model,
    "Treatment",
    group = TRUE,
    alpha = 0.05,
    console = FALSE
  )
  
  summary_stats <- analysis_data %>%
    group_by(Treatment) %>%
    summarise(
      n = n(),
      mean = mean(Value),
      sd = sd(Value),
      se = sd / sqrt(n),
      .groups = "drop"
    )
  
  letter_column <- if ("groups" %in% names(hsd$groups)) {
    "groups"
  } else {
    names(hsd$groups)[ncol(hsd$groups)]
  }
  
  letters_df <- tibble(
    Treatment = rownames(hsd$groups),
    groups = as.character(hsd$groups[[letter_column]])
  ) %>%
    mutate(
      Treatment = factor(Treatment, levels = treatment_levels)
    )
  
  summary_stats %>%
    left_join(letters_df, by = "Treatment") %>%
    mutate(
      Variable = variable,
      Treatment = factor(Treatment, levels = treatment_levels)
    ) %>%
    arrange(Treatment)
}

calc_all <- function(data, vars) {
  stats_list <- lapply(
    vars,
    function(variable) compute_letters(data, variable)
  )
  
  names(stats_list) <- vars
  stats_list
}

nut_stats <- calc_all(soil_O, nutrient_vars)
enz_stats <- calc_all(soil_O, enzyme_vars)
ph_stats <- compute_letters(soil_O, "pH")
emf_stats <- compute_letters(soil_O, "EMF")

# Save plotted summary statistics
plot_summary <- bind_rows(
  bind_rows(nut_stats),
  bind_rows(enz_stats),
  ph_stats,
  emf_stats
)

write_csv(
  plot_summary,
  file.path(output_dir, "Fig1_barplot_summary_statistics.csv")
)

# =============================================================================
# 10. Plot one bar chart
# =============================================================================

plot_single_bar <- function(
    stats_df,
    raw_data,
    variable,
    y_label,
    colors = treat_colors
) {
  stats_df <- stats_df %>%
    mutate(
      Treatment = factor(Treatment, levels = treatment_levels)
    )
  
  raw_plot_data <- raw_data %>%
    select(Treatment, all_of(variable)) %>%
    rename(Value = all_of(variable)) %>%
    filter(!is.na(Treatment), is.finite(Value)) %>%
    mutate(
      Treatment = factor(Treatment, levels = treatment_levels)
    )
  
  data_min <- min(c(
    raw_plot_data$Value,
    stats_df$mean - stats_df$se
  ), na.rm = TRUE)
  
  data_max <- max(c(
    raw_plot_data$Value,
    stats_df$mean + stats_df$se
  ), na.rm = TRUE)
  
  data_range <- data_max - data_min
  
  if (!is.finite(data_range) || data_range == 0) {
    data_range <- max(abs(data_max), 1)
  }
  
  stats_df <- stats_df %>%
    mutate(
      label_y = mean + se + 0.06 * data_range
    )
  
  ggplot(stats_df, aes(x = Treatment, y = mean, fill = Treatment)) +
    geom_col(
      width = 0.7,
      color = "black",
      linewidth = 0.1          # 改为 0.5pt
    ) +
    geom_errorbar(
      aes(ymin = mean - se, ymax = mean + se),
      width = 0.2,
      linewidth = 0.1,         # 改为 0.5pt
      color = "black"
    ) +
    #geom_point(
    #  data = raw_plot_data,
    #  aes(x = Treatment, y = Value),
    #  inherit.aes = FALSE,
     # position = position_jitter(width = 0.08, height = 0),
    #  shape = 21,
    #  size = 1.4,
    #  stroke = 0.1,            # 改为 0.5pt（点边框粗细）
    #  color = "black",
    #  fill = "white"
   # ) +
    geom_text(
      aes(y = label_y, label = groups),
      vjust = 0,
      size = base_font_size / ggplot2::.pt,
      color = "black",
      family = base_font_family
    ) +
    scale_fill_manual(
      values = colors,
      breaks = treatment_levels,
      drop = FALSE
    ) +
    scale_y_continuous(
      expand = expansion(mult = c(0.02, 0.15))
    ) +
    labs(
      x = NULL,
      y = y_label
    ) +
    theme_classic(
      base_size = base_font_size,
      base_family = base_font_family
    ) +
    theme(
      panel.border = element_rect(
        color = "black",
        fill = NA,
        linewidth = 0.1        # 改为 0.5pt
      ),
      axis.line = element_blank(),
      axis.text.x = element_text(
        angle = 0,
        vjust = 1,
        hjust = 0.5,
        face = "plain",
        color = "black",
        size = base_font_size
      ),
      axis.text.y = element_text(
        color = "black",
        size = base_font_size
      ),
      axis.title.y = element_text(
        color = "black",
        size = base_font_size
      ),
      axis.title.x = element_blank(),
      axis.ticks = element_line(
        linewidth = 0.1,       # 改为 0.5pt
        color = "black"
      ),
      axis.ticks.length = grid::unit(1.5, "pt"),
      legend.position = "none",
      text = element_text(
        family = base_font_family,
        size = base_font_size
      ),
      plot.margin = margin(3, 3, 3, 3, unit = "pt")
    )
}

# =============================================================================
# 11. Generate plots
# =============================================================================

# 11a. Soil nutrient composite, excluding pH
nut_plots <- lapply(nutrient_vars, function(variable) {
  plot_single_bar(
    stats_df = nut_stats[[variable]],
    raw_data = soil_O,
    variable = variable,
    y_label = nutrient_labels[[variable]]
  )
})

p_nutrient <- wrap_plots(nut_plots, ncol = 6) +
  plot_annotation(
    title = "Soil nutrients (Original soil)",
    theme = theme(
      plot.title = element_text(
        size = base_font_size,
        hjust = 0.5,
        face = "bold",
        family = base_font_family
      )
    )
  )

# 11b. Enzyme activity composite
enz_plots <- lapply(enzyme_vars, function(variable) {
  plot_single_bar(
    stats_df = enz_stats[[variable]],
    raw_data = soil_O,
    variable = variable,
    y_label = enzyme_labels[[variable]]
  )
})

p_enzyme <- wrap_plots(enz_plots, ncol = 6) +
  plot_annotation(
    title = "Enzyme activities (Original soil)",
    theme = theme(
      plot.title = element_text(
        size = base_font_size,
        hjust = 0.5,
        face = "bold",
        family = base_font_family
      )
    )
  )

# 11c. Standalone pH plot
p_pH <- plot_single_bar(
  stats_df = ph_stats,
  raw_data = soil_O,
  variable = "pH",
  y_label = standalone_labels[["pH"]]
)

# 11d. Standalone EMF plot
p_EMF <- plot_single_bar(
  stats_df = emf_stats,
  raw_data = soil_O,
  variable = "EMF",
  y_label = standalone_labels[["EMF"]]
)

# Print plots in an interactive session
print(p_nutrient)
print(p_enzyme)
print(p_pH)
print(p_EMF)

# =============================================================================
# 12. Save figures separately
# =============================================================================

ggsave(
  filename = file.path(output_dir, "Fig1_Bar_nutrients.pdf"),
  plot = p_nutrient,
  width = 160,
  height = 80,
  units = "mm",
  device = cairo_pdf
)

ggsave(
  filename = file.path(output_dir, "Fig1_Bar_enzymes.pdf"),
  plot = p_enzyme,
  width = 160,
  height = 80,
  units = "mm",
  device = cairo_pdf
)

ggsave(
  filename = file.path(output_dir, "Fig1_Bar_pH.pdf"),
  plot = p_pH,
  width = 30,
  height = 40,
  units = "mm",
  device = cairo_pdf
)

ggsave(
  filename = file.path(output_dir, "Fig1_Bar_EMF.pdf"),
  plot = p_EMF,
  width = 30,
  height = 40,
  units = "mm",
  device = cairo_pdf
)

message(
  paste0(
    "\n=== Figures saved successfully ===\n",
    "Output directory: ", normalizePath(output_dir), "\n"
  )
)

