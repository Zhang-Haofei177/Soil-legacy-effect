# =============================================================================
# Standalone boxplots for EMF and pH
#
# Style:
#   - Colored box outlines
#   - Colored raw-data points
#   - No box fill
#   - Sans-serif font
#   - Font size: 6 pt
#   - Line width: 0.1
#   - Output size: 45 mm x 40 mm
#   - PNG resolution: 300 dpi
# =============================================================================

# 1. Load packages
library(readr)
library(dplyr)
library(ggplot2)
library(agricolae)

# 2. Set project directory
setwd("E:/施肥类型的遗留效应")

# 3. Input and output paths
soil_file <- "00_RawData/SoilProperties/土壤性质.csv"
results_dir <- "08_Figures/Fig_1_soil_legacy"

if (!file.exists(soil_file)) {
  stop("Input file does not exist: ", soil_file)
}

if (!dir.exists(results_dir)) {
  dir.create(results_dir, recursive = TRUE)
}

# 4. Global settings
treatment_levels <- c("CK", "M", "NPK")

colors <- c(
  "CK"  = "#3162A0",
  "M"   = "#3FBDA7",
  "NPK" = "#F08080"
)

base_font_family <- "sans"
base_font_size <- 6
base_linewidth <- 0.1

set.seed(20260825)

# =============================================================================
# 5. Read and filter data
# =============================================================================

soil <- read_csv(
  soil_file,
  show_col_types = FALSE
)

required_columns <- c(
  "Niche",
  "Treatment",
  "EMF",
  "pH"
)

missing_columns <- setdiff(
  required_columns,
  names(soil)
)

if (length(missing_columns) > 0) {
  stop(
    "Missing required columns: ",
    paste(missing_columns, collapse = ", ")
  )
}

soil_O <- soil %>%
  filter(
    Niche == "Original",
    Treatment %in% treatment_levels
  ) %>%
  mutate(
    Treatment = factor(
      Treatment,
      levels = treatment_levels
    )
  )

if (nrow(soil_O) == 0) {
  stop(
    "No Original soil samples were found for CK, M, and NPK."
  )
}

if (!is.numeric(soil_O$EMF)) {
  stop("EMF must be numeric.")
}

if (!is.numeric(soil_O$pH)) {
  stop("pH must be numeric.")
}

message("Original soil sample numbers:")

print(
  soil_O %>%
    count(Treatment, .drop = FALSE)
)

# =============================================================================
# 6. Calculate descriptive statistics and Tukey significance letters
# =============================================================================

compute_boxplot_statistics <- function(data, variable) {
  
  analysis_data <- data %>%
    select(
      Treatment,
      all_of(variable)
    ) %>%
    rename(
      Value = all_of(variable)
    ) %>%
    filter(
      !is.na(Treatment),
      is.finite(Value)
    )
  
  sample_sizes <- analysis_data %>%
    count(
      Treatment,
      .drop = FALSE
    )
  
  if (any(sample_sizes$n < 2)) {
    stop(
      "Variable ", variable,
      " has fewer than two valid observations ",
      "in at least one treatment."
    )
  }
  
  # Descriptive statistics
  descriptive <- analysis_data %>%
    group_by(Treatment) %>%
    summarise(
      n = n(),
      mean = mean(Value),
      sd = sd(Value),
      se = sd / sqrt(n),
      median = median(Value),
      q1 = quantile(Value, 0.25),
      q3 = quantile(Value, 0.75),
      minimum = min(Value),
      maximum = max(Value),
      .groups = "drop"
    )
  
  # One-way ANOVA
  model <- aov(
    Value ~ Treatment,
    data = analysis_data
  )
  
  anova_table <- summary(model)[[1]]
  
  anova_result <- tibble(
    Variable = variable,
    Test = "One-way ANOVA",
    F_value = anova_table["Treatment", "F value"],
    Df_treatment = anova_table["Treatment", "Df"],
    Df_residual = anova_table["Residuals", "Df"],
    P_value = anova_table["Treatment", "Pr(>F)"]
  )
  
  # Tukey HSD significance grouping
  hsd <- agricolae::HSD.test(
    model,
    trt = "Treatment",
    group = TRUE,
    alpha = 0.05,
    console = FALSE
  )
  
  if ("groups" %in% names(hsd$groups)) {
    letter_column <- "groups"
  } else {
    letter_column <- names(hsd$groups)[ncol(hsd$groups)]
  }
  
  letters_data <- tibble(
    Treatment = rownames(hsd$groups),
    sig = as.character(
      hsd$groups[[letter_column]]
    )
  ) %>%
    mutate(
      Treatment = factor(
        Treatment,
        levels = treatment_levels
      )
    )
  
  descriptive <- descriptive %>%
    left_join(
      letters_data,
      by = "Treatment"
    ) %>%
    mutate(
      Variable = variable,
      .before = 1
    ) %>%
    arrange(Treatment)
  
  list(
    descriptive = descriptive,
    anova = anova_result,
    analysis_data = analysis_data
  )
}

emf_results <- compute_boxplot_statistics(
  data = soil_O,
  variable = "EMF"
)

ph_results <- compute_boxplot_statistics(
  data = soil_O,
  variable = "pH"
)

# =============================================================================
# 7. Drawing function
# =============================================================================

plot_single_boxplot <- function(
    data,
    statistics,
    variable,
    y_label,
    plot_title = NULL
) {
  
  plot_data <- data %>%
    select(
      Treatment,
      all_of(variable)
    ) %>%
    rename(
      Value = all_of(variable)
    ) %>%
    filter(
      !is.na(Treatment),
      is.finite(Value)
    ) %>%
    mutate(
      Treatment = factor(
        Treatment,
        levels = treatment_levels
      )
    )
  
  overall_min <- min(
    plot_data$Value,
    na.rm = TRUE
  )
  
  overall_max <- max(
    plot_data$Value,
    na.rm = TRUE
  )
  
  overall_range <- overall_max - overall_min
  
  if (!is.finite(overall_range) || overall_range == 0) {
    overall_range <- max(
      abs(overall_max),
      1
    )
  }
  
  # Set one label height per treatment.
  label_data <- plot_data %>%
    group_by(Treatment) %>%
    summarise(
      max_value = max(
        Value,
        na.rm = TRUE
      ),
      .groups = "drop"
    ) %>%
    left_join(
      statistics %>%
        select(
          Treatment,
          sig
        ),
      by = "Treatment"
    ) %>%
    mutate(
      label_y = max_value + overall_range * 0.08
    )
  
  p <- ggplot(
    plot_data,
    aes(
      x = Treatment,
      y = Value
    )
  ) +
    # Boxplots use treatment-colored outlines without fill.
    geom_boxplot(
      aes(color = Treatment),
      width = 0.60,
      linewidth = base_linewidth,
      fill = NA,
      outlier.shape = NA
    ) +
    # Raw observations
    geom_jitter(
      aes(color = Treatment),
      width = 0.06,
      height = 0,
      size = 1.5,
      alpha = 1,
      show.legend = FALSE
    ) +
    # Tukey HSD letters
    geom_text(
      data = label_data,
      aes(
        x = Treatment,
        y = label_y,
        label = sig
      ),
      inherit.aes = FALSE,
      family = base_font_family,
      size = base_font_size / ggplot2::.pt,
      color = "black",
      vjust = 0
    ) +
    scale_color_manual(
      values = colors,
      breaks = treatment_levels,
      drop = FALSE
    ) +
    scale_y_continuous(
      expand = expansion(
        mult = c(0.04, 0.18)
      )
    ) +
    labs(
      x = NULL,
      y = y_label,
      title = plot_title
    ) +
    theme_classic(
      base_size = base_font_size,
      base_family = base_font_family
    ) +
    theme(
      panel.border = element_rect(
        color = "black",
        fill = NA,
        linewidth = base_linewidth
      ),
      axis.line = element_blank(),
      plot.title = element_text(
        size = base_font_size,
        hjust = 0.5,
        color = "black",
        face = "plain",
        margin = margin(
          b = 3,
          unit = "pt"
        )
      ),
      axis.text.x = element_text(
        angle = 0,
        vjust = 0.5,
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
        size = base_font_size,
        margin = margin(
          r = 3,
          unit = "pt"
        )
      ),
      axis.title.x = element_blank(),
      axis.ticks = element_line(
        color = "black",
        linewidth = base_linewidth
      ),
      axis.ticks.length = grid::unit(
        1.5,
        "pt"
      ),
      plot.margin = margin(
        4, 4, 4, 4,
        unit = "pt"
      ),
      legend.position = "none",
      text = element_text(
        family = base_font_family,
        size = base_font_size
      )
    )
  
  return(p)
}

# =============================================================================
# 8. Draw EMF and pH boxplots
# =============================================================================

p_EMF_boxplot <- plot_single_boxplot(
  data = soil_O,
  statistics = emf_results$descriptive,
  variable = "EMF",
  y_label = "Ecosystem multifunctionality",
  plot_title = NULL
)

p_pH_boxplot <- plot_single_boxplot(
  data = soil_O,
  statistics = ph_results$descriptive,
  variable = "pH",
  y_label = "pH",
  plot_title = NULL
)

print(p_EMF_boxplot)
print(p_pH_boxplot)

# =============================================================================
# 9. Save statistical results
# =============================================================================

descriptive_statistics <- bind_rows(
  emf_results$descriptive,
  ph_results$descriptive
)

anova_statistics <- bind_rows(
  emf_results$anova,
  ph_results$anova
)

write_csv(
  descriptive_statistics,
  file.path(
    results_dir,
    "Fig1_Boxplot_EMF_pH_descriptive_statistics.csv"
  )
)

write_csv(
  anova_statistics,
  file.path(
    results_dir,
    "Fig1_Boxplot_EMF_pH_ANOVA_statistics.csv"
  )
)

# =============================================================================
# 10. Save EMF boxplot
# =============================================================================

ggsave(
  filename = file.path(
    results_dir,
    "Fig1_Boxplot_EMF.pdf"
  ),
  plot = p_EMF_boxplot,
  device = cairo_pdf,
  width = 30,
  height = 40,
  units = "mm"
)

ggsave(
  filename = file.path(
    results_dir,
    "Fig1_Boxplot_EMF.png"
  ),
  plot = p_EMF_boxplot,
  width = 30,
  height = 40,
  units = "mm",
  dpi = 300,
  bg = "white"
)

# =============================================================================
# 11. Save pH boxplot
# =============================================================================

ggsave(
  filename = file.path(
    results_dir,
    "Fig1_Boxplot_pH.pdf"
  ),
  plot = p_pH_boxplot,
  device = cairo_pdf,
  width = 30,
  height = 40,
  units = "mm"
)

ggsave(
  filename = file.path(
    results_dir,
    "Fig1_Boxplot_pH.png"
  ),
  plot = p_pH_boxplot,
  width = 30,
  height = 40,
  units = "mm",
  dpi = 300,
  bg = "white"
)

message(
  paste0(
    "\n=== EMF and pH boxplots saved ===\n",
    "Font: sans, 6 pt\n",
    "Line width: 0.1\n",
    "Image size: 45 mm x 40 mm\n",
    "PNG resolution: 300 dpi\n",
    "Output directory: ",
    normalizePath(results_dir),
    "\n"
  )
)

