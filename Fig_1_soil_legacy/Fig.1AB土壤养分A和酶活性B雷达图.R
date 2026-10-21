# =============================================================================
# Original soil nutrient and enzyme activity radar plots
#
# Input:
#   00_RawData/SoilProperties/土壤性质.csv
#
# Outputs:
#   Fig1_Radar_soil_nutrients.pdf/png
#   Fig1_Radar_enzyme_activities.pdf/png
#   Fig1_Radar_nutrients_and_enzymes_combined.pdf/png
#
# Style:
#   Font: sans, plain, 6 pt
#   Line width: 0.1 pt
#   Treatment order: CK, M, NPK
# =============================================================================

library(readr)
library(dplyr)
library(tidyr)
library(agricolae)
library(ggiraphExtra)
library(ggplot2)
library(patchwork)

# =============================================================================
# 1. Paths
# =============================================================================

setwd("E:/施肥类型的遗留效应")

soil_file <- "00_RawData/SoilProperties/土壤性质.csv"
output_dir <- "08_Figures/Fig_1_soil_legacy"

if (!file.exists(soil_file)) {
  stop("Input file does not exist: ", soil_file)
}

if (!dir.exists(output_dir)) {
  dir.create(
    output_dir,
    recursive = TRUE
  )
}

# =============================================================================
# 2. Global settings
# =============================================================================

treatment_levels <- c("CK", "M", "NPK")

treat_colors <- c(
  "CK"  = "#3162A0",
  "M"   = "#3FBDA7",
  "NPK" = "#F08080"
)

base_font_family <- "sans"
base_font_size_pt <- 6

# ggplot2 linewidth is expressed approximately in mm.
# Convert the requested 0.1 pt to mm.
line_width_pt <- 0.1
line_width_mm <- line_width_pt / 2.83465

set.seed(20260825)

# =============================================================================
# 3. Variables and radar-axis labels
# =============================================================================

# 3a. Soil nutrient variables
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

# 3b. Enzyme activity variables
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

all_variables <- c(
  nutrient_vars,
  enzyme_vars
)

# =============================================================================
# 4. Read and filter Original soil data
# =============================================================================

soil <- read_csv(
  soil_file,
  show_col_types = FALSE
)

required_columns <- c(
  "Niche",
  "Treatment",
  all_variables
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

# Check that all variables are numeric.
non_numeric_variables <- all_variables[
  !vapply(
    soil_O[all_variables],
    is.numeric,
    logical(1)
  )
]

if (length(non_numeric_variables) > 0) {
  stop(
    "The following variables are not numeric: ",
    paste(non_numeric_variables, collapse = ", ")
  )
}

sample_number <- soil_O %>%
  count(
    Treatment,
    .drop = FALSE
  )

print(sample_number)

if (any(sample_number$n < 2)) {
  stop(
    "At least one treatment has fewer than two Original soil samples."
  )
}

# =============================================================================
# 5. Calculate means, standard errors, ANOVA, and Tukey HSD letters
# =============================================================================

compute_statistics <- function(data, variable) {
  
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
    ) %>%
    droplevels()
  
  valid_n <- analysis_data %>%
    count(
      Treatment,
      .drop = FALSE
    )
  
  if (
    nrow(valid_n) != length(treatment_levels) ||
    any(valid_n$n < 2)
  ) {
    stop(
      "Variable ", variable,
      " has fewer than two valid observations in at least one treatment."
    )
  }
  
  summary_data <- analysis_data %>%
    group_by(Treatment) %>%
    summarise(
      n = n(),
      mean = mean(Value),
      sd = sd(Value),
      se = sd / sqrt(n),
      .groups = "drop"
    )
  
  model <- aov(
    Value ~ Treatment,
    data = analysis_data
  )
  
  anova_table <- summary(model)[[1]]
  
  anova_result <- tibble(
    Variable = variable,
    F_value = unname(
      anova_table["Treatment", "F value"]
    ),
    Df_treatment = unname(
      anova_table["Treatment", "Df"]
    ),
    Df_residual = unname(
      anova_table["Residuals", "Df"]
    ),
    P_value = unname(
      anova_table["Treatment", "Pr(>F)"]
    )
  )
  
  hsd <- agricolae::HSD.test(
    model,
    trt = "Treatment",
    group = TRUE,
    alpha = 0.05,
    console = FALSE
  )
  
  if ("groups" %in% colnames(hsd$groups)) {
    letter_column <- "groups"
  } else {
    letter_column <- colnames(hsd$groups)[
      ncol(hsd$groups)
    ]
  }
  
  tukey_groups <- tibble(
    Treatment = rownames(hsd$groups),
    groups = as.character(
      hsd$groups[[letter_column]]
    )
  ) %>%
    mutate(
      Treatment = factor(
        Treatment,
        levels = treatment_levels
      )
    )
  
  summary_data <- summary_data %>%
    left_join(
      tukey_groups,
      by = "Treatment"
    ) %>%
    mutate(
      Variable = variable,
      .before = 1
    ) %>%
    arrange(Treatment)
  
  list(
    summary = summary_data,
    anova = anova_result
  )
}

all_statistics <- lapply(
  all_variables,
  function(variable) {
    compute_statistics(
      soil_O,
      variable
    )
  }
)

names(all_statistics) <- all_variables

summary_statistics <- bind_rows(
  lapply(
    all_statistics,
    `[[`,
    "summary"
  )
)

anova_statistics <- bind_rows(
  lapply(
    all_statistics,
    `[[`,
    "anova"
  )
)

# Determine whether at least one significant Tukey HSD difference exists.
# If compact-letter displays differ among treatments, the axis receives "*".
significance_table <- summary_statistics %>%
  group_by(Variable) %>%
  summarise(
    significant = n_distinct(groups) > 1,
    Tukey_groups = paste(
      paste0(
        as.character(Treatment),
        "=",
        groups
      ),
      collapse = "; "
    ),
    .groups = "drop"
  ) %>%
  left_join(
    anova_statistics,
    by = "Variable"
  )

# Save the statistical results used by the radar plots.
write_csv(
  summary_statistics,
  file.path(
    output_dir,
    "Fig1_Radar_summary_statistics.csv"
  )
)

write_csv(
  significance_table,
  file.path(
    output_dir,
    "Fig1_Radar_ANOVA_Tukey_statistics.csv"
  )
)

# =============================================================================
# 6. Prepare radar data
# =============================================================================

prepare_radar_data <- function(
    summary_data,
    variables,
    variable_labels
) {
  
  selected_data <- summary_data %>%
    filter(
      Variable %in% variables
    ) %>%
    mutate(
      Variable = factor(
        Variable,
        levels = variables
      )
    )
  
  # Convert treatment means to a Treatment x Variable matrix.
  wide_data <- selected_data %>%
    select(
      Treatment,
      Variable,
      mean
    ) %>%
    pivot_wider(
      names_from = Variable,
      values_from = mean
    ) %>%
    arrange(
      factor(
        Treatment,
        levels = treatment_levels
      )
    )
  
  # Ensure that radar axes follow the requested variable order.
  wide_data <- wide_data %>%
    select(
      Treatment,
      all_of(variables)
    )
  
  value_matrix <- as.matrix(
    wide_data[, variables, drop = FALSE]
  )
  
  rownames(value_matrix) <- as.character(
    wide_data$Treatment
  )
  
  # Scale the three treatment means independently for each variable.
  # The largest treatment mean for each variable becomes 1.
  scale_to_maximum <- function(x) {
    
    if (all(is.na(x))) {
      return(
        rep(NA_real_, length(x))
      )
    }
    
    variable_maximum <- max(
      x,
      na.rm = TRUE
    )
    
    if (
      !is.finite(variable_maximum) ||
      variable_maximum == 0
    ) {
      return(
        rep(0, length(x))
      )
    }
    
    x / variable_maximum
  }
  
  scaled_matrix <- apply(
    value_matrix,
    2,
    scale_to_maximum
  )
  
  # Preserve matrix dimensions when there is only one variable.
  if (is.null(dim(scaled_matrix))) {
    scaled_matrix <- matrix(
      scaled_matrix,
      ncol = length(variables),
      dimnames = list(
        rownames(value_matrix),
        variables
      )
    )
  }
  
  radar_data <- as.data.frame(
    scaled_matrix,
    check.names = FALSE
  )
  
  radar_data$Treatment <- rownames(
    scaled_matrix
  )
  
  radar_data <- radar_data %>%
    select(
      Treatment,
      all_of(variables)
    ) %>%
    mutate(
      Treatment = factor(
        Treatment,
        levels = treatment_levels
      )
    )
  
  # Add "*" to labels if Tukey HSD detected treatment differences.
  significance_vector <- significance_table %>%
    filter(
      Variable %in% variables
    ) %>%
    select(
      Variable,
      significant
    ) %>%
    tibble::deframe()
  
  display_labels <- vapply(
    variables,
    function(variable) {
      
      label <- unname(
        variable_labels[[variable]]
      )
      
      is_significant <- significance_vector[[variable]]
      
      if (
        !is.null(is_significant) &&
        !is.na(is_significant) &&
        is_significant
      ) {
        label <- paste0(
          label,
          " *"
        )
      }
      
      label
    },
    character(1)
  )
  
  names(radar_data)[
    match(
      variables,
      names(radar_data)
    )
  ] <- display_labels
  
  radar_data
}

nutrient_radar_data <- prepare_radar_data(
  summary_data = summary_statistics,
  variables = nutrient_vars,
  variable_labels = nutrient_labels
)

enzyme_radar_data <- prepare_radar_data(
  summary_data = summary_statistics,
  variables = enzyme_vars,
  variable_labels = enzyme_labels
)

# Save normalized values used in plotting.
write_csv(
  nutrient_radar_data,
  file.path(
    output_dir,
    "Fig1_Radar_soil_nutrients_scaled_data.csv"
  )
)

write_csv(
  enzyme_radar_data,
  file.path(
    output_dir,
    "Fig1_Radar_enzyme_activities_scaled_data.csv"
  )
)

# =============================================================================
# 7. Radar drawing function
# =============================================================================

plot_radar_overlay <- function(
    radar_data,
    plot_title
) {
  
  radar_data$Treatment <- factor(
    radar_data$Treatment,
    levels = treatment_levels
  )
  
  p <- ggiraphExtra::ggRadar(
    data = radar_data,
    aes(
      color = Treatment,
      fill = Treatment
    ),
    rescale = FALSE,
    legend.position = "bottom",
    size = line_width_mm,
    alpha = 0.30
  )
  # ---------- 调整轴上点的大小 ----------
  # 找出所有点图层（通常只有一个）
  point_layer_index <- which(sapply(p$layers, function(layer) inherits(layer$geom, "GeomPoint")))
  if (length(point_layer_index) > 0) {
    # 将点大小设置为 2（单位：mm，或其他数值，可自行调整）
    p$layers[[point_layer_index]]$aes_params$size <- 1
  }
  # ------------------------------------
  p +
    scale_fill_manual(
      values = treat_colors,
      breaks = treatment_levels,
      drop = FALSE
    ) +
    scale_color_manual(
      values = treat_colors,
      breaks = treatment_levels,
      drop = FALSE
    ) +
    scale_y_continuous(
      limits = c(0, 1),
      breaks = c(0.25, 0.50, 0.75, 1.00),
      expand = c(0, 0)
    ) +
    labs(
      title = plot_title,
      color = NULL,
      fill = NULL
    ) +
    theme_bw(
      base_size = base_font_size_pt,
      base_family = base_font_family
    ) +
    theme(
      panel.background = element_blank(),
      
      panel.border = element_rect(
        linewidth = line_width_mm,
        color = "black",
        fill = NA
      ),
      
      panel.grid.major = element_line(
        linewidth = line_width_mm,
        color = "grey75"
      ),
      
      panel.grid.minor = element_blank(),
      
      axis.line = element_blank(),
      
      axis.text = element_text(
        family = base_font_family,
        face = "plain",
        size = base_font_size_pt,
        color = "grey30"
      ),
      
      axis.text.y = element_blank(),
      
      axis.title = element_blank(),
      
      axis.ticks = element_blank(),
      
      plot.title = element_text(
        family = base_font_family,
        face = "plain",
        size = base_font_size_pt,
        hjust = 0.5,
        color = "black",
        margin = margin(
          b = 2,
          unit = "pt"
        )
      ),
      
      legend.position = "bottom",
      
      legend.title = element_blank(),
      
      legend.text = element_text(
        family = base_font_family,
        face = "plain",
        size = base_font_size_pt,
        color = "black"
      ),
      
      legend.key.size = grid::unit(
        7,
        "pt"
      ),
      
      legend.spacing.x = grid::unit(
        2,
        "pt"
      ),
      
      plot.margin = margin(
        1, 1, 1, 1,
        unit = "pt"
      ),
      
      text = element_text(
        family = base_font_family,
        face = "plain",
        size = base_font_size_pt
      )
    )
}

# =============================================================================
# 8. Draw radar plots
# =============================================================================

p_nutrient_radar <- plot_radar_overlay(
  radar_data = nutrient_radar_data,
  plot_title = "Soil nutrients"
)

p_enzyme_radar <- plot_radar_overlay(
  radar_data = enzyme_radar_data,
  plot_title = "Enzyme activities"
)

print(p_nutrient_radar)
print(p_enzyme_radar)

# Optional combined figure.
p_radar_combined <- p_nutrient_radar +
  p_enzyme_radar +
  patchwork::plot_layout(
    widths = c(1, 1)
  )

print(p_radar_combined)

# =============================================================================
# 9. Save soil nutrient radar plot
# =============================================================================

ggsave(
  filename = file.path(
    output_dir,
    "Fig1_Radar_soil_nutrients.pdf"
  ),
  plot = p_nutrient_radar,
  device = cairo_pdf,
  width = 50,
  height = 50,
  units = "mm"
)

ggsave(
  filename = file.path(
    output_dir,
    "Fig1_Radar_soil_nutrients.png"
  ),
  plot = p_nutrient_radar,
  width = 50,
  height = 50,
  units = "mm",
  dpi = 300,
  bg = "white"
)

# =============================================================================
# 10. Save enzyme activity radar plot
# =============================================================================

ggsave(
  filename = file.path(
    output_dir,
    "Fig1_Radar_enzyme_activities.pdf"
  ),
  plot = p_enzyme_radar,
  device = cairo_pdf,
  width = 50,
  height = 50,
  units = "mm"
)

ggsave(
  filename = file.path(
    output_dir,
    "Fig1_Radar_enzyme_activities.png"
  ),
  plot = p_enzyme_radar,
  width = 50,
  height = 50,
  units = "mm",
  dpi = 300,
  bg = "white"
)

# =============================================================================
# 11. Save combined radar plot
# =============================================================================

ggsave(
  filename = file.path(
    output_dir,
    "Fig1_Radar_nutrients_and_enzymes_combined.pdf"
  ),
  plot = p_radar_combined,
  device = cairo_pdf,
  width = 100,
  height = 50,
  units = "mm"
)

ggsave(
  filename = file.path(
    output_dir,
    "Fig1_Radar_nutrients_and_enzymes_combined.png"
  ),
  plot = p_radar_combined,
  width = 100,
  height = 50,
  units = "mm",
  dpi = 300,
  bg = "white"
)

message(
  paste0(
    "\n=== Radar plots saved successfully ===\n",
    "Font: sans, plain, 6 pt\n",
    "Line width: 0.1 pt (",
    round(line_width_mm, 4),
    " mm)\n",
    "PNG resolution: 300 dpi\n",
    "Output directory: ",
    normalizePath(output_dir),
    "\n"
  )
)
