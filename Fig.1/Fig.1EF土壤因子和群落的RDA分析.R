## ============================================================
## Soil-environment RDA analysis
##
## Communities:
##   1. Rhizobia
##   2. AMF
##
## Niche:
##   Original
##
## Main workflow:
##   Environmental-variable standardization
##   -> Pearson correlation prefilter
##   -> iterative VIF filtering
##   -> Hellinger transformation
##   -> RDA
##   -> permutation tests
##   -> BH adjustment of marginal-test P values
## ============================================================


## ------------------------------------------------------------
## 1. Working directory
## ------------------------------------------------------------

# 2. Set project directory
setwd("E:/Github/Soil legacy effect/")



## ------------------------------------------------------------
## 2. Required packages
## ------------------------------------------------------------

required_packages <- c(
  "vegan",
  "ggplot2",
  "ggrepel"
)

missing_packages <- required_packages[
  !vapply(
    required_packages,
    requireNamespace,
    logical(1),
    quietly = TRUE
  )
]

if (length(missing_packages) > 0) {
  install.packages(
    missing_packages,
    repos = "https://cloud.r-project.org"
  )
}

suppressPackageStartupMessages({
  library(vegan)
  library(ggplot2)
  library(ggrepel)
})


## ------------------------------------------------------------
## 3. Input files
## ------------------------------------------------------------

asv_files <- list(
  Bacteria = "RawData/ASV_tables/Bacteria_ASV.csv",
  AMF = "RawData/ASV_tables/AMF_ASV.csv",
  Rhizobia = "RawData/ASV_tables/Rhizobia_ASV.csv"
)

metadata_file <- "RawData/Metadata/group.csv"

soil_file <- "RawData/SoilProperties/SoilProperties.csv"


## ------------------------------------------------------------
## 4. Output directory
## ------------------------------------------------------------
output_dir <- "Fig.1/Fig.1EF_RDA"
dir.create(
  output_dir,
  recursive = TRUE,
  showWarnings = FALSE
)


## ------------------------------------------------------------
## 5. Global analysis settings
## ------------------------------------------------------------

## 置换检验次数
n_perm <- 9999

## 固定随机种子
rda_seed <- 123

## 最低样品数，与旧版脚本一致
rda_min_samples <- 9L

## 最终要求所有环境变量VIF严格小于10
rda_vif_threshold <- 10

## 成对相关性预筛选阈值
## 当两个变量的|r| >= 0.90时，
## 删除与其余变量平均绝对相关性更高的变量
rda_cor_threshold <- 0.90

## 边际效应P值校正方法
## BH即Benjamini-Hochberg FDR校正
marginal_p_adjust_method <- "BH"



## ------------------------------------------------------------
## 6. RDA analysis plan
## ------------------------------------------------------------

rda_plan <- list(
  Rhizobia = "Original",
  AMF = "Original"
)

## 如果以后需要增加其他分析，可修改为：
##
## rda_plan <- list(
##   Rhizobia = c("Original", "Nodule"),
##   AMF = c(
##     "Original",
##     "Rootzone",
##     "Rhizosphere",
##     "Root"
##   )
## )


## ------------------------------------------------------------
## 7. Candidate soil environmental variables
## ------------------------------------------------------------

## 根据soil实际列名定义全部候选环境变量
soil_vars <- c(
  "TN",
  "NH4_N",
  "NO3_N",
  "MBN",
  "TC",
  "OM",
  "MBC",
  "TP",
  "AP",
  "TK",
  "AK",
  "pH",
  "APP",
  "LAP",
  "NAG",
  "Urease",
  "BG",
  "CBH",
  "BX",
  "AKP",
  "EMF"
)


## ------------------------------------------------------------
## 8. Check input files
## ------------------------------------------------------------

input_files <- c(
  metadata_file,
  soil_file,
  unlist(
    asv_files,
    use.names = FALSE
  )
)

missing_files <- input_files[
  !file.exists(input_files)
]

if (length(missing_files) > 0) {
  stop(
    "以下输入文件不存在：\n",
    paste(
      missing_files,
      collapse = "\n"
    )
  )
}


## ------------------------------------------------------------
## 9. Read metadata
## ------------------------------------------------------------

metadata_raw <- read.csv(
  metadata_file,
  header = TRUE,
  row.names = 1,
  check.names = FALSE,
  stringsAsFactors = FALSE
)

required_metadata_columns <- c(
  "Niche",
  "treatment",
  "group"
)

missing_metadata_columns <- setdiff(
  required_metadata_columns,
  colnames(metadata_raw)
)

if (length(missing_metadata_columns) > 0) {
  stop(
    "metadata中缺少以下列：",
    paste(
      missing_metadata_columns,
      collapse = ", "
    )
  )
}

meta <- data.frame(
  SampleID = trimws(rownames(metadata_raw)),
  Niche = trimws(
    as.character(metadata_raw$Niche)
  ),
  Treatment = trimws(
    as.character(metadata_raw$treatment)
  ),
  Group = trimws(
    as.character(metadata_raw$group)
  ),
  stringsAsFactors = FALSE,
  check.names = FALSE
)

if (anyNA(meta$SampleID) || any(meta$SampleID == "")) {
  stop("metadata中存在缺失或空白样品编号。")
}

if (anyDuplicated(meta$SampleID) > 0) {
  duplicated_ids <- unique(
    meta$SampleID[
      duplicated(meta$SampleID)
    ]
  )
  
  stop(
    "metadata中存在重复样品编号：",
    paste(
      duplicated_ids,
      collapse = ", "
    )
  )
}

rownames(meta) <- meta$SampleID

message(
  "Metadata读取完成：",
  nrow(meta),
  "个样品。"
)

message(
  "Niche：",
  paste(
    unique(meta$Niche),
    collapse = ", "
  )
)

message(
  "Treatment：",
  paste(
    unique(meta$Treatment),
    collapse = ", "
  )
)


## ------------------------------------------------------------
## 10. Read soil properties
## ------------------------------------------------------------

soil_raw <- read.csv(
  soil_file,
  header = TRUE,
  row.names = 1,
  check.names = FALSE,
  stringsAsFactors = FALSE
)

soil <- data.frame(
  SampleID = trimws(rownames(soil_raw)),
  soil_raw,
  check.names = FALSE,
  stringsAsFactors = FALSE
)

if (anyNA(soil$SampleID) || any(soil$SampleID == "")) {
  stop("soil中存在缺失或空白样品编号。")
}

if (anyDuplicated(soil$SampleID) > 0) {
  duplicated_ids <- unique(
    soil$SampleID[
      duplicated(soil$SampleID)
    ]
  )
  
  stop(
    "soil中存在重复样品编号：",
    paste(
      duplicated_ids,
      collapse = ", "
    )
  )
}

rownames(soil) <- soil$SampleID

missing_soil_vars <- setdiff(
  soil_vars,
  colnames(soil)
)

if (length(missing_soil_vars) > 0) {
  stop(
    "soil中缺少以下候选环境变量：",
    paste(
      missing_soil_vars,
      collapse = ", "
    )
  )
}

message(
  "Soil properties读取完成：",
  nrow(soil),
  "个样品，",
  length(soil_vars),
  "个候选环境变量。"
)


## ------------------------------------------------------------
## 11. Read and transpose ASV tables
## ------------------------------------------------------------

## 原始ASV表：
##   行 = ASV
##   列 = SampleID
##
## 转置后：
##   行 = SampleID
##   列 = ASV

read_asv_table <- function(
    file,
    community_name
) {
  
  x <- read.csv(
    file,
    header = TRUE,
    row.names = 1,
    check.names = FALSE,
    stringsAsFactors = FALSE
  )
  
  if (anyDuplicated(rownames(x)) > 0) {
    stop(
      community_name,
      " ASV表中存在重复ASV编号。"
    )
  }
  
  nonnumeric_columns <- colnames(x)[
    !vapply(
      x,
      is.numeric,
      logical(1)
    )
  ]
  
  if (length(nonnumeric_columns) > 0) {
    stop(
      community_name,
      " ASV表中存在非数值型样品列：",
      paste(
        nonnumeric_columns,
        collapse = ", "
      )
    )
  }
  
  community_matrix <- as.data.frame(
    t(as.matrix(x)),
    check.names = FALSE
  )
  
  rownames(community_matrix) <- trimws(
    rownames(community_matrix)
  )
  
  if (anyDuplicated(rownames(community_matrix)) > 0) {
    stop(
      community_name,
      " ASV表中存在重复样品编号。"
    )
  }
  
  message(
    community_name,
    " ASV表读取完成：",
    nrow(community_matrix),
    "个样品，",
    ncol(community_matrix),
    "个ASV。"
  )
  
  community_matrix
}


asv_tables <- list(
  Bacteria = read_asv_table(
    asv_files$Bacteria,
    "Bacteria"
  ),
  AMF = read_asv_table(
    asv_files$AMF,
    "AMF"
  ),
  Rhizobia = read_asv_table(
    asv_files$Rhizobia,
    "Rhizobia"
  )
)


## ------------------------------------------------------------
## 12. General helper functions
## ------------------------------------------------------------

safe_file_name <- function(x) {
  gsub(
    "[^A-Za-z0-9_-]+",
    "_",
    x
  )
}


format_p_value <- function(p) {
  
  if (length(p) == 0 || is.na(p)) {
    return("NA")
  }
  
  if (p < 0.001) {
    return("<0.001")
  }
  
  formatC(
    p,
    format = "f",
    digits = 3
  )
}


significance_symbol <- function(p) {
  
  if (length(p) == 0 || is.na(p)) {
    return(NA_character_)
  }
  
  if (p < 0.001) {
    return("***")
  }
  
  if (p < 0.01) {
    return("**")
  }
  
  if (p < 0.05) {
    return("*")
  }
  
  if (p < 0.10) {
    return(".")
  }
  
  "ns"
}


## 将anova.cca结果整理为数据框
anova_cca_to_table <- function(
    x,
    term_column = "Term"
) {
  
  x_df <- as.data.frame(
    x,
    check.names = FALSE
  )
  
  term_names <- rownames(x_df)
  
  get_column <- function(column_name) {
    
    if (column_name %in% colnames(x_df)) {
      return(x_df[[column_name]])
    }
    
    rep(
      NA_real_,
      nrow(x_df)
    )
  }
  
  variance_value <- if (
    "Variance" %in% colnames(x_df)
  ) {
    x_df[["Variance"]]
  } else if (
    "ChiSquare" %in% colnames(x_df)
  ) {
    x_df[["ChiSquare"]]
  } else {
    rep(
      NA_real_,
      nrow(x_df)
    )
  }
  
  result <- data.frame(
    Term = term_names,
    Df = get_column("Df"),
    Variance = variance_value,
    F_value = get_column("F"),
    P_raw = get_column("Pr(>F)"),
    stringsAsFactors = FALSE,
    check.names = FALSE
  )
  
  colnames(result)[1] <- term_column
  
  rownames(result) <- NULL
  
  result
}


## ------------------------------------------------------------
## 13. Calculate VIF using linear models
## ------------------------------------------------------------

## 对每个环境变量，使用其他所有环境变量进行线性回归：
##
## VIF = 1 / (1 - R2)

calculate_vif_lm <- function(env) {
  
  env <- as.data.frame(
    env,
    check.names = FALSE
  )
  
  if (ncol(env) == 0) {
    return(numeric(0))
  }
  
  if (ncol(env) == 1) {
    
    vif_value <- 1
    
    names(vif_value) <- colnames(env)
    
    return(vif_value)
  }
  
  vif_values <- vapply(
    X = colnames(env),
    FUN = function(target_var) {
      
      other_vars <- setdiff(
        colnames(env),
        target_var
      )
      
      vif_formula <- reformulate(
        termlabels = other_vars,
        response = target_var
      )
      
      vif_fit <- lm(
        formula = vif_formula,
        data = env
      )
      
      r_squared <- summary(
        vif_fit
      )$r.squared
      
      ## 完全共线、近似完全共线或模型饱和时记为Inf
      if (
        !is.finite(r_squared) ||
        r_squared >=
        1 - sqrt(.Machine$double.eps)
      ) {
        return(Inf)
      }
      
      1 / (1 - r_squared)
    },
    FUN.VALUE = numeric(1)
  )
  
  vif_values
}


## ------------------------------------------------------------
## 14. Correlation prefilter and iterative VIF selection
## ------------------------------------------------------------

select_vif <- function(
    env,
    threshold = 10,
    cor_threshold = 0.90,
    verbose = TRUE
) {
  
  env <- as.data.frame(
    env,
    check.names = FALSE
  )
  
  if (ncol(env) == 0) {
    return(
      list(
        selected = character(0),
        final_vif = numeric(0),
        history = data.frame()
      )
    )
  }
  
  keep <- colnames(env)
  
  removal_history <- data.frame(
    Step = integer(0),
    Stage = character(0),
    Variable_removed = character(0),
    Statistic = numeric(0),
    Reason = character(0),
    stringsAsFactors = FALSE
  )
  
  step_number <- 0L
  
  
  ## ----------------------------------------------------------
  ## Stage 1: pairwise-correlation prefilter
  ## ----------------------------------------------------------
  
  repeat {
    
    if (length(keep) <= 1) {
      break
    }
    
    current_env <- env[
      ,
      keep,
      drop = FALSE
    ]
    
    cor_matrix <- abs(
      stats::cor(
        current_env,
        use = "pairwise.complete.obs",
        method = "pearson"
      )
    )
    
    diag(cor_matrix) <- NA_real_
    
    max_correlation <- suppressWarnings(
      max(
        cor_matrix,
        na.rm = TRUE
      )
    )
    
    if (!is.finite(max_correlation)) {
      max_correlation <- 0
    }
    
    ## 防止VIF辅助回归完全饱和
    too_many_variables <-
      ncol(current_env) >=
      nrow(current_env) - 1
    
    high_pairwise_correlation <-
      max_correlation >=
      cor_threshold
    
    if (
      !too_many_variables &&
      !high_pairwise_correlation
    ) {
      break
    }
    
    mean_abs_correlation <- colMeans(
      cor_matrix,
      na.rm = TRUE
    )
    
    max_pair_indices <- which(
      cor_matrix == max_correlation,
      arr.ind = TRUE
    )
    
    if (nrow(max_pair_indices) > 0) {
      
      max_pair_indices <- max_pair_indices[
        1,
        ,
        drop = FALSE
      ]
      
      pair_variables <- unique(
        c(
          rownames(cor_matrix)[
            max_pair_indices[1, 1]
          ],
          colnames(cor_matrix)[
            max_pair_indices[1, 2]
          ]
        )
      )
      
      remove_var <- pair_variables[
        which.max(
          mean_abs_correlation[
            pair_variables
          ]
        )
      ]
      
    } else {
      
      remove_var <- names(
        which.max(
          mean_abs_correlation
        )
      )
    }
    
    step_number <- step_number + 1L
    
    if (too_many_variables) {
      
      removal_reason <- paste0(
        "变量数相对于样品数过多；当前最大|r|=",
        round(
          max_correlation,
          3
        )
      )
      
    } else {
      
      removal_reason <- paste0(
        "最大成对相关性|r|达到",
        round(
          max_correlation,
          3
        )
      )
    }
    
    removal_history <- rbind(
      removal_history,
      data.frame(
        Step = step_number,
        Stage = "Correlation prefilter",
        Variable_removed = remove_var,
        Statistic = max_correlation,
        Reason = removal_reason,
        stringsAsFactors = FALSE
      )
    )
    
    if (verbose) {
      message(
        "相关性预筛选删除变量：",
        remove_var,
        "；最大|r| = ",
        round(
          max_correlation,
          3
        ),
        if (too_many_variables) {
          "；当前变量数量相对于样品数过多"
        } else {
          ""
        }
      )
    }
    
    keep <- setdiff(
      keep,
      remove_var
    )
  }
  
  
  ## ----------------------------------------------------------
  ## Stage 2: iterative VIF filtering
  ## ----------------------------------------------------------
  
  repeat {
    
    if (length(keep) == 0) {
      break
    }
    
    current_env <- env[
      ,
      keep,
      drop = FALSE
    ]
    
    current_vif <- calculate_vif_lm(
      current_env
    )
    
    if (length(current_vif) == 0) {
      break
    }
    
    max_vif <- max(
      current_vif,
      na.rm = TRUE
    )
    
    if (verbose) {
      message(
        "当前环境变量：",
        paste(
          keep,
          collapse = ", "
        ),
        "；最大VIF = ",
        ifelse(
          is.finite(max_vif),
          round(
            max_vif,
            3
          ),
          "Inf"
        )
      )
    }
    
    if (length(keep) <= 1) {
      break
    }
    
    ## 严格要求所有VIF小于threshold
    if (
      is.finite(max_vif) &&
      max_vif < threshold
    ) {
      break
    }
    
    infinite_variables <- names(
      current_vif
    )[
      !is.finite(current_vif)
    ]
    
    if (length(infinite_variables) > 0) {
      
      cor_matrix <- abs(
        stats::cor(
          current_env,
          use = "pairwise.complete.obs",
          method = "pearson"
        )
      )
      
      diag(cor_matrix) <- NA_real_
      
      mean_abs_correlation <- colMeans(
        cor_matrix,
        na.rm = TRUE
      )
      
      remove_var <- infinite_variables[
        which.max(
          mean_abs_correlation[
            infinite_variables
          ]
        )
      ]
      
    } else {
      
      remove_var <- names(
        which.max(
          current_vif
        )
      )
    }
    
    step_number <- step_number + 1L
    
    removal_history <- rbind(
      removal_history,
      data.frame(
        Step = step_number,
        Stage = "VIF filtering",
        Variable_removed = remove_var,
        Statistic = unname(
          current_vif[
            remove_var
          ]
        ),
        Reason = paste0(
          "VIF不低于",
          threshold
        ),
        stringsAsFactors = FALSE
      )
    )
    
    if (verbose) {
      message(
        "VIF筛选删除变量：",
        remove_var,
        "；VIF = ",
        ifelse(
          is.finite(
            current_vif[
              remove_var
            ]
          ),
          round(
            current_vif[
              remove_var
            ],
            3
          ),
          "Inf"
        )
      )
    }
    
    keep <- setdiff(
      keep,
      remove_var
    )
  }
  
  final_env <- env[
    ,
    keep,
    drop = FALSE
  ]
  
  final_vif <- calculate_vif_lm(
    final_env
  )
  
  list(
    selected = keep,
    final_vif = final_vif,
    history = removal_history
  )
}


## ------------------------------------------------------------
## 15. Run one soil-environment RDA
## ------------------------------------------------------------

run_one_rda <- function(
    community_name,
    niche_name,
    asv_mat,
    meta,
    soil_dat,
    soil_vars,
    output_directory
) {
  
  analysis_name <- paste(
    community_name,
    niche_name,
    sep = "_"
  )
  
  file_prefix <- safe_file_name(
    analysis_name
  )
  
  message(
    "\n=================================================="
  )
  
  message(
    "开始RDA分析：",
    analysis_name
  )
  
  message(
    "RDA模型只包含土壤环境变量；",
    "Treatment仅用于绘图着色。"
  )
  
  message(
    "=================================================="
  )
  
  
  ## ----------------------------------------------------------
  ## A. Select and match samples
  ## ----------------------------------------------------------
  
  meta_sub <- meta[
    as.character(meta$Niche) == niche_name,
    ,
    drop = FALSE
  ]
  
  if (nrow(meta_sub) == 0) {
    stop(
      analysis_name,
      "：metadata中不存在Niche = ",
      niche_name,
      "的样品。"
    )
  }
  
  common_ids <- Reduce(
    intersect,
    list(
      as.character(meta_sub$SampleID),
      rownames(asv_mat),
      as.character(soil_dat$SampleID)
    )
  )
  
  ## 按metadata中的样品顺序排列
  common_ids <- as.character(
    meta_sub$SampleID
  )[
    as.character(meta_sub$SampleID) %in%
      common_ids
  ]
  
  if (length(common_ids) < rda_min_samples) {
    stop(
      analysis_name,
      "：匹配样品数为",
      length(common_ids),
      "，少于最低样品数",
      rda_min_samples,
      "。"
    )
  }
  
  meta_sub <- meta_sub[
    match(
      common_ids,
      meta_sub$SampleID
    ),
    ,
    drop = FALSE
  ]
  
  soil_sub <- soil_dat[
    match(
      common_ids,
      soil_dat$SampleID
    ),
    ,
    drop = FALSE
  ]
  
  comm <- asv_mat[
    common_ids,
    ,
    drop = FALSE
  ]
  
  ## 检查三个数据集的样品顺序
  stopifnot(
    identical(
      as.character(meta_sub$SampleID),
      common_ids
    )
  )
  
  stopifnot(
    identical(
      as.character(soil_sub$SampleID),
      common_ids
    )
  )
  
  stopifnot(
    identical(
      rownames(comm),
      common_ids
    )
  )
  
  treatment_counts_initial <- as.data.frame(
    table(
      meta_sub$Treatment,
      useNA = "ifany"
    ),
    stringsAsFactors = FALSE
  )
  
  colnames(treatment_counts_initial) <- c(
    "Treatment",
    "n_samples"
  )
  
  message(
    "\n匹配完成。匹配到的Treatment名称和样品数："
  )
  
  print(
    treatment_counts_initial,
    row.names = FALSE
  )
  
  message(
    "匹配样品总数：",
    length(common_ids)
  )
  
  
  ## ----------------------------------------------------------
  ## B. Prepare environmental variables
  ## ----------------------------------------------------------
  
  ## 使用soil_vars中实际存在的全部候选变量
  candidate_vars <- intersect(
    soil_vars,
    colnames(soil_sub)
  )
  
  missing_candidate_vars <- setdiff(
    soil_vars,
    candidate_vars
  )
  
  if (length(missing_candidate_vars) > 0) {
    message(
      "以下候选环境变量不存在，已跳过：",
      paste(
        missing_candidate_vars,
        collapse = ", "
      )
    )
  }
  
  if (length(candidate_vars) == 0) {
    stop(
      analysis_name,
      "：没有可用的土壤环境变量。"
    )
  }
  
  env_raw <- soil_sub[
    ,
    candidate_vars,
    drop = FALSE
  ]
  
  ## 将候选环境变量转换为数值型
  env_raw[] <- lapply(
    env_raw,
    function(x) {
      suppressWarnings(
        as.numeric(
          as.character(x)
        )
      )
    }
  )
  
  rownames(env_raw) <- common_ids
  
  
  ## ----------------------------------------------------------
  ## C. Missing-value check and sample removal
  ## ----------------------------------------------------------
  
  missing_report <- data.frame(
    Variable = colnames(env_raw),
    Missing_n = vapply(
      env_raw,
      function(x) {
        sum(
          is.na(x) |
            !is.finite(x)
        )
      },
      numeric(1)
    ),
    stringsAsFactors = FALSE
  )
  
  write.csv(
    missing_report,
    file = file.path(
      output_directory,
      paste0(
        file_prefix,
        "_environment_missing_report.csv"
      )
    ),
    row.names = FALSE
  )
  
  ## 将Inf和-Inf也作为缺失值处理
  finite_environment_samples <- apply(
    env_raw,
    1,
    function(x) {
      all(
        is.finite(x)
      )
    }
  )
  
  complete_samples <- complete.cases(
    env_raw
  ) & finite_environment_samples
  
  removed_missing_sample_ids <- rownames(
    env_raw
  )[
    !complete_samples
  ]
  
  if (length(removed_missing_sample_ids) > 0) {
    message(
      "因环境变量缺失或非有限值删除样品数：",
      length(removed_missing_sample_ids)
    )
    
    write.csv(
      data.frame(
        SampleID = removed_missing_sample_ids,
        Removal_reason =
          "Missing or non-finite environmental value",
        stringsAsFactors = FALSE
      ),
      file = file.path(
        output_directory,
        paste0(
          file_prefix,
          "_removed_missing_samples.csv"
        )
      ),
      row.names = FALSE
    )
  } else {
    message(
      "缺失值检查：未发现缺失值。"
    )
  }
  
  meta_sub <- meta_sub[
    complete_samples,
    ,
    drop = FALSE
  ]
  
  soil_sub <- soil_sub[
    complete_samples,
    ,
    drop = FALSE
  ]
  
  env_raw <- env_raw[
    complete_samples,
    ,
    drop = FALSE
  ]
  
  comm <- comm[
    complete_samples,
    ,
    drop = FALSE
  ]
  
  
  ## ----------------------------------------------------------
  ## D. Validate community matrix
  ## ----------------------------------------------------------
  
  comm <- as.data.frame(
    comm,
    check.names = FALSE
  )
  
  if (anyNA(comm)) {
    stop(
      analysis_name,
      "：ASV矩阵中存在缺失值。"
    )
  }
  
  if (any(!is.finite(as.matrix(comm)))) {
    stop(
      analysis_name,
      "：ASV矩阵中存在Inf或-Inf。"
    )
  }
  
  if (any(as.matrix(comm) < 0)) {
    stop(
      analysis_name,
      "：ASV矩阵中存在负值。"
    )
  }
  
  
  ## ----------------------------------------------------------
  ## E. Remove zero-abundance samples and ASVs
  ## ----------------------------------------------------------
  
  nonzero_samples <- rowSums(
    comm,
    na.rm = TRUE
  ) > 0
  
  removed_zero_sample_ids <- rownames(
    comm
  )[
    !nonzero_samples
  ]
  
  message(
    "群落总丰度为0的样品数：",
    length(removed_zero_sample_ids),
    "。"
  )
  
  if (length(removed_zero_sample_ids) > 0) {
    write.csv(
      data.frame(
        SampleID = removed_zero_sample_ids,
        Removal_reason =
          "Total community abundance equals zero",
        stringsAsFactors = FALSE
      ),
      file = file.path(
        output_directory,
        paste0(
          file_prefix,
          "_removed_zero_abundance_samples.csv"
        )
      ),
      row.names = FALSE
    )
  }
  
  meta_sub <- meta_sub[
    nonzero_samples,
    ,
    drop = FALSE
  ]
  
  soil_sub <- soil_sub[
    nonzero_samples,
    ,
    drop = FALSE
  ]
  
  env_raw <- env_raw[
    nonzero_samples,
    ,
    drop = FALSE
  ]
  
  comm <- comm[
    nonzero_samples,
    ,
    drop = FALSE
  ]
  
  if (nrow(comm) < rda_min_samples) {
    stop(
      analysis_name,
      "：删除缺失值或零丰度样品后，样品数为",
      nrow(comm),
      "，少于最低样品数",
      rda_min_samples,
      "。"
    )
  }
  
  ## 删除当前子集中总丰度为0的ASV
  keep_asv <- colSums(
    comm,
    na.rm = TRUE
  ) > 0
  
  removed_asv_n <- sum(
    !keep_asv
  )
  
  message(
    "删除当前子集中总丰度为0的ASV，共",
    removed_asv_n,
    "个。"
  )
  
  comm <- comm[
    ,
    keep_asv,
    drop = FALSE
  ]
  
  if (ncol(comm) == 0) {
    stop(
      analysis_name,
      "：删除零丰度ASV后，没有剩余ASV。"
    )
  }
  
  message(
    "群落清理后的样品数：",
    nrow(comm)
  )
  
  message(
    "群落清理后的ASV数：",
    ncol(comm)
  )
  
  
  ## ----------------------------------------------------------
  ## F. Recheck sample order after cleaning
  ## ----------------------------------------------------------
  
  final_sample_ids <- rownames(
    comm
  )
  
  stopifnot(
    identical(
      as.character(meta_sub$SampleID),
      final_sample_ids
    )
  )
  
  stopifnot(
    identical(
      as.character(soil_sub$SampleID),
      final_sample_ids
    )
  )
  
  stopifnot(
    identical(
      rownames(env_raw),
      final_sample_ids
    )
  )
  
  
  ## ----------------------------------------------------------
  ## G. Remove constant environmental variables
  ## ----------------------------------------------------------
  
  variable_sd <- vapply(
    env_raw,
    function(x) {
      stats::sd(
        x,
        na.rm = TRUE
      )
    },
    numeric(1)
  )
  
  keep_variable <- is.finite(
    variable_sd
  ) & variable_sd > 0
  
  removed_constant_variables <- names(
    keep_variable
  )[
    !keep_variable
  ]
  
  if (length(removed_constant_variables) > 0) {
    message(
      "删除无样品间变异的环境变量：",
      paste(
        removed_constant_variables,
        collapse = ", "
      )
    )
  }
  
  env_raw <- env_raw[
    ,
    keep_variable,
    drop = FALSE
  ]
  
  if (ncol(env_raw) == 0) {
    stop(
      analysis_name,
      "：删除常数变量后，没有剩余环境变量。"
    )
  }
  
  
  ## ----------------------------------------------------------
  ## H. Standardize environmental variables
  ## ----------------------------------------------------------
  
  ## Z-score标准化
  env_scaled <- as.data.frame(
    scale(
      env_raw,
      center = TRUE,
      scale = TRUE
    ),
    check.names = FALSE
  )
  
  rownames(env_scaled) <- rownames(
    env_raw
  )
  
  if (
    anyNA(env_scaled) ||
    any(!is.finite(as.matrix(env_scaled)))
  ) {
    stop(
      analysis_name,
      "：环境变量标准化后出现NA、Inf或-Inf。"
    )
  }
  
  
  ## ----------------------------------------------------------
  ## I. Correlation prefilter and VIF selection
  ## ----------------------------------------------------------
  
  vif_result <- select_vif(
    env = env_scaled,
    threshold = rda_vif_threshold,
    cor_threshold = rda_cor_threshold,
    verbose = TRUE
  )
  
  selected_vars <- vif_result$selected
  
  if (length(selected_vars) == 0) {
    stop(
      analysis_name,
      "：相关性和VIF筛选后没有保留环境变量。"
    )
  }
  
  env_selected <- env_scaled[
    ,
    selected_vars,
    drop = FALSE
  ]
  
  final_vif <- vif_result$final_vif
  
  message(
    "\n相关性和VIF筛选完成。"
  )
  
  message(
    "最终保留环境变量：",
    paste(
      selected_vars,
      collapse = ", "
    )
  )
  
  message(
    "最终最大VIF：",
    formatC(
      max(final_vif),
      format = "f",
      digits = 4
    )
  )
  
  ## 检查最终VIF
  if (
    any(!is.finite(final_vif)) ||
    any(final_vif >= rda_vif_threshold)
  ) {
    stop(
      analysis_name,
      "：最终环境变量中仍存在VIF >= ",
      rda_vif_threshold,
      "的变量。"
    )
  }
  
  ## 避免RDA模型完全饱和
  if (
    ncol(env_selected) >=
    nrow(env_selected) - 1
  ) {
    stop(
      analysis_name,
      "：环境变量数量相对于样品数过多，",
      "RDA模型会完全或近似完全饱和。"
    )
  }
  
  
  ## ----------------------------------------------------------
  ## J. Save environmental-variable selection results
  ## ----------------------------------------------------------
  
  final_vif_table <- data.frame(
    Variable = names(final_vif),
    VIF = as.numeric(final_vif),
    stringsAsFactors = FALSE
  )
  
  variable_selection_table <- data.frame(
    Variable = colnames(env_raw),
    Final_status = ifelse(
      colnames(env_raw) %in% selected_vars,
      "Retained",
      "Removed"
    ),
    Final_VIF = as.numeric(
      final_vif[
        match(
          colnames(env_raw),
          names(final_vif)
        )
      ]
    ),
    stringsAsFactors = FALSE
  )
  
  write.csv(
    vif_result$history,
    file = file.path(
      output_directory,
      paste0(
        file_prefix,
        "_correlation_VIF_selection_history.csv"
      )
    ),
    row.names = FALSE
  )
  
  write.csv(
    final_vif_table,
    file = file.path(
      output_directory,
      paste0(
        file_prefix,
        "_final_VIF.csv"
      )
    ),
    row.names = FALSE
  )
  
  write.csv(
    variable_selection_table,
    file = file.path(
      output_directory,
      paste0(
        file_prefix,
        "_environment_variable_selection.csv"
      )
    ),
    row.names = FALSE
  )
  
  write.csv(
    data.frame(
      SampleID = rownames(env_raw),
      env_raw,
      check.names = FALSE
    ),
    file = file.path(
      output_directory,
      paste0(
        file_prefix,
        "_environment_raw.csv"
      )
    ),
    row.names = FALSE
  )
  
  write.csv(
    data.frame(
      SampleID = rownames(env_scaled),
      env_scaled,
      check.names = FALSE
    ),
    file = file.path(
      output_directory,
      paste0(
        file_prefix,
        "_environment_scaled.csv"
      )
    ),
    row.names = FALSE
  )
  
  write.csv(
    data.frame(
      SampleID = rownames(env_selected),
      env_selected,
      check.names = FALSE
    ),
    file = file.path(
      output_directory,
      paste0(
        file_prefix,
        "_environment_selected.csv"
      )
    ),
    row.names = FALSE
  )
  
  
  ## ----------------------------------------------------------
  ## K. Hellinger transformation
  ## ----------------------------------------------------------
  
  comm_hel <- vegan::decostand(
    comm,
    method = "hellinger"
  )
  
  if (
    anyNA(comm_hel) ||
    any(!is.finite(as.matrix(comm_hel)))
  ) {
    stop(
      analysis_name,
      "：Hellinger转换后出现NA、Inf或-Inf。"
    )
  }
  
  
  ## ----------------------------------------------------------
  ## L. Fit RDA using formula interface
  ## ----------------------------------------------------------
  
  ## 必须使用公式接口，
  ## 以支持by = "margin"和by = "terms"
  rda_fit <- vegan::rda(
    comm_hel ~ .,
    data = env_selected
  )
  
  constrained_eigenvalues <- vegan::eigenvals(
    rda_fit,
    model = "constrained"
  )
  
  constrained_eigenvalues <- constrained_eigenvalues[
    constrained_eigenvalues >
      sqrt(.Machine$double.eps)
  ]
  
  if (length(constrained_eigenvalues) < 2) {
    stop(
      analysis_name,
      "：模型少于两个有效RDA轴，无法绘制二维RDA图。"
    )
  }
  
  
  ## ----------------------------------------------------------
  ## M. Permutation tests
  ## ----------------------------------------------------------
  
  ## 整体RDA模型检验
  set.seed(
    rda_seed
  )
  
  overall_test <- vegan::anova.cca(
    rda_fit,
    permutations = n_perm
  )
  
  
  ## 各RDA轴检验
  set.seed(
    rda_seed
  )
  
  axis_test <- vegan::anova.cca(
    rda_fit,
    by = "axis",
    permutations = n_perm
  )
  
  
  ## 环境变量边际效应检验
  ##
  ## 每个变量的边际效应表示：
  ## 在控制模型中其他环境变量后，
  ## 该变量与群落组成之间的独立关联。
  set.seed(
    rda_seed
  )
  
  marginal_test <- vegan::anova.cca(
    rda_fit,
    by = "margin",
    permutations = n_perm
  )
  
  
  ## 环境变量顺序检验
  ##
  ## 该结果受变量进入模型顺序影响，
  ## 仅作为补充结果。
  set.seed(
    rda_seed
  )
  
  sequential_test <- vegan::anova.cca(
    rda_fit,
    by = "terms",
    permutations = n_perm
  )
  
  
  ## ----------------------------------------------------------
  ## N. R-squared
  ## ----------------------------------------------------------
  
  r2_result <- vegan::RsquareAdj(
    rda_fit
  )
  
  r2_table <- data.frame(
    Community = community_name,
    Niche = niche_name,
    Sample_n = nrow(comm),
    ASV_n = ncol(comm),
    Environmental_variable_n =
      ncol(env_selected),
    R_squared = unname(
      r2_result$r.squared
    ),
    Adjusted_R_squared = unname(
      r2_result$adj.r.squared
    ),
    stringsAsFactors = FALSE
  )
  
  
  ## ----------------------------------------------------------
  ## O. Organize overall-test results
  ## ----------------------------------------------------------
  
  overall_table <- anova_cca_to_table(
    overall_test,
    term_column = "Term"
  )
  
  overall_table$Community <-
    community_name
  
  overall_table$Niche <-
    niche_name
  
  overall_table <- overall_table[
    ,
    c(
      "Community",
      "Niche",
      "Term",
      "Df",
      "Variance",
      "F_value",
      "P_raw"
    ),
    drop = FALSE
  ]
  
  
  ## ----------------------------------------------------------
  ## P. Organize axis-test results
  ## ----------------------------------------------------------
  
  axis_table <- anova_cca_to_table(
    axis_test,
    term_column = "Axis"
  )
  
  axis_table$Community <-
    community_name
  
  axis_table$Niche <-
    niche_name
  
  axis_table <- axis_table[
    ,
    c(
      "Community",
      "Niche",
      "Axis",
      "Df",
      "Variance",
      "F_value",
      "P_raw"
    ),
    drop = FALSE
  ]
  
  
  ## ----------------------------------------------------------
  ## Q. Marginal-effect test and P-value adjustment
  ## ----------------------------------------------------------
  
  marginal_table <- anova_cca_to_table(
    marginal_test,
    term_column = "Variable"
  )
  
  ## 只保留环境变量对应的检验行
  ## 不把Residual等非环境变量行纳入多重检验校正
  marginal_table <- marginal_table[
    marginal_table$Variable %in%
      selected_vars,
    ,
    drop = FALSE
  ]
  
  missing_marginal_variables <- setdiff(
    selected_vars,
    marginal_table$Variable
  )
  
  if (length(missing_marginal_variables) > 0) {
    stop(
      analysis_name,
      "：以下变量未出现在边际效应检验结果中：",
      paste(
        missing_marginal_variables,
        collapse = ", "
      )
    )
  }
  
  ## 按模型中的变量顺序排列
  marginal_table <- marginal_table[
    match(
      selected_vars,
      marginal_table$Variable
    ),
    ,
    drop = FALSE
  ]
  
  rownames(marginal_table) <- NULL
  
  ## BH/FDR校正
  marginal_table$P_adjusted <- NA_real_
  
  valid_marginal_p <- is.finite(
    marginal_table$P_raw
  )
  
  marginal_table$P_adjusted[
    valid_marginal_p
  ] <- stats::p.adjust(
    marginal_table$P_raw[
      valid_marginal_p
    ],
    method = marginal_p_adjust_method
  )
  
  marginal_table$P_adjust_method <-
    marginal_p_adjust_method
  
  marginal_table$Significance_raw <- vapply(
    marginal_table$P_raw,
    significance_symbol,
    character(1)
  )
  
  marginal_table$Significance_adjusted <- vapply(
    marginal_table$P_adjusted,
    significance_symbol,
    character(1)
  )
  
  marginal_table$VIF <- as.numeric(
    final_vif[
      match(
        marginal_table$Variable,
        names(final_vif)
      )
    ]
  )
  
  marginal_table$Community <-
    community_name
  
  marginal_table$Niche <-
    niche_name
  
  marginal_table <- marginal_table[
    ,
    c(
      "Community",
      "Niche",
      "Variable",
      "Df",
      "Variance",
      "F_value",
      "P_raw",
      "P_adjusted",
      "P_adjust_method",
      "Significance_raw",
      "Significance_adjusted",
      "VIF"
    ),
    drop = FALSE
  ]
  
  message(
    "\n环境变量边际效应检验："
  )
  
  print(
    marginal_table,
    row.names = FALSE
  )
  
  
  ## ----------------------------------------------------------
  ## R. Organize sequential-test results
  ## ----------------------------------------------------------
  
  sequential_table <- anova_cca_to_table(
    sequential_test,
    term_column = "Variable"
  )
  
  sequential_table$Community <-
    community_name
  
  sequential_table$Niche <-
    niche_name
  
  sequential_table <- sequential_table[
    ,
    c(
      "Community",
      "Niche",
      "Variable",
      "Df",
      "Variance",
      "F_value",
      "P_raw"
    ),
    drop = FALSE
  ]
  
  
  ## ----------------------------------------------------------
  ## S. Save permutation-test results
  ## ----------------------------------------------------------
  
  write.csv(
    overall_table,
    file = file.path(
      output_directory,
      paste0(
        file_prefix,
        "_overall_test.csv"
      )
    ),
    row.names = FALSE
  )
  
  write.csv(
    axis_table,
    file = file.path(
      output_directory,
      paste0(
        file_prefix,
        "_axis_test.csv"
      )
    ),
    row.names = FALSE
  )
  
  write.csv(
    marginal_table,
    file = file.path(
      output_directory,
      paste0(
        file_prefix,
        "_marginal_test_BH_adjusted.csv"
      )
    ),
    row.names = FALSE
  )
  
  write.csv(
    sequential_table,
    file = file.path(
      output_directory,
      paste0(
        file_prefix,
        "_sequential_test.csv"
      )
    ),
    row.names = FALSE
  )
  
  write.csv(
    r2_table,
    file = file.path(
      output_directory,
      paste0(
        file_prefix,
        "_R_squared.csv"
      )
    ),
    row.names = FALSE
  )
  
  
  ## ----------------------------------------------------------
  ## T. Extract RDA site scores
  ## ----------------------------------------------------------
  
  site_scores <- as.data.frame(
    vegan::scores(
      rda_fit,
      display = "sites",
      choices = 1:2,
      scaling = 2
    ),
    check.names = FALSE
  )
  
  if (
    !all(
      c(
        "RDA1",
        "RDA2"
      ) %in% colnames(site_scores)
    )
  ) {
    stop(
      analysis_name,
      "：无法提取RDA1和RDA2样品坐标。"
    )
  }
  
  site_scores$SampleID <- rownames(
    site_scores
  )
  
  metadata_match <- match(
    site_scores$SampleID,
    meta_sub$SampleID
  )
  
  if (anyNA(metadata_match)) {
    stop(
      analysis_name,
      "：部分RDA样品无法匹配metadata。"
    )
  }
  
  site_scores$Treatment <- as.character(
    meta_sub$Treatment[
      metadata_match
    ]
  )
  
  site_scores$Niche <- as.character(
    meta_sub$Niche[
      metadata_match
    ]
  )
  
  site_scores$Community <-
    community_name
  
  
  ## ----------------------------------------------------------
  ## U. Extract environmental-variable scores
  ## ----------------------------------------------------------
  
  environment_scores <- as.data.frame(
    vegan::scores(
      rda_fit,
      display = "bp",
      choices = 1:2,
      scaling = 2
    ),
    check.names = FALSE
  )
  
  if (
    nrow(environment_scores) == 0 ||
    !all(
      c(
        "RDA1",
        "RDA2"
      ) %in% colnames(environment_scores)
    )
  ) {
    stop(
      analysis_name,
      "：无法提取环境变量RDA坐标。"
    )
  }
  
  environment_scores$Variable <- rownames(
    environment_scores
  )
  
  
  ## ----------------------------------------------------------
  ## V. Rescale arrows for plotting
  ## ----------------------------------------------------------
  
  site_coordinate_max <- max(
    abs(
      as.matrix(
        site_scores[
          ,
          c(
            "RDA1",
            "RDA2"
          ),
          drop = FALSE
        ]
      )
    ),
    na.rm = TRUE
  )
  
  arrow_coordinate_max <- max(
    abs(
      as.matrix(
        environment_scores[
          ,
          c(
            "RDA1",
            "RDA2"
          ),
          drop = FALSE
        ]
      )
    ),
    na.rm = TRUE
  )
  
  if (
    is.finite(site_coordinate_max) &&
    site_coordinate_max > 0 &&
    is.finite(arrow_coordinate_max) &&
    arrow_coordinate_max > 0
  ) {
    arrow_multiplier <-
      0.80 *
      site_coordinate_max /
      arrow_coordinate_max
  } else {
    arrow_multiplier <- 1
  }
  
  environment_scores$RDA1_plot <-
    environment_scores$RDA1 *
    arrow_multiplier
  
  environment_scores$RDA2_plot <-
    environment_scores$RDA2 *
    arrow_multiplier
  
  
  ## ----------------------------------------------------------
  ## W. Add marginal P values to arrow labels
  ## ----------------------------------------------------------
  
  environment_scores$P_raw <- marginal_table$P_raw[
    match(
      environment_scores$Variable,
      marginal_table$Variable
    )
  ]
  
  environment_scores$P_adjusted <-
    marginal_table$P_adjusted[
      match(
        environment_scores$Variable,
        marginal_table$Variable
      )
    ]
  
  environment_scores$Significance_adjusted <-
    marginal_table$Significance_adjusted[
      match(
        environment_scores$Variable,
        marginal_table$Variable
      )
    ]
  
  environment_scores$Label <- paste0(
    environment_scores$Variable,
    "\nBH P = ",
    vapply(
      environment_scores$P_adjusted,
      format_p_value,
      character(1)
    )
  )
  
  
  ## ----------------------------------------------------------
  ## X. Axis percentages and plot annotation
  ## ----------------------------------------------------------
  
  total_inertia <- rda_fit$tot.chi
  
  rda1_percentage <-
    constrained_eigenvalues[1] /
    total_inertia *
    100
  
  rda2_percentage <-
    constrained_eigenvalues[2] /
    total_inertia *
    100
  
  overall_p <- overall_table$P_raw[
    which(
      is.finite(
        overall_table$P_raw
      )
    )[1]
  ]
  
  if (length(overall_p) == 0) {
    overall_p <- NA_real_
  }
  
  plot_subtitle <- paste0(
    "R² = ",
    formatC(
      r2_result$r.squared,
      format = "f",
      digits = 3
    ),
    "; adjusted R² = ",
    formatC(
      r2_result$adj.r.squared,
      format = "f",
      digits = 3
    ),
    "; overall P = ",
    format_p_value(
      overall_p
    )
  )
  
  
  ## ----------------------------------------------------------
  ## Y. Treatment colors
  ## ----------------------------------------------------------
  
  treatment_levels <- unique(
    site_scores$Treatment
  )
  
  preferred_colors <- c(
    CK = "#2F5E98",
    M = "#3DB49F",
    NPK = "#E47C7C"
  )
  
  if (
    all(
      treatment_levels %in%
      names(preferred_colors)
    )
  ) {
    treatment_colors <- preferred_colors[
      treatment_levels
    ]
  } else {
    treatment_colors <- setNames(
      grDevices::hcl.colors(
        length(treatment_levels),
        palette = "Dark 3"
      ),
      treatment_levels
    )
  }
  
  
  ## ----------------------------------------------------------
  ## Z. Construct RDA plot
  ## ----------------------------------------------------------
  
  ## 只有样品数不少于3的Treatment才绘制置信椭圆
  treatment_plot_counts <- table(
    site_scores$Treatment
  )
  
  ellipse_treatments <- names(
    treatment_plot_counts
  )[
    treatment_plot_counts >= 3
  ]
  
  ellipse_data <- site_scores[
    site_scores$Treatment %in%
      ellipse_treatments,
    ,
    drop = FALSE
  ]
  
  rda_plot <- ggplot(
    site_scores,
    aes(
      x = RDA1,
      y = RDA2,
      color = Treatment,
      fill = Treatment
    )
  )
  
  if (nrow(ellipse_data) > 0) {
    rda_plot <- rda_plot +
      stat_ellipse(
        data = ellipse_data,
        aes(
          group = Treatment
        ),
        type = "norm",
        level = 0.95,
        geom = "polygon",
        alpha = 0.12,
        linewidth = 0.6,
        show.legend = FALSE
      )
  }
  
  rda_plot <- rda_plot +
    geom_hline(
      yintercept = 0,
      color = "grey75",
      linetype = "dashed",
      linewidth = 0.5
    ) +
    geom_vline(
      xintercept = 0,
      color = "grey75",
      linetype = "dashed",
      linewidth = 0.5
    ) +
    geom_point(
      size = 2,
      shape = 21,
      stroke = 0.9,
      alpha = 0.95
    ) +
    geom_segment(
      data = environment_scores,
      aes(
        x = 0,
        y = 0,
        xend = RDA1_plot,
        yend = RDA2_plot
      ),
      inherit.aes = FALSE,
      color = "#202020",
      linewidth = 0.7,
      arrow = grid::arrow(
        length = grid::unit(
          0.18,
          "cm"
        ),
        type = "closed"
      )
    ) +
    ggrepel::geom_text_repel(
      data = environment_scores,
      aes(
        x = RDA1_plot,
        y = RDA2_plot,
        label = Label
      ),
      inherit.aes = FALSE,
      color = "#202020",
      size = 3.5,
      fontface = "plain",
      box.padding = 0.4,
      point.padding = 0.2,
      min.segment.length = 0,
      max.overlaps = Inf,
      seed = rda_seed,
      segment.color = "grey45"
    ) +
    scale_color_manual(
      values = treatment_colors,
      drop = FALSE
    ) +
    scale_fill_manual(
      values = treatment_colors,
      drop = FALSE
    ) +
    coord_equal() +
    labs(
      title = paste0(
        community_name,
        " - ",
        niche_name,
        " soil-environment RDA"
      ),
      subtitle = plot_subtitle,
      x = paste0(
        "RDA1 (",
        formatC(
          rda1_percentage,
          format = "f",
          digits = 2
        ),
        "% of total variance)"
      ),
      y = paste0(
        "RDA2 (",
        formatC(
          rda2_percentage,
          format = "f",
          digits = 2
        ),
        "% of total variance)"
      ),
      color = "Treatment",
      fill = "Treatment",
      caption = paste0(
        "Environmental labels show ",
        marginal_p_adjust_method,
        "-adjusted marginal permutation P values."
      )
    ) +
    theme_bw(
      base_size = 12
    ) +
    theme(
      panel.grid = element_blank(),
      plot.title = element_text(
        face = "plain",
        size = 14
      ),
      plot.subtitle = element_text(
        size = 10.5
      ),
      axis.title = element_text(
        face = "plain"
      ),
      legend.position = "right",
      legend.title = element_text(
        face = "plain"
      ),
      plot.caption = element_text(
        size = 9,
        color = "grey30",
        hjust = 0
      )
    )
  
  
  ## ----------------------------------------------------------
  ## AA. Save scores and plot
  ## ----------------------------------------------------------
  
  write.csv(
    site_scores,
    file = file.path(
      output_directory,
      paste0(
        file_prefix,
        "_site_scores.csv"
      )
    ),
    row.names = FALSE
  )
  
  write.csv(
    environment_scores,
    file = file.path(
      output_directory,
      paste0(
        file_prefix,
        "_environment_scores.csv"
      )
    ),
    row.names = FALSE
  )
  
  ggsave(
    filename = file.path(
      output_directory,
      paste0(
        file_prefix,
        "_RDA.png"
      )
    ),
    plot = rda_plot,
    width = 150,
    height = 150,
    units = "mm",
    dpi = 300,
    bg = "white"
  )
  
  ggsave(
    filename = file.path(
      output_directory,
      paste0(
        file_prefix,
        "_RDA.pdf"
      )
    ),
    plot = rda_plot,
    width = 150,
    height = 150,
    units = "mm",
    dpi=300,
    device = grDevices::cairo_pdf
  )
  
  
  ## ----------------------------------------------------------
  ## AB. Save model and model summary
  ## ----------------------------------------------------------
  
  saveRDS(
    rda_fit,
    file = file.path(
      output_directory,
      paste0(
        file_prefix,
        "_RDA_model.rds"
      )
    )
  )
  
  model_summary_text <- capture.output({
    cat(
      "Analysis:",
      analysis_name,
      "\n"
    )
    
    cat(
      "Samples:",
      nrow(comm),
      "\n"
    )
    
    cat(
      "ASVs:",
      ncol(comm),
      "\n"
    )
    
    cat(
      "Selected environmental variables:",
      paste(
        selected_vars,
        collapse = ", "
      ),
      "\n"
    )
    
    cat(
      "Correlation threshold:",
      rda_cor_threshold,
      "\n"
    )
    
    cat(
      "VIF threshold:",
      rda_vif_threshold,
      "\n"
    )
    
    cat(
      "Permutation number:",
      n_perm,
      "\n"
    )
    
    cat(
      "Marginal P-adjustment method:",
      marginal_p_adjust_method,
      "\n\n"
    )
    
    cat(
      "Final VIF:\n"
    )
    
    print(
      final_vif_table,
      row.names = FALSE
    )
    
    cat(
      "\nRDA model summary:\n"
    )
    
    print(
      summary(
        rda_fit
      )
    )
    
    cat(
      "\nOverall permutation test:\n"
    )
    
    print(
      overall_test
    )
    
    cat(
      "\nAxis permutation test:\n"
    )
    
    print(
      axis_test
    )
    
    cat(
      "\nMarginal permutation test:\n"
    )
    
    print(
      marginal_test
    )
    
    cat(
      "\nMarginal test with adjusted P values:\n"
    )
    
    print(
      marginal_table,
      row.names = FALSE
    )
    
    cat(
      "\nSequential permutation test:\n"
    )
    
    print(
      sequential_test
    )
    
    cat(
      "\nR-squared:\n"
    )
    
    print(
      r2_table,
      row.names = FALSE
    )
  })
  
  writeLines(
    model_summary_text,
    con = file.path(
      output_directory,
      paste0(
        file_prefix,
        "_RDA_model_summary.txt"
      )
    )
  )
  
  
  ## ----------------------------------------------------------
  ## AC. Save final sample information
  ## ----------------------------------------------------------
  
  final_sample_table <- data.frame(
    SampleID = meta_sub$SampleID,
    Community = community_name,
    Niche = meta_sub$Niche,
    Treatment = meta_sub$Treatment,
    Group = meta_sub$Group,
    stringsAsFactors = FALSE
  )
  
  write.csv(
    final_sample_table,
    file = file.path(
      output_directory,
      paste0(
        file_prefix,
        "_final_samples.csv"
      )
    ),
    row.names = FALSE
  )
  
  final_treatment_counts <- as.data.frame(
    table(
      final_sample_table$Treatment,
      useNA = "ifany"
    ),
    stringsAsFactors = FALSE
  )
  
  colnames(final_treatment_counts) <- c(
    "Treatment",
    "n_samples"
  )
  
  write.csv(
    final_treatment_counts,
    file = file.path(
      output_directory,
      paste0(
        file_prefix,
        "_final_treatment_counts.csv"
      )
    ),
    row.names = FALSE
  )
  
  
  ## ----------------------------------------------------------
  ## AD. Completion message
  ## ----------------------------------------------------------
  
  message(
    "\nRDA分析完成：",
    analysis_name
  )
  
  message(
    "最终样品数：",
    nrow(comm)
  )
  
  message(
    "最终ASV数：",
    ncol(comm)
  )
  
  message(
    "最终环境变量数：",
    length(selected_vars)
  )
  
  message(
    "最终环境变量：",
    paste(
      selected_vars,
      collapse = ", "
    )
  )
  
  message(
    "结果目录：",
    normalizePath(
      output_directory,
      winslash = "/",
      mustWork = FALSE
    )
  )
  
  
  ## ----------------------------------------------------------
  ## AE. Return analysis objects
  ## ----------------------------------------------------------
  
  list(
    analysis_name = analysis_name,
    community = community_name,
    niche = niche_name,
    sample_ids = final_sample_ids,
    sample_metadata = final_sample_table,
    community_raw = comm,
    community_hellinger = comm_hel,
    environment_raw = env_raw,
    environment_scaled = env_scaled,
    environment_selected = env_selected,
    selected_variables = selected_vars,
    final_vif = final_vif,
    final_vif_table = final_vif_table,
    selection_history = vif_result$history,
    model = rda_fit,
    constrained_eigenvalues =
      constrained_eigenvalues,
    overall_test = overall_table,
    axis_test = axis_table,
    marginal_test = marginal_table,
    sequential_test = sequential_table,
    r_squared = r2_table,
    site_scores = site_scores,
    environment_scores =
      environment_scores,
    plot = rda_plot
  )
}


## ------------------------------------------------------------
## 16. Run all planned RDA analyses
## ------------------------------------------------------------

rda_results <- list()

analysis_status_list <- list()

status_index <- 0L


for (current_community in names(rda_plan)) {
  
  ## 检查当前群落是否存在对应的ASV表
  if (!current_community %in% names(asv_tables)) {
    
    warning(
      "ASV表列表中不存在群落：",
      current_community,
      "，已跳过。"
    )
    
    next
  }
  
  
  ## 获取当前群落需要分析的全部Niche
  current_niches <- rda_plan[[current_community]]
  
  
  for (current_niche in current_niches) {
    
    current_analysis_name <- paste(
      current_community,
      current_niche,
      sep = "_"
    )
    
    status_index <- status_index + 1L
    
    
    ## --------------------------------------------------------
    ## Run current RDA and catch possible errors
    ## --------------------------------------------------------
    
    current_result <- tryCatch(
      {
        
        result <- run_one_rda(
          community_name = current_community,
          niche_name = current_niche,
          asv_mat = asv_tables[[current_community]],
          meta = meta,
          soil_dat = soil,
          soil_vars = soil_vars,
          output_directory = output_dir
        )
        
        
        ## 记录成功状态
        analysis_status_list[[status_index]] <- data.frame(
          Analysis = current_analysis_name,
          Community = current_community,
          Niche = current_niche,
          Status = "Success",
          Error_message = NA_character_,
          Sample_n = length(
            result$sample_ids
          ),
          ASV_n = ncol(
            result$community_raw
          ),
          Environmental_variable_n = length(
            result$selected_variables
          ),
          Selected_variables = paste(
            result$selected_variables,
            collapse = "; "
          ),
          stringsAsFactors = FALSE
        )
        
        
        ## 返回当前分析结果
        result
      },
      
      error = function(e) {
        
        error_message <- conditionMessage(e)
        
        message(
          "\nRDA分析失败：",
          current_analysis_name
        )
        
        message(
          "原因：",
          error_message
        )
        
        
        ## 记录失败状态
        analysis_status_list[[status_index]] <<- data.frame(
          Analysis = current_analysis_name,
          Community = current_community,
          Niche = current_niche,
          Status = "Failed",
          Error_message = error_message,
          Sample_n = NA_integer_,
          ASV_n = NA_integer_,
          Environmental_variable_n = NA_integer_,
          Selected_variables = NA_character_,
          stringsAsFactors = FALSE
        )
        
        
        NULL
      }
    )
    
    
    ## 使用单中括号保存结果。
    ## 即使current_result为NULL，也保留该分析的名称。
    rda_results[current_analysis_name] <- list(
      current_result
    )
  }
}


## ------------------------------------------------------------
## 17. Export analysis status
## ------------------------------------------------------------

if (length(analysis_status_list) > 0) {
  
  analysis_status_table <- do.call(
    rbind,
    analysis_status_list
  )
  
  rownames(analysis_status_table) <- NULL
  
} else {
  
  analysis_status_table <- data.frame(
    Analysis = character(0),
    Community = character(0),
    Niche = character(0),
    Status = character(0),
    Error_message = character(0),
    Sample_n = integer(0),
    ASV_n = integer(0),
    Environmental_variable_n = integer(0),
    Selected_variables = character(0),
    stringsAsFactors = FALSE
  )
}


write.csv(
  analysis_status_table,
  file = file.path(
    output_dir,
    "Fig.1EF_RDA_analysis_status.csv"
  ),
  row.names = FALSE
)


message(
  "\n=================================================="
)

message(
  "全部计划中的RDA分析运行结束。"
)

message(
  "成功分析数：",
  sum(
    analysis_status_table$Status == "Success",
    na.rm = TRUE
  )
)

message(
  "失败分析数：",
  sum(
    analysis_status_table$Status == "Failed",
    na.rm = TRUE
  )
)

message(
  "=================================================="
)


print(
  analysis_status_table,
  row.names = FALSE
)


## ------------------------------------------------------------
## 18. Extract successful results
## ------------------------------------------------------------

## 删除运行失败后保存的NULL结果
successful_results <- Filter(
  f = Negate(is.null),
  x = rda_results
)


message(
  "\n成功获得结果的RDA分析数：",
  length(successful_results)
)


if (length(successful_results) > 0) {
  
  message(
    "成功分析：",
    paste(
      names(successful_results),
      collapse = ", "
    )
  )
  
} else {
  
  warning(
    "没有成功完成的RDA分析，后续合并结果表将不会生成。"
  )
}


## ------------------------------------------------------------
## 19. Combine marginal-effect results
## ------------------------------------------------------------

if (length(successful_results) > 0) {
  
  combined_marginal_results <- do.call(
    rbind,
    lapply(
      successful_results,
      function(x) {
        x$marginal_test
      }
    )
  )
  
  rownames(combined_marginal_results) <- NULL
  
  
  write.csv(
    combined_marginal_results,
    file = file.path(
      output_dir,
      "Fig.1EF_All_RDA_marginal_tests_BH_adjusted.csv"
    ),
    row.names = FALSE
  )
}


## ------------------------------------------------------------
## 20. Combine overall-test results
## ------------------------------------------------------------

if (length(successful_results) > 0) {
  
  combined_overall_results <- do.call(
    rbind,
    lapply(
      successful_results,
      function(x) {
        x$overall_test
      }
    )
  )
  
  rownames(combined_overall_results) <- NULL
  
  
  write.csv(
    combined_overall_results,
    file = file.path(
      output_dir,
      "All_RDA_overall_tests.csv"
    ),
    row.names = FALSE
  )
}


## ------------------------------------------------------------
## 21. Combine axis-test results
## ------------------------------------------------------------

if (length(successful_results) > 0) {
  
  combined_axis_results <- do.call(
    rbind,
    lapply(
      successful_results,
      function(x) {
        x$axis_test
      }
    )
  )
  
  rownames(combined_axis_results) <- NULL
  
  
  write.csv(
    combined_axis_results,
    file = file.path(
      output_dir,
      "All_RDA_axis_tests.csv"
    ),
    row.names = FALSE
  )
}


## ------------------------------------------------------------
## 22. Combine sequential-test results
## ------------------------------------------------------------

if (length(successful_results) > 0) {
  
  combined_sequential_results <- do.call(
    rbind,
    lapply(
      successful_results,
      function(x) {
        x$sequential_test
      }
    )
  )
  
  rownames(combined_sequential_results) <- NULL
  
  
  write.csv(
    combined_sequential_results,
    file = file.path(
      output_dir,
      "All_RDA_sequential_tests.csv"
    ),
    row.names = FALSE
  )
}


## ------------------------------------------------------------
## 23. Combine R-squared results
## ------------------------------------------------------------

if (length(successful_results) > 0) {
  
  combined_r2_results <- do.call(
    rbind,
    lapply(
      successful_results,
      function(x) {
        x$r_squared
      }
    )
  )
  
  rownames(combined_r2_results) <- NULL
  
  
  write.csv(
    combined_r2_results,
    file = file.path(
      output_dir,
      "All_RDA_R_squared.csv"
    ),
    row.names = FALSE
  )
}


## ------------------------------------------------------------
## 24. Combine final VIF results
## ------------------------------------------------------------

if (length(successful_results) > 0) {
  
  combined_vif_results <- do.call(
    rbind,
    lapply(
      successful_results,
      function(x) {
        
        current_vif <- x$final_vif_table
        
        current_vif$Community <- x$community
        
        current_vif$Niche <- x$niche
        
        
        current_vif[
          ,
          c(
            "Community",
            "Niche",
            "Variable",
            "VIF"
          ),
          drop = FALSE
        ]
      }
    )
  )
  
  rownames(combined_vif_results) <- NULL
  
  
  write.csv(
    combined_vif_results,
    file = file.path(
      output_dir,
      "All_RDA_final_VIF.csv"
    ),
    row.names = FALSE
  )
}


## ------------------------------------------------------------
## 25. Combine final selected variables
## ------------------------------------------------------------

if (length(successful_results) > 0) {
  
  combined_selected_variables <- do.call(
    rbind,
    lapply(
      successful_results,
      function(x) {
        
        data.frame(
          Community = x$community,
          Niche = x$niche,
          Variable = x$selected_variables,
          VIF = as.numeric(
            x$final_vif[
              x$selected_variables
            ]
          ),
          stringsAsFactors = FALSE
        )
      }
    )
  )
  
  rownames(combined_selected_variables) <- NULL
  
  
  write.csv(
    combined_selected_variables,
    file = file.path(
      output_dir,
      "All_RDA_selected_environmental_variables.csv"
    ),
    row.names = FALSE
  )
}


## ------------------------------------------------------------
## 26. Combine environmental-variable selection history
## ------------------------------------------------------------

if (length(successful_results) > 0) {
  
  combined_selection_history_list <- lapply(
    successful_results,
    function(x) {
      
      current_history <- x$selection_history
      
      ## 如果当前模型没有删除任何变量，
      ## 创建一行说明全部变量通过筛选。
      if (
        is.null(current_history) ||
        nrow(current_history) == 0
      ) {
        
        current_history <- data.frame(
          Step = NA_integer_,
          Stage = "No variable removed",
          Variable_removed = NA_character_,
          Statistic = NA_real_,
          Reason =
            "All candidate variables passed correlation and VIF filtering",
          stringsAsFactors = FALSE
        )
      }
      
      
      current_history$Community <- x$community
      
      current_history$Niche <- x$niche
      
      
      current_history[
        ,
        c(
          "Community",
          "Niche",
          "Step",
          "Stage",
          "Variable_removed",
          "Statistic",
          "Reason"
        ),
        drop = FALSE
      ]
    }
  )
  
  
  combined_selection_history <- do.call(
    rbind,
    combined_selection_history_list
  )
  
  rownames(combined_selection_history) <- NULL
  
  
  write.csv(
    combined_selection_history,
    file = file.path(
      output_dir,
      "All_RDA_environment_selection_history.csv"
    ),
    row.names = FALSE
  )
}


## ------------------------------------------------------------
## 27. Combine site scores
## ------------------------------------------------------------

if (length(successful_results) > 0) {
  
  combined_site_scores <- do.call(
    rbind,
    lapply(
      successful_results,
      function(x) {
        x$site_scores
      }
    )
  )
  
  rownames(combined_site_scores) <- NULL
  
  
  write.csv(
    combined_site_scores,
    file = file.path(
      output_dir,
      "All_RDA_site_scores.csv"
    ),
    row.names = FALSE
  )
}


## ------------------------------------------------------------
## 28. Combine environmental-variable scores
## ------------------------------------------------------------

if (length(successful_results) > 0) {
  
  combined_environment_scores <- do.call(
    rbind,
    lapply(
      successful_results,
      function(x) {
        
        current_scores <- x$environment_scores
        
        current_scores$Community <- x$community
        
        current_scores$Niche <- x$niche
        
        current_scores
      }
    )
  )
  
  rownames(combined_environment_scores) <- NULL
  
  
  write.csv(
    combined_environment_scores,
    file = file.path(
      output_dir,
      "All_RDA_environment_scores.csv"
    ),
    row.names = FALSE
  )
}


## ------------------------------------------------------------
## 29. Save all successful RDA results as one RDS object
## ------------------------------------------------------------

saveRDS(
  successful_results,
  file = file.path(
    output_dir,
    "All_RDA_results.rds"
  )
)


## ------------------------------------------------------------
## 30. Save RDA analysis settings
## ------------------------------------------------------------

rda_settings <- data.frame(
  Setting = c(
    "Permutation_number",
    "Random_seed",
    "Minimum_sample_number",
    "Correlation_threshold",
    "VIF_threshold",
    "Marginal_P_adjustment_method"
  ),
  Value = c(
    as.character(n_perm),
    as.character(rda_seed),
    as.character(rda_min_samples),
    as.character(rda_cor_threshold),
    as.character(rda_vif_threshold),
    as.character(marginal_p_adjust_method)
  ),
  stringsAsFactors = FALSE
)


write.csv(
  rda_settings,
  file = file.path(
    output_dir,
    "RDA_analysis_settings.csv"
  ),
  row.names = FALSE
)


## ------------------------------------------------------------
## 31. Session information
## ------------------------------------------------------------

session_information <- capture.output(
  sessionInfo()
)


writeLines(
  session_information,
  con = file.path(
    output_dir,
    "RDA_sessionInfo.txt"
  )
)


## ------------------------------------------------------------
## 32. Final completion message
## ------------------------------------------------------------

message(
  "\n=================================================="
)

message(
  "全部RDA分析和结果导出已完成。"
)

message(
  "成功分析数：",
  length(successful_results)
)

message(
  "所有RDA输出已保存至："
)

message(
  normalizePath(
    output_dir,
    winslash = "/",
    mustWork = FALSE
  )
)

message(
  "=================================================="
)
