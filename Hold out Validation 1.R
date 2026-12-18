
# ============================================================
# WHITE RHINO POACHING:
# REPEATED HOLDOUT VALIDATION + FULL-MODEL REFERENCES
#
# Sensitivity of concordance and annual coefficients
# to training sample size
#
# Southern Kruger National Park, 2011-2017
#
# Current model:
#   Year interactions
#   distRivers_12
#   distRoads_both
#   elevation
#   WnoPdist
#   WPdist
#   Sdist
#   slope
#   EVI
#
# Model fitting:
#   coxph()
#   method = "breslow"
#
# Holdout validation:
#   95%, 90%, 80%, 70%, 60%, 50%,
#   40%, 30%, 20%, 10%, 5%
#
# 100 repetitions per training proportion
#
# Sampling sets are kept together during splitting.
# Concordance is calculated on held-out sets.
# Ties are assigned a value of 0.5.
#
# The full-data model is fitted separately and used
# as a reference for concordance and annual coefficients.
#
# Percentage error calculations are not included.
# ============================================================


# ============================================================
# 1. PACKAGES
# ============================================================

library(survival)
library(dplyr)
library(tidyr)
library(ggplot2)
library(purrr)
library(readr)


# ============================================================
# 2. SETTINGS
# ============================================================

set.seed(420)

training_proportions <- c(
  0.95, 0.90, 0.80, 0.70, 0.60,
  0.50, 0.40, 0.30, 0.20, 0.10, 0.05
)

n_repetitions <- 100

years <- as.character(2011:2017)

predictors <- c(
  "distRivers_12",
  "distRoads_both",
  "elevation",
  "WnoPdist",
  "WPdist",
  "Sdist",
  "slope",
  "EVI"
)

output_dir <- "Repeated_Holdout_Model5"

dir.create(
  output_dir,
  showWarnings = FALSE,
  recursive = TRUE
)


# ============================================================
# 3. PREPARE VALIDATION DATA
# ============================================================

# Use the pooled dataset from the current analysis.

required_variables <- c(
  "used",
  "Year",
  "stratum_pool",
  predictors
)

missing_variables <- setdiff(
  required_variables,
  names(dw_pooled)
)

if (length(missing_variables) > 0) {
  stop(
    "The following variables are missing from dw_pooled: ",
    paste(missing_variables, collapse = ", ")
  )
}


# Keep complete observations for all model variables.

dw_validation <- dw_pooled %>%
  filter(
    Year %in% years
  ) %>%
  filter(
    complete.cases(
      across(all_of(required_variables))
    )
  ) %>%
  mutate(
    Year = factor(
      as.character(Year),
      levels = years
    ),
    used = as.numeric(used)
  )


# Remove observations with non-finite numerical values.

numeric_variables <- c(
  "used",
  predictors
)

dw_validation <- dw_validation %>%
  filter(
    if_all(
      all_of(numeric_variables),
      ~ is.finite(.x)
    )
  )


# Identify valid sampling sets.
#
# A valid sampling set must contain:
#   - exactly one used observation
#   - at least one available observation
#
# The number of available observations does not have
# to be exactly five.

dw_validation <- dw_validation %>%
  group_by(Year, stratum_pool) %>%
  filter(
    sum(used == 1) == 1,
    sum(used == 0) >= 1
  ) %>%
  ungroup()


# Create a unique sampling-set identifier.
#
# Year is included to ensure that identifiers remain
# unique across years.

dw_validation <- dw_validation %>%
  mutate(
    set_id = interaction(
      Year,
      stratum_pool,
      drop = TRUE,
      lex.order = TRUE
    )
  )


# Check the validation dataset.

cat("\nVALIDATION DATASET\n")
cat("------------------\n")

cat(
  "Number of observations:",
  nrow(dw_validation),
  "\n"
)

cat(
  "Number of used observations:",
  sum(dw_validation$used == 1),
  "\n"
)

cat(
  "Number of available observations:",
  sum(dw_validation$used == 0),
  "\n"
)

cat(
  "Number of sampling sets:",
  n_distinct(dw_validation$set_id),
  "\n"
)


# Check the number of observations per sampling set.

set_check <- dw_validation %>%
  group_by(Year, set_id) %>%
  summarise(
    n_observations = n(),
    n_used = sum(used == 1),
    n_available = sum(used == 0),
    .groups = "drop"
  )

print(
  set_check %>%
    count(n_observations, n_used, n_available)
)


# Check that the validation dataset matches the
# number of observations used by the current model.

if (nrow(dw_validation) != nobs(m_interaction)) {
  stop(
    paste0(
      "The validation dataset contains ",
      nrow(dw_validation),
      " observations, but m_interaction contains ",
      nobs(m_interaction),
      ". Check the complete-case filtering before proceeding."
    )
  )
}


# ============================================================
# 4. DEFINE THE CURRENT MODEL
# ============================================================

# The formula reproduces the structure of m_interaction.
#
# The response length is recalculated for each training
# dataset rather than using the fixed 15269L from the
# original full model formula.

fit_validation_model <- function(data) {
  
  validation_formula <- as.formula(
    paste0(
      "Surv(rep(1, nrow(data)), used) ~ ",
      "Year:(",
      paste(predictors, collapse = " + "),
      ") + ",
      paste(predictors, collapse = " + ")
    ),
    env = environment()
  )
  
  survival::coxph(
    formula = validation_formula,
    data = data,
    method = "breslow"
  )
}


# ============================================================
# 5. CALCULATE CONCORDANCE WITHIN SAMPLING SETS
# ============================================================

# For each held-out sampling set:
#
#   1. Identify the score for the used observation.
#   2. Compare it with the scores for available observations.
#   3. Assign 1 when the used observation has a higher score.
#   4. Assign 0 when it has a lower score.
#   5. Assign 0.5 for ties.
#
# The final concordance is the mean across sampling sets.

calculate_set_concordance <- function(data, scores) {
  
  if (length(scores) != nrow(data)) {
    stop("The number of prediction scores does not match the data.")
  }
  
  scored_data <- data %>%
    mutate(
      prediction_score = as.numeric(scores)
    )
  
  set_concordance <- scored_data %>%
    group_by(Year, set_id) %>%
    summarise(
      
      case_score = prediction_score[used == 1][1],
      
      control_scores = list(
        prediction_score[used == 0]
      ),
      
      set_concordance = {
        case_score <- prediction_score[used == 1][1]
        control_scores <- prediction_score[used == 0]
        
        mean(
          as.numeric(case_score > control_scores) +
            0.5 * as.numeric(case_score == control_scores)
        )
      },
      
      n_available = sum(used == 0),
      
      .groups = "drop"
    )
  
  set_concordance
}


# ============================================================
# 6. EXTRACT ANNUAL COEFFICIENTS
# ============================================================

# Annual coefficients are calculated as follows:
#
# 2011:
#   Main effect
#
# 2012-2017:
#   Main effect + Year interaction
#
# The function also accommodates either ordering of
# the interaction term in the coefficient names.

extract_annual_coefficients <- function(model) {
  
  model_coefficients <- coef(model)
  
  results <- list()
  
  for (predictor in predictors) {
    
    main_effect <- if (predictor %in% names(model_coefficients)) {
      unname(model_coefficients[predictor])
    } else {
      NA_real_
    }
    
    for (year in years) {
      
      if (year == years[1]) {
        
        annual_coefficient <- main_effect
        
      } else {
        
        interaction_names <- c(
          paste0("Year", year, ":", predictor),
          paste0(predictor, ":Year", year)
        )
        
        interaction_name <- interaction_names[
          interaction_names %in% names(model_coefficients)
        ]
        
        if (
          length(interaction_name) == 1 &&
          is.finite(main_effect)
        ) {
          
          annual_coefficient <- main_effect +
            unname(model_coefficients[interaction_name])
          
        } else {
          
          annual_coefficient <- NA_real_
          
        }
      }
      
      results[[length(results) + 1]] <- data.frame(
        Year = year,
        Predictor = predictor,
        Coefficient = annual_coefficient
      )
    }
  }
  
  bind_rows(results)
}


# ============================================================
# 7. FIT THE FULL-DATA MODEL
# ============================================================

cat("\nFITTING FULL-DATA MODEL\n")
cat("-----------------------\n")

full_model <- fit_validation_model(dw_validation)

print(summary(full_model))


# Calculate apparent concordance for the full model.

full_predictions <- predict(
  full_model,
  newdata = dw_validation,
  type = "lp"
)

full_set_concordance <- calculate_set_concordance(
  dw_validation,
  full_predictions
)

full_model_concordance <- mean(
  full_set_concordance$set_concordance,
  na.rm = TRUE
)

cat(
  "\nFull-model apparent concordance:",
  round(full_model_concordance, 4),
  "\n"
)


# Extract annual coefficients from the full model.

full_model_coefficients <- extract_annual_coefficients(
  full_model
)

full_model_coefficients <- full_model_coefficients %>%
  mutate(
    Training_Percentage = 100
  )


# ============================================================
# 8. PREPARE SAMPLING SETS FOR HOLDOUT VALIDATION
# ============================================================

# Sampling sets are split separately within each year.

sets_by_year <- dw_validation %>%
  distinct(
    Year,
    set_id
  ) %>%
  group_by(Year) %>%
  summarise(
    set_ids = list(as.character(set_id)),
    n_sets = n(),
    .groups = "drop"
  )

print(sets_by_year)


# ============================================================
# 9. REPEATED HOLDOUT VALIDATION
# ============================================================

validation_results <- list()

coefficient_results <- list()

validation_counter <- 0

coefficient_counter <- 0


for (training_prop in training_proportions) {
  
  training_percent <- training_prop * 100
  
  cat(
    "\n========================================\n",
    "TRAINING PROPORTION:",
    training_percent,
    "%\n",
    "========================================\n",
    sep = ""
  )
  
  for (rep_number in seq_len(n_repetitions)) {
    
    # --------------------------------------------------------
    # 9.1. Select training sampling sets within each year
    # --------------------------------------------------------
    
    training_sets <- unlist(
      lapply(
        seq_len(nrow(sets_by_year)),
        function(i) {
          
          available_sets <- sets_by_year$set_ids[[i]]
          
          n_sets <- length(available_sets)
          
          # Keep at least one set for training and one
          # for testing in each year, where possible.
          
          if (n_sets < 2) {
            stop(
              "At least two sampling sets per year are required."
            )
          }
          
          n_training <- floor(
            n_sets * training_prop
          )
          
          n_training <- max(
            1,
            min(n_sets - 1, n_training)
          )
          
          sample(
            available_sets,
            size = n_training,
            replace = FALSE
          )
        }
      )
    )
    
    
    # --------------------------------------------------------
    # 9.2. Create training and test datasets
    # --------------------------------------------------------
    
    train_data <- dw_validation %>%
      filter(
        as.character(set_id) %in% training_sets
      )
    
    test_data <- dw_validation %>%
      filter(
        !as.character(set_id) %in% training_sets
      )
    
    
    # Check that both datasets contain observations.
    
    if (
      nrow(train_data) == 0 ||
      nrow(test_data) == 0
    ) {
      
      validation_counter <- validation_counter + 1
      
      validation_results[[validation_counter]] <- data.frame(
        Training_Percentage = training_percent,
        Repetition = rep_number,
        Concordance = NA_real_,
        N_Training_Sets = n_distinct(train_data$set_id),
        N_Test_Sets = n_distinct(test_data$set_id),
        Warning = NA_character_,
        Error = "Empty training or test dataset"
      )
      
      next
    }
    
    
    # --------------------------------------------------------
    # 9.3. Fit the model
    # --------------------------------------------------------
    
    warning_messages <- character(0)
    
    model_fit <- tryCatch(
      
      withCallingHandlers(
        
        fit_validation_model(train_data),
        
        warning = function(w) {
          
          warning_messages <<- c(
            warning_messages,
            conditionMessage(w)
          )
          
          invokeRestart("muffleWarning")
        }
      ),
      
      error = function(e) e
    )
    
    
    # If model fitting fails, record the error and continue.
    
    if (inherits(model_fit, "error")) {
      
      validation_counter <- validation_counter + 1
      
      validation_results[[validation_counter]] <- data.frame(
        Training_Percentage = training_percent,
        Repetition = rep_number,
        Concordance = NA_real_,
        N_Training_Sets = n_distinct(train_data$set_id),
        N_Test_Sets = n_distinct(test_data$set_id),
        Warning = paste(
          warning_messages,
          collapse = " | "
        ),
        Error = conditionMessage(model_fit)
      )
      
      next
    }
    
    
    # --------------------------------------------------------
    # 9.4. Predict held-out observations
    # --------------------------------------------------------
    
    prediction_result <- tryCatch(
      
      predict(
        model_fit,
        newdata = test_data,
        type = "lp"
      ),
      
      error = function(e) e
    )
    
    
    if (inherits(prediction_result, "error")) {
      
      validation_counter <- validation_counter + 1
      
      validation_results[[validation_counter]] <- data.frame(
        Training_Percentage = training_percent,
        Repetition = rep_number,
        Concordance = NA_real_,
        N_Training_Sets = n_distinct(train_data$set_id),
        N_Test_Sets = n_distinct(test_data$set_id),
        Warning = paste(
          warning_messages,
          collapse = " | "
        ),
        Error = conditionMessage(prediction_result)
      )
      
      next
    }
    
    
    # --------------------------------------------------------
    # 9.5. Calculate held-out concordance
    # --------------------------------------------------------
    
    test_set_concordance <- calculate_set_concordance(
      test_data,
      prediction_result
    )
    
    validation_concordance <- mean(
      test_set_concordance$set_concordance,
      na.rm = TRUE
    )
    
    
    # --------------------------------------------------------
    # 9.6. Store validation results
    # --------------------------------------------------------
    
    validation_counter <- validation_counter + 1
    
    validation_results[[validation_counter]] <- data.frame(
      
      Training_Percentage = training_percent,
      
      Repetition = rep_number,
      
      Concordance = validation_concordance,
      
      N_Training_Sets = n_distinct(train_data$set_id),
      
      N_Test_Sets = n_distinct(test_data$set_id),
      
      Warning = paste(
        unique(warning_messages),
        collapse = " | "
      ),
      
      Error = NA_character_
    )
    
    
    # --------------------------------------------------------
    # 9.7. Extract annual coefficients
    # --------------------------------------------------------
    
    annual_coefficients <- tryCatch(
      
      extract_annual_coefficients(model_fit),
      
      error = function(e) NULL
    )
    
    
    if (!is.null(annual_coefficients)) {
      
      annual_coefficients <- annual_coefficients %>%
        mutate(
          Training_Percentage = training_percent,
          Repetition = rep_number
        )
      
      coefficient_counter <- coefficient_counter + 1
      
      coefficient_results[[coefficient_counter]] <- annual_coefficients
    }
    
    
    # --------------------------------------------------------
    # 9.8. Progress message
    # --------------------------------------------------------
    
    if (rep_number %% 10 == 0) {
      
      cat(
        "Completed repetition",
        rep_number,
        "of",
        n_repetitions,
        "\n"
      )
    }
  }
}


# ============================================================
# 10. COMBINE VALIDATION RESULTS
# ============================================================

validation_results <- bind_rows(
  validation_results
)

coefficient_results <- bind_rows(
  coefficient_results
)


# Add full-model concordance as a separate reference row.

full_concordance_reference <- data.frame(
  Training_Percentage = 100,
  Repetition = NA_integer_,
  Concordance = full_model_concordance,
  N_Training_Sets = n_distinct(dw_validation$set_id),
  N_Test_Sets = NA_integer_,
  Warning = NA_character_,
  Error = NA_character_
)


# Save the full validation results.
# 
# write_csv(
#   validation_results,
#   file.path(
#     output_dir,
#     "holdout_validation_results.csv"
#   )
# )


# Save coefficient results.
# 
# write_csv(
#   coefficient_results,
#   file.path(
#     output_dir,
#     "holdout_annual_coefficients.csv"
#   )
# )


# Save full-model reference coefficients.

# write_csv(
#   full_model_coefficients,
#   file.path(
#     output_dir,
#     "full_model_annual_coefficients.csv"
#   )
# )


# ============================================================
# 11. SUMMARISE CONCORDANCE
# ============================================================

validation_summary <- validation_results %>%
  group_by(Training_Percentage) %>%
  summarise(
    
    Mean_Concordance = mean(
      Concordance,
      na.rm = TRUE
    ),
    
    SD_Concordance = sd(
      Concordance,
      na.rm = TRUE
    ),
    
    Min_Concordance = min(
      Concordance,
      na.rm = TRUE
    ),
    
    Max_Concordance = max(
      Concordance,
      na.rm = TRUE
    ),
    
    N_Successful = sum(
      is.finite(Concordance)
    ),
    
    N_Failed = sum(
      !is.finite(Concordance)
    ),
    
    .groups = "drop"
  ) %>%
  arrange(
    desc(Training_Percentage)
  )


# Add the full-model reference.

validation_summary <- bind_rows(
  
  validation_summary,
  
  data.frame(
    Training_Percentage = 100,
    Mean_Concordance = full_model_concordance,
    SD_Concordance = NA_real_,
    Min_Concordance = NA_real_,
    Max_Concordance = NA_real_,
    N_Successful = 1,
    N_Failed = 0
  )
  
) %>%
  arrange(
    desc(Training_Percentage)
  )


cat("\nCONCORDANCE SUMMARY\n")
cat("-------------------\n")

print(
  validation_summary
)


# write_csv(
#   validation_summary,
#   file.path(
#     output_dir,
#     "holdout_validation_summary.csv"
#   )
# )



# ============================================================
# SECTION 12:
# CONCORDANCE ACROSS TRAINING PERCENTAGES
#
# Mean +/- 1 standard deviation across repetitions
# Horizontal dashed line = full-model concordance
# ============================================================

training_breaks <- c(
  100, 95, 90, 80, 70, 60,
  50, 40, 30, 20, 10, 5
)


# Summarise repeated holdout concordance

concordance_summary <- validation_results %>%
  group_by(Training_Percentage) %>%
  summarise(
    
    N_repetitions = n(),
    
    N_successful = sum(
      is.finite(Concordance)
    ),
    
    Mean_concordance = ifelse(
      N_successful > 0,
      mean(Concordance, na.rm = TRUE),
      NA_real_
    ),
    
    SD_concordance = ifelse(
      N_successful > 1,
      sd(Concordance, na.rm = TRUE),
      0
    ),
    
    Minimum = ifelse(
      N_successful > 0,
      min(Concordance, na.rm = TRUE),
      NA_real_
    ),
    
    Maximum = ifelse(
      N_successful > 0,
      max(Concordance, na.rm = TRUE),
      NA_real_
    ),
    
    .groups = "drop"
  )


# Add the fully fitted model at 100%

full_concordance_row <- data.frame(
  
  Training_Percentage = 100,
  
  N_repetitions = 1,
  
  N_successful = 1,
  
  Mean_concordance = full_model_concordance,
  
  SD_concordance = 0,
  
  Minimum = full_model_concordance,
  
  Maximum = full_model_concordance
)


concordance_plot_data <- bind_rows(
  concordance_summary,
  full_concordance_row
) %>%
  arrange(
    desc(Training_Percentage)
  )


# Plot

p_concordance <- ggplot(
  concordance_plot_data,
  aes(
    x = Training_Percentage,
    y = Mean_concordance
  )
) +
  
  geom_errorbar(
    aes(
      ymin = Mean_concordance - SD_concordance,
      ymax = Mean_concordance + SD_concordance
    ),
    width = 1.2,
    linewidth = 0.5,
    colour = "steelblue"
  ) +
  
  geom_ribbon(
    aes(
      ymin = Mean_concordance - SD_concordance,
      ymax = Mean_concordance + SD_concordance
    ),
    fill = "steelblue",
    alpha = 0.20
  ) +
  
  geom_line(
    colour = "steelblue",
    linewidth = 0.9
  ) +
  
  geom_point(
    colour = "steelblue",
    size = 2.5
  ) +
  
  # Full-model horizontal reference line
  
  geom_hline(
    yintercept = full_model_concordance,
    linetype = "dashed",
    colour = "black",
    linewidth = 0.8
  ) +
  
  scale_x_reverse(
    breaks = training_breaks,
    limits = c(100, 5)
  ) +
  
  labs(
    x = "Percentage of sampling sets used for fitting (%)",
    y = "Concordance"
  ) +
  
  theme_bw() +
  
  theme(
    plot.title = element_text(
      face = "bold",
      size = 12
    ),
    axis.title = element_text(
      size = 11
    ),
    axis.text = element_text(
      size = 10
    ),
    panel.grid.minor = element_blank()
  )


print(p_concordance)


# Export

ggsave(
  file.path(
    output_dir,
    "holdout_concordance.png"
  ),
  p_concordance,
  width = 8,
  height = 5,
  dpi = 300
)

# ggsave(
#   file.path(
#     output_dir,
#     "holdout_concordance.pdf"
#   ),
#   p_concordance,
#   width = 8,
#   height = 5
# )


# ============================================================
# 13. SUMMARISE ANNUAL COEFFICIENTS
# ============================================================

annual_coefficient_summary <- coefficient_results %>%
  group_by(
    Training_Percentage,
    Year,
    Predictor
  ) %>%
  summarise(
    
    Mean_Coefficient = mean(
      Coefficient,
      na.rm = TRUE
    ),
    
    SD_Coefficient = sd(
      Coefficient,
      na.rm = TRUE
    ),
    
    N_Successful = sum(
      is.finite(Coefficient)
    ),
    
    .groups = "drop"
  ) %>%
  arrange(
    Predictor,
    Year,
    desc(Training_Percentage)
  )


cat("\nANNUAL COEFFICIENT SUMMARY\n")
cat("--------------------------\n")

print(
  annual_coefficient_summary,
  n = Inf
)


# write_csv(
#   annual_coefficient_summary,
#   file.path(
#     output_dir,
#     "holdout_annual_coefficient_summary.csv"
#   )
# )



# ============================================================
# SECTION 14:
# ANNUAL COEFFICIENT ESTIMATES
#
# Mean +/- 1 standard deviation across repetitions
# Horizontal dashed lines = full-model annual coefficients
# ============================================================


# ============================================================
# PREPARE COEFFICIENT DATA FOR PLOTTING
#
# Uses annual_coefficient_summary from Section 13.
# ============================================================

coefficient_plot_data <- annual_coefficient_summary %>%
  mutate(
    Training_percent = Training_Percentage,
    Year = as.character(Year)
  ) %>%
  filter(
    is.finite(Mean_Coefficient),
    is.finite(SD_Coefficient),
    N_Successful >= 2
  )


cat("\nCoefficient plotting dataset:\n")

print(
  as.data.frame(coefficient_plot_data),
  row.names = FALSE
)


# ============================================================
# PREDICTOR ORDER FOR THE COMBINED FIGURE
# ============================================================

plot_order <- c(
  "elevation",
  "slope",
  "EVI",
  "distRivers_12",
  "distRoads_both",
  "WnoPdist",
  "WPdist",
  "Sdist"
)


# ============================================================
# CREATE ONE PLOT PER PREDICTOR
# ============================================================

coefficient_plots <- list()


for (pred in plot_order) {
  
  plot_data <- coefficient_plot_data %>%
    filter(
      Predictor == pred,
      is.finite(Mean_Coefficient),
      is.finite(SD_Coefficient)
    )
  
  
  # Full-model annual coefficient reference values
  
  reference_lines <- full_model_coefficients %>%
    filter(
      Predictor == pred,
      is.finite(Coefficient)
    ) %>%
    mutate(
      Year = as.character(Year)
    )
  
  
  p <- ggplot(
    plot_data,
    aes(
      x = Training_percent,
      y = Mean_Coefficient,
      colour = Year,
      fill = Year,
      group = Year
    )
  ) +
    
    geom_errorbar(
      aes(
        ymin = Mean_Coefficient - SD_Coefficient,
        ymax = Mean_Coefficient + SD_Coefficient
      ),
      width = 1.2,
      linewidth = 0.4
    ) +
    
    geom_ribbon(
      aes(
        ymin = Mean_Coefficient - SD_Coefficient,
        ymax = Mean_Coefficient + SD_Coefficient
      ),
      alpha = 0.12,
      colour = NA
    ) +
    
    geom_line(
      linewidth = 0.8
    ) +
    
    geom_point(
      size = 2
    ) +
    
    # Full-model annual coefficient reference lines
    
    geom_hline(
      data = reference_lines,
      aes(
        yintercept = Coefficient,
        colour = Year
      ),
      inherit.aes = FALSE,
      linetype = "dashed",
      linewidth = 0.7,
      show.legend = FALSE
    ) +
    
    # Zero reference line
    
    geom_hline(
      yintercept = 0,
      linetype = "dotted",
      colour = "black",
      linewidth = 0.6
    ) +
    
    scale_x_reverse(
      breaks = training_breaks,
      limits = c(100, 5)
    ) +
    
    labs(
      x = "Percentage of sampling sets used for fitting (%)",
      y = "Annual coefficient estimate"
    ) +
    
    theme_bw() +
    
    theme(
      plot.title = element_blank(),
      axis.title = element_text(size = 10),
      axis.text = element_text(size = 9),
      legend.position = "right",
      panel.grid.minor = element_blank()
    )
  
  
  coefficient_plots[[pred]] <- p
}


# ============================================================
# COMBINE PLOTS INTO A 2 x 4 FIGURE
# ============================================================

combined_coefficient_plot <- patchwork::wrap_plots(
  coefficient_plots[plot_order],
  ncol = 4,
  nrow = 2,
  guides = "collect"
) +
  
  patchwork::plot_annotation(
    tag_levels = "a",
    tag_prefix = "",
    tag_suffix = ")"
  ) &
  
  theme(
    plot.tag = element_text(
      face = "bold",
      size = 12
    ),
    plot.tag.position = c(0.04, 0.98),
    plot.tag.location = "panel",
    legend.position = "right"
  )


print(combined_coefficient_plot)


# ============================================================
# EXPORT FIGURE
# ============================================================

ggsave(
  filename = file.path(
    output_dir,
    "Annual_coefficient_estimates.png"
  ),
  plot = combined_coefficient_plot,
  width = 18,
  height = 9,
  units = "in",
  dpi = 600,
  bg = "white"
)


# ggsave(
#   filename = file.path(
#     output_dir,
#     "Annual_coefficient_estimates.pdf"
#   ),
#   plot = combined_coefficient_plot,
#   width = 18,
#   height = 9,
#   units = "in",
#   bg = "white"
# )



# ============================================================
# 15. CHECK WARNINGS AND FAILED MODELS
# ============================================================

validation_check <- validation_results %>%
  group_by(
    Training_Percentage
  ) %>%
  summarise(
    
    Total_Repetitions = n(),
    
    Successful_Models = sum(
      is.finite(Concordance)
    ),
    
    Failed_Models = sum(
      !is.finite(Concordance)
    ),
    
    Models_With_Warnings = sum(
      !is.na(Warning) & Warning != ""
    ),
    
    .groups = "drop"
  ) %>%
  arrange(
    desc(Training_Percentage)
  )


cat("\nVALIDATION CHECK\n")
cat("----------------\n")

print(
  validation_check
)


# write_csv(
#   validation_check,
#   file.path(
#     output_dir,
#     "validation_check.csv"
#   )
# )
# 

# Export the individual warnings and errors.

warning_messages <- validation_results %>%
  filter(
    (!is.na(Warning) & Warning != "") |
      (!is.na(Error) & Error != "")
  )


# write_csv(
#   warning_messages,
#   file.path(
#     output_dir,
#     "validation_warnings_and_errors.csv"
#   )
# )


# ============================================================
# 16. SAVE THE COMPLETE RESULTS
# ============================================================
# 
# saveRDS(
#   list(
#     
#     validation_data = dw_validation,
#     
#     validation_results = validation_results,
#     
#     validation_summary = validation_summary,
#     
#     coefficient_results = coefficient_results,
#     
#     annual_coefficient_summary = annual_coefficient_summary,
#     
#     full_model = full_model,
#     
#     full_model_concordance = full_model_concordance,
#     
#     full_model_coefficients = full_model_coefficients,
#     
#     validation_check = validation_check,
#     
#     coefficient_plots = coefficient_plots,
#     
#     concordance_plot = p_concordance
#     
#   ),
#   file.path(
#     output_dir,
#     "repeated_holdout_validation_Model5.rds"
#   )
# )


# ============================================================
# 17. FINAL SUMMARY
# ============================================================

cat("\n\n")
cat("============================================\n")
cat("REPEATED HOLDOUT VALIDATION COMPLETED\n")
cat("============================================\n")

cat(
  "\nFull-model apparent concordance:",
  round(full_model_concordance, 4),
  "\n"
)

cat(
  "\nNumber of validation repetitions:",
  nrow(validation_results),
  "\n"
)

cat(
  "Successful validation models:",
  sum(is.finite(validation_results$Concordance)),
  "\n"
)

cat(
  "Failed validation models:",
  sum(!is.finite(validation_results$Concordance)),
  "\n"
)

cat(
  "\nResults saved in:",
  output_dir,
  "\n"
)

cat("\n")
print(validation_summary)

cat("\nVALIDATION CHECK\n")
print(validation_check)
