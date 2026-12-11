
# ============================================================
# WHITE RHINO POACHING:
# REPEATED HOLDOUT VALIDATION + FULL-MODEL REFERENCES
#
# Sensitivity of concordance and annual coefficients
# to training sample size
#
# Southern Kruger National Park, 2011-2017
#
# Holdout validation:
#   95%, 90%, 80%, 70%, 60%, 50%,
#   40%, 30%, 20%, 10%, 5%
#
# 100 repetitions per training proportion
#
# Full model:
#   Fitted separately using 100% of complete sampling sets
#   Apparent concordance and annual coefficients
#   Displayed as horizontal dashed reference lines
# ============================================================


# ============================================================
# 0. PACKAGES AND RANDOM SEED
# ============================================================

library(dplyr)
library(survival)
library(ggplot2)
library(tibble)

set.seed(420)



# ============================================================
# 1. DEFINE TRAINING PROPORTIONS AND REPETITIONS
# ============================================================

# IMPORTANT:
# 100% is deliberately excluded from repeated holdout
# validation. The full model is fitted separately below.

training_proportions <- c(
  0.95, 0.90, 0.80, 0.70, 0.60, 0.50,
  0.40, 0.30, 0.20, 0.10, 0.05
)

n_repetitions <- 100

training_percentages <- training_proportions * 100



# ============================================================
# 2. CHECK SAMPLING-SET STRUCTURE
#
# Sampling sets may contain:
#   - exactly 1 recorded incident
#   - between 1 and 5 available locations
#
# Complete-case filtering is applied at the observation level.
# Sampling sets are not required to contain all 5 controls.
# ============================================================

set_check <- dw_pooled %>%
  group_by(Year, stratum_pool) %>%
  summarise(
    n = n(),
    n_used = sum(used == 1),
    n_available = sum(used == 0),
    .groups = "drop"
  )


# Identify valid sampling sets:
# exactly one recorded incident and at least one available location

valid_set_check <- set_check %>%
  filter(
    n_used == 1,
    n_available >= 1
  )


# Identify invalid sampling sets

invalid_set_check <- set_check %>%
  filter(
    n_used != 1 |
      n_available < 1
  )


cat(
  "Valid sampling sets:",
  nrow(valid_set_check),
  "\n"
)

cat(
  "Invalid sampling sets:",
  nrow(invalid_set_check),
  "\n"
)


# ============================================================
# 3. PREPARE COMPLETE-CASE VALIDATION DATASET
#
# Retain observations with complete and finite environmental
# predictor values, then retain sampling sets containing
# exactly one incident and at least one available location.
# ============================================================

predictors <- c(
  "distRivers",
  "distRoads",
  "elevation",
  "WnoPdist",
  "WPdist",
  "Sdist",
  "slope",
  "EVI"
)


required_variables <- c(
  "used",
  "Year",
  "stratum_pool",
  predictors
)


# Remove observations with missing or non-finite predictors

dw_valid_rows <- dw_pooled %>%
  filter(
    complete.cases(
      across(all_of(required_variables))
    ),
    if_all(
      all_of(predictors),
      ~ is.finite(.x)
    )
  )


# Check the structure of sampling sets after complete-case filtering

complete_case_set_check <- dw_valid_rows %>%
  group_by(Year, stratum_pool) %>%
  summarise(
    n = n(),
    n_used = sum(used == 1),
    n_available = sum(used == 0),
    .groups = "drop"
  )


# Retain sets with exactly one recorded incident
# and at least one available location

valid_set_ids <- complete_case_set_check %>%
  filter(
    n_used == 1,
    n_available >= 1
  ) %>%
  select(Year, stratum_pool)


# Construct final validation dataset

dw_validation <- dw_valid_rows %>%
  semi_join(
    valid_set_ids,
    by = c("Year", "stratum_pool")
  ) %>%
  droplevels()


# ============================================================
# FINAL DATASET DIAGNOSTICS
# ============================================================

validation_check <- dw_validation %>%
  group_by(Year, stratum_pool) %>%
  summarise(
    n = n(),
    n_used = sum(used == 1),
    n_available = sum(used == 0),
    .groups = "drop"
  )


cat("\nFinal dataset:\n")

cat(
  "Total observations:",
  nrow(dw_validation),
  "\n"
)

cat(
  "Total sampling sets:",
  n_distinct(dw_validation$stratum_pool),
  "\n"
)

cat(
  "Recorded incidents:",
  sum(dw_validation$used == 1),
  "\n"
)

cat(
  "Available locations:",
  sum(dw_validation$used == 0),
  "\n"
)


# Confirm valid sampling-set structure

stopifnot(
  all(validation_check$n_used == 1),
  all(validation_check$n_available >= 1)
)


# Distribution of available locations per sampling set

cat("\nDistribution of available locations per set:\n")

print(
  table(validation_check$n_available)
)


# Sampling sets retained per year

cat("\nSampling sets retained per year:\n")

print(
  validation_check %>%
    count(Year, name = "N_sampling_sets")
)


# Observations retained per year

cat("\nObservations retained per year:\n")

print(
  dw_validation %>%
    group_by(Year) %>%
    summarise(
      N_observations = n(),
      N_incidents = sum(used == 1),
      N_available = sum(used == 0),
      .groups = "drop"
    )
)


# ============================================================
# 4. IDENTIFY SAMPLING SETS BY YEAR
# ============================================================

set_ids <- dw_validation %>%
  distinct(Year, stratum_pool)


sets_by_year <- split(
  as.character(set_ids$stratum_pool),
  as.character(set_ids$Year)
)


cat("\nComplete sampling sets per year:\n")

print(
  sapply(sets_by_year, length)
)


# ============================================================
# 5. DEFINE THE POOLED INTERACTION MODEL
# ============================================================

model_formula <- used ~
  Year:(distRivers + distRoads +
          elevation + WnoPdist + WPdist +
          Sdist + slope + EVI) +
  distRivers + distRoads +
  elevation + WnoPdist + WPdist +
  Sdist + slope + EVI


# ============================================================
# 6. FUNCTION TO CALCULATE SET-LEVEL CONCORDANCE
# ============================================================

calculate_set_concordance <- function(test_data, scores) {
  
  test_data$predicted_score <- scores
  
  set_results <- test_data %>%
    group_by(stratum_pool) %>%
    summarise(
      
      concordance = {
        
        case_value <- predicted_score[used == 1]
        
        control_values <- predicted_score[used == 0]
        
        mean(
          as.numeric(case_value > control_values) +
            0.5 * as.numeric(case_value == control_values)
        )
        
      },
      
      .groups = "drop"
    )
  
  mean(set_results$concordance)
}


# ============================================================
# 7. FIT THE FULL MODEL USING 100% OF COMPLETE SETS
# ============================================================

# This model is fitted separately from repeated holdout
# validation. It uses every complete sampling set.

full_model <- clogit(
  formula = model_formula,
  data = dw_validation,
  method = "approximate"
)


# Extract full-model coefficients

full_model_coefficients <- coef(full_model)


# Predict all observations using the full model

full_predictions <- predict(
  full_model,
  newdata = dw_validation,
  type = "lp"
)


# Calculate apparent (in-sample) concordance

full_concordance <- calculate_set_concordance(
  dw_validation,
  full_predictions
)


# Store full-model concordance

full_fit_summary <- tibble(
  
  Training = 1,
  
  Training_percentage = 100,
  
  Validation_percentage = 0,
  
  N_repetitions = 1,
  
  N_successful = 1,
  
  N_failed = 0,
  
  Mean_concordance = full_concordance,
  
  SD_concordance = NA_real_,
  
  Minimum = full_concordance,
  
  Maximum = full_concordance
  
)


cat("\nFull-model apparent concordance:\n")

print(full_fit_summary)


# ============================================================
# 8. DEFINE EXPECTED COEFFICIENTS
# ============================================================

# Use the coefficient names from the full model.

expected_terms <- names(full_model_coefficients)

coefficient_columns <- paste0(
  "Beta_",
  expected_terms
)


cat("\nExpected model coefficients:\n")

print(expected_terms)


# ============================================================
# 9. FUNCTION TO PERFORM ONE HOLDOUT ANALYSIS
# ============================================================

run_holdout <- function(training_prop, repetition) {
  
  # ----------------------------------------------------------
  # Randomly allocate sampling sets within each year
  # ----------------------------------------------------------
  
  test_sets <- unlist(
    lapply(sets_by_year, function(ids) {
      
      n_sets <- length(ids)
      
      n_test <- round(
        n_sets * (1 - training_prop)
      )
      
      n_test <- max(
        1,
        min(n_test, n_sets - 1)
      )
      
      sample(
        ids,
        size = n_test,
        replace = FALSE
      )
      
    }),
    use.names = FALSE
  )
  
  
  # ----------------------------------------------------------
  # Allocate complete sampling sets
  # ----------------------------------------------------------
  
  test_data <- dw_validation %>%
    filter(
      as.character(stratum_pool) %in% test_sets
    )
  
  train_data <- dw_validation %>%
    filter(
      !(as.character(stratum_pool) %in% test_sets)
    )
  
  
  # ----------------------------------------------------------
  # Initialise warning and error records
  # ----------------------------------------------------------
  
  fit_warnings <- character(0)
  
  fit_error <- NA_character_
  
  
  # ----------------------------------------------------------
  # Fit model and capture convergence warnings
  # ----------------------------------------------------------
  
  fitted_model <- tryCatch(
    
    withCallingHandlers(
      
      clogit(
        formula = model_formula,
        data = train_data,
        method = "approximate"
      ),
      
      warning = function(w) {
        
        fit_warnings <<- c(
          fit_warnings,
          conditionMessage(w)
        )
        
        invokeRestart("muffleWarning")
        
      }
    ),
    
    error = function(e) {
      
      fit_error <<- conditionMessage(e)
      
      NULL
      
    }
  )
  
  
  # ----------------------------------------------------------
  # Initialise result
  # ----------------------------------------------------------
  
  result <- data.frame(
    
    Training = training_prop,
    
    Repetition = repetition,
    
    Concordance = NA_real_,
    
    N_train_sets = n_distinct(train_data$stratum_pool),
    
    N_test_sets = n_distinct(test_data$stratum_pool),
    
    Fit_warning = length(fit_warnings) > 0,
    
    Fit_warnings = paste(
      unique(fit_warnings),
      collapse = " | "
    ),
    
    Fit_error = ifelse(
      is.na(fit_error),
      "",
      fit_error
    ),
    
    check.names = FALSE
    
  )
  
  
  # Initialise all coefficient estimates as NA
  
  for (column in coefficient_columns) {
    
    result[[column]] <- NA_real_
    
  }
  
  
  # Return result if model fitting failed
  
  if (is.null(fitted_model)) {
    
    return(result)
    
  }
  
  
  # ----------------------------------------------------------
  # Extract and retain coefficient estimates
  # ----------------------------------------------------------
  
  coefficient_estimates <- coef(fitted_model)
  
  matching_terms <- intersect(
    names(coefficient_estimates),
    expected_terms
  )
  
  
  for (term in matching_terms) {
    
    result[[paste0("Beta_", term)]] <-
      unname(coefficient_estimates[term])
    
  }
  
  
  # ----------------------------------------------------------
  # Predict linear predictor for held-out observations
  # ----------------------------------------------------------
  
  predictions <- tryCatch(
    
    predict(
      fitted_model,
      newdata = test_data,
      type = "lp"
    ),
    
    error = function(e) NULL
    
  )
  
  
  # ----------------------------------------------------------
  # Calculate validation concordance
  # ----------------------------------------------------------
  
  if (
    !is.null(predictions) &&
    length(predictions) == nrow(test_data) &&
    all(is.finite(predictions))
  ) {
    
    result$Concordance <- calculate_set_concordance(
      test_data,
      predictions
    )
    
  }
  
  
  result
  
}


# ============================================================
# 10. RUN REPEATED HOLDOUT VALIDATION
# ============================================================

validation_results <- do.call(
  
  rbind,
  
  lapply(training_proportions, function(prop) {
    
    message(
      "Evaluating training proportion: ",
      prop * 100,
      "%"
    )
    
    do.call(
      
      rbind,
      
      lapply(seq_len(n_repetitions), function(i) {
        
        run_holdout(
          training_prop = prop,
          repetition = i
        )
        
      })
      
    )
    
  })
  
)


rownames(validation_results) <- NULL


# Check results

cat("\nDimensions of validation results:\n")

print(dim(validation_results))


# Check successful predictions and fitting warnings

validation_diagnostics <- validation_results %>%
  group_by(Training) %>%
  summarise(
    
    N_repetitions = n(),
    
    N_successful = sum(
      is.finite(Concordance)
    ),
    
    N_failed = sum(
      !is.finite(Concordance)
    ),
    
    N_fits_with_warnings = sum(Fit_warning),
    
    .groups = "drop"
    
  ) %>%
  mutate(
    Training_percentage = Training * 100
  )


print(validation_diagnostics, n = Inf)


# ============================================================
# 11. SUMMARISE HOLDOUT CONCORDANCE
# ============================================================

validation_summary <- validation_results %>%
  
  group_by(Training) %>%
  
  summarise(
    
    N_repetitions = n(),
    
    N_successful = sum(
      is.finite(Concordance)
    ),
    
    N_failed = sum(
      !is.finite(Concordance)
    ),
    
    N_fits_with_warnings = sum(Fit_warning),
    
    Mean_concordance = if (
      any(is.finite(Concordance))
    ) {
      
      mean(
        Concordance[is.finite(Concordance)]
      )
      
    } else {
      
      NA_real_
      
    },
    
    SD_concordance = if (
      sum(is.finite(Concordance)) > 1
    ) {
      
      sd(
        Concordance[is.finite(Concordance)]
      )
      
    } else {
      
      NA_real_
      
    },
    
    Minimum = if (
      any(is.finite(Concordance))
    ) {
      
      min(
        Concordance[is.finite(Concordance)]
      )
      
    } else {
      
      NA_real_
      
    },
    
    Maximum = if (
      any(is.finite(Concordance))
    ) {
      
      max(
        Concordance[is.finite(Concordance)]
      )
      
    } else {
      
      NA_real_
      
    },
    
    .groups = "drop"
    
  ) %>%
  
  mutate(
    
    Training_percentage = 100 * Training,
    
    Validation_percentage = 100 * (1 - Training)
    
  ) %>%
  
  arrange(desc(Training))


cat("\nRepeated holdout concordance:\n")

print(validation_summary, n = Inf)

# Extract unique warning messages, with training proportions
warning_messages <- validation_results %>%
  filter(Fit_warning) %>%
  distinct(
    Training,
    Repetition,
    Fit_warnings
  ) %>%
  arrange(desc(Training))

cat("\nWarnings recorded during repeated model fitting:\n")

print(as.data.frame(warning_messages),
      row.names = FALSE)

validation_diagnostics <- validation_results %>%
  group_by(Training) %>%
  summarise(
    N_repetitions = n(),
    N_fits_with_warnings = sum(Fit_warning),
    N_fits_with_errors = sum(Fit_error != ""),
    N_successful_concordance = sum(is.finite(Concordance)),
    N_failed_concordance = sum(!is.finite(Concordance)),
    .groups = "drop"
  ) %>%
  mutate(
    Training_percentage = 100 * Training
  ) %>%
  arrange(desc(Training_percentage))

print(validation_diagnostics, n = Inf)

fitting_errors <- validation_results %>%
  filter(Fit_error != "") %>%
  select(
    Training,
    Repetition,
    Fit_error
  )

cat("\nFitting errors:\n")

print(fitting_errors, n = Inf)

coefficient_diagnostics <- validation_results %>%
  select(
    Training,
    Repetition,
    all_of(coefficient_columns)
  ) %>%
  tidyr::pivot_longer(
    cols = all_of(coefficient_columns),
    names_to = "Coefficient",
    values_to = "Estimate"
  ) %>%
  group_by(Training) %>%
  summarise(
    N_coefficient_estimates = n(),
    N_missing = sum(is.na(Estimate)),
    N_nonfinite = sum(!is.finite(Estimate)),
    .groups = "drop"
  ) %>%
  mutate(
    Training_percentage = 100 * Training
  ) %>%
  arrange(desc(Training_percentage))

print(coefficient_diagnostics, n = Inf)

# ============================================================
# 12. COMBINE HOLDOUT AND FULL-MODEL CONCORDANCE
# ============================================================

concordance_plot_data <- bind_rows(
  validation_summary,
  full_fit_summary
) %>%
  arrange(desc(Training_percentage))


cat("\nCombined concordance results:\n")

print(concordance_plot_data, n = Inf)


# ============================================================
# 13. DEFINE PREDICTORS AND YEAR LEVELS
# ============================================================

predictors <- c(
  "distRivers",
  "distRoads",
  "elevation",
  "WnoPdist",
  "WPdist",
  "Sdist",
  "slope",
  "EVI"
)


year_levels <- levels(
  droplevels(factor(dw_validation$Year))
)


reference_year <- year_levels[1]


cat(
  "\nReference year:",
  reference_year,
  "\n"
)


stopifnot(
  reference_year == "2011"
)


# ============================================================
# 13A. CALCULATE FULL-MODEL ANNUAL COEFFICIENTS
#
# Annual coefficients derived from the full model fitted
# using 100% of complete sampling sets.
#
# Reference year: 2011
# Other years: main effect + year interaction
# ============================================================

full_annual_coefficients <- data.frame()

for (predictor in predictors) {
  
  main_term <- predictor
  
  if (!main_term %in% names(full_model_coefficients)) {
    stop("Main-effect coefficient not found: ", main_term)
  }
  
  for (year in year_levels) {
    
    if (year == reference_year) {
      
      annual_estimate <- unname(
        full_model_coefficients[main_term]
      )
      
    } else {
      
      interaction_candidates <- c(
        paste0("Year", year, ":", predictor),
        paste0(predictor, ":Year", year)
      )
      
      interaction_term <- interaction_candidates[
        interaction_candidates %in%
          names(full_model_coefficients)
      ]
      
      if (length(interaction_term) != 1) {
        stop(
          "Interaction coefficient not found for ",
          predictor, " in ", year
        )
      }
      
      annual_estimate <-
        unname(full_model_coefficients[main_term]) +
        unname(full_model_coefficients[interaction_term])
      
    }
    
    full_annual_coefficients <- bind_rows(
      full_annual_coefficients,
      tibble(
        Training = 1,
        Training_percentage = 100,
        Predictor = predictor,
        Year = as.character(year),
        Estimate = annual_estimate
      )
    )
  }
}

cat("\nFull-model annual coefficients:\n")

print(as.data.frame(full_annual_coefficients),
      row.names = FALSE)

# ============================================================
# SECTION 14A:
# PREPARE VALIDATION DATASET
#
# Retain sampling sets with:
#   - exactly one recorded incident
#   - at least one available location
#
# Exclude rows with missing environmental predictors
# ============================================================

required_variables <- c(
  "used", "Year", "stratum_pool", predictors
)

# Retain rows with complete and finite predictor values
dw_valid_rows <- dw_pooled %>%
  filter(
    complete.cases(across(all_of(required_variables))),
    if_all(all_of(predictors), ~ is.finite(.x))
  )

# Diagnose the number of cases and controls in each set
set_diagnostics <- dw_valid_rows %>%
  group_by(Year, stratum_pool) %>%
  summarise(
    N_cases = sum(used == 1),
    N_controls = sum(used == 0),
    .groups = "drop"
  )

# Retain sets with exactly one case and at least one control
valid_set_ids <- set_diagnostics %>%
  filter(
    N_cases == 1,
    N_controls >= 1
  ) %>%
  select(Year, stratum_pool)

# Construct the expanded validation dataset
dw_validation <- dw_valid_rows %>%
  semi_join(
    valid_set_ids,
    by = c("Year", "stratum_pool")
  )

# Final diagnostics
final_set_diagnostics <- dw_validation %>%
  group_by(Year, stratum_pool) %>%
  summarise(
    N_cases = sum(used == 1),
    N_controls = sum(used == 0),
    .groups = "drop"
  )

cat("\nNumber of retained sampling sets:\n")
print(nrow(final_set_diagnostics))

cat("\nNumber of sampling sets by number of controls:\n")
print(table(final_set_diagnostics$N_controls))

cat("\nNumber of sampling sets by year:\n")
print(
  final_set_diagnostics %>%
    count(Year, name = "N_sets")
)

cat("\nTotal observations:\n")
print(nrow(dw_validation))

cat("\nTotal incidents:\n")
print(sum(dw_validation$used == 1))

cat("\nTotal available locations:\n")
print(sum(dw_validation$used == 0))

# ============================================================
# SECTION 14B:
# GENERAL SET-LEVEL CONCORDANCE FUNCTION
#
# Supports variable numbers of available locations
# Ties count as 0.5
# ============================================================

calculate_set_concordance <- function(data, predictions) {
  
  concordance_data <- data %>%
    mutate(
      .prediction = as.numeric(predictions)
    )
  
  set_concordance <- concordance_data %>%
    group_by(Year, stratum_pool) %>%
    summarise(
      
      case_prediction = .prediction[used == 1],
      
      control_predictions = list(
        .prediction[used == 0]
      ),
      
      .groups = "drop"
      
    ) %>%
    rowwise() %>%
    mutate(
      
      Concordance = {
        
        control_values <- unlist(control_predictions)
        
        mean(case_prediction > control_values) +
          0.5 * mean(case_prediction == control_values)
        
      }
      
    ) %>%
    ungroup()
  
  mean(set_concordance$Concordance, na.rm = TRUE)
}

# ============================================================
# SECTION 14C:
# REBUILD SAMPLING-SET IDENTIFIERS
# ============================================================

set_ids <- dw_validation %>%
  distinct(Year, stratum_pool)

sets_by_year <- split(
  set_ids$stratum_pool,
  as.character(set_ids$Year)
)

cat("\nNumber of sampling sets by year:\n")
print(sapply(sets_by_year, length))


# ============================================================
# 15. CALCULATE ANNUAL COEFFICIENTS FOR EVERY HOLDOUT
#     REPETITION
# ============================================================

annual_coefficient_list <- list()

counter <- 1


for (predictor in predictors) {
  
  # Main-effect coefficient column
  
  main_column <- paste0(
    "Beta_",
    predictor
  )
  
  
  if (!main_column %in% names(validation_results)) {
    
    stop(
      "Main-effect coefficient not found: ",
      main_column
    )
    
  }
  
  
  for (year in year_levels) {
    
    # --------------------------------------------------------
    # Reference year: main effect only
    # --------------------------------------------------------
    
    if (year == reference_year) {
      
      annual_estimate <- validation_results[[main_column]]
      
    } else {
      
      # ------------------------------------------------------
      # Identify interaction coefficient
      # ------------------------------------------------------
      
      interaction_candidates <- c(
        
        paste0(
          "Beta_Year",
          year,
          ":",
          predictor
        ),
        
        paste0(
          "Beta_",
          predictor,
          ":Year",
          year
        )
        
      )
      
      
      interaction_column <- interaction_candidates[
        interaction_candidates %in% names(validation_results)
      ]
      
      
      if (length(interaction_column) == 1) {
        
        annual_estimate <-
          
          validation_results[[main_column]] +
          
          validation_results[[interaction_column]]
        
      } else {
        
        # If an interaction is unavailable in a particular
        # fitted model, retain NA for that annual estimate.
        
        annual_estimate <- rep(
          NA_real_,
          nrow(validation_results)
        )
        
      }
      
    }
    
    
    # --------------------------------------------------------
    # Store annual coefficient for every repetition
    # --------------------------------------------------------
    
    annual_coefficient_list[[counter]] <- data.frame(
      
      Training = validation_results$Training,
      
      Training_percentage =
        100 * validation_results$Training,
      
      Repetition = validation_results$Repetition,
      
      Predictor = predictor,
      
      Year = year,
      
      Estimate = as.numeric(annual_estimate),
      
      Fit_warning = validation_results$Fit_warning
      
    )
    
    
    counter <- counter + 1
    
  }
  
}


annual_coefficient_results <- do.call(
  rbind,
  annual_coefficient_list
)


rownames(annual_coefficient_results) <- NULL


cat("\nAnnual coefficient results:\n")

print(head(annual_coefficient_results))


# Check number of annual coefficient estimates

print(
  annual_coefficient_results %>%
    count(Predictor, Year)
)


# ============================================================
# 16. SUMMARISE ANNUAL COEFFICIENT STABILITY
# ============================================================

coefficient_summary <- annual_coefficient_results %>%
  
  group_by(
    
    Training,
    
    Training_percentage,
    
    Predictor,
    
    Year
    
  ) %>%
  
  summarise(
    
    N_repetitions = n(),
    
    N_finite = sum(
      is.finite(Estimate)
    ),
    
    N_nonfinite = sum(
      !is.finite(Estimate)
    ),
    
    N_fits_with_warnings = sum(Fit_warning),
    
    Mean_estimate = if (
      any(is.finite(Estimate))
    ) {
      
      mean(
        Estimate[is.finite(Estimate)]
      )
      
    } else {
      
      NA_real_
      
    },
    
    SD_estimate = if (
      sum(is.finite(Estimate)) > 1
    ) {
      
      sd(
        Estimate[is.finite(Estimate)]
      )
      
    } else {
      
      NA_real_
      
    },
    
    Minimum = if (
      any(is.finite(Estimate))
    ) {
      
      min(
        Estimate[is.finite(Estimate)]
      )
      
    } else {
      
      NA_real_
      
    },
    
    Maximum = if (
      any(is.finite(Estimate))
    ) {
      
      max(
        Estimate[is.finite(Estimate)]
      )
      
    } else {
      
      NA_real_
      
    },
    
    .groups = "drop"
    
  ) %>%
  
  arrange(
    Predictor,
    Year,
    desc(Training)
  )


cat("\nAnnual coefficient stability summary:\n")

print(coefficient_summary, n = Inf)


# ============================================================
# SECTION 17:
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
  group_by(Training) %>%
  summarise(
    N_repetitions = n(),
    N_successful = sum(is.finite(Concordance)),
    
    Mean_concordance = ifelse(
      N_successful > 0,
      mean(Concordance, na.rm = TRUE),
      NA_real_
    ),
    
    SD_concordance = ifelse(
      N_successful > 1,
      sd(Concordance, na.rm = TRUE),
      NA_real_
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
  ) %>%
  mutate(
    Training_percent = Training * 100
  )

# Add the fully fitted model at 100%
full_concordance_row <- data.frame(
  Training = 1,
  N_repetitions = 1,
  N_successful = 1,
  Mean_concordance = full_concordance,
  SD_concordance = 0,
  Minimum = full_concordance,
  Maximum = full_concordance,
  Training_percent = 100
)

concordance_plot_data <- bind_rows(
  concordance_summary,
  full_concordance_row
) %>%
  arrange(desc(Training_percent))

# Plot
p_concordance <- ggplot(
  concordance_plot_data,
  aes(
    x = Training_percent,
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
    yintercept = full_concordance,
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
    y = "Concordance",
    #title = "Concordance across training sample sizes",
    #subtitle = paste(
    #  "Mean +/- 1 standard deviation across repetitions;",
    #  "dashed line = full-model concordance"
    #),
    #caption = paste(
    #  "The horizontal dashed line represents the apparent",
    #  "concordance of the fully fitted model (100%)."
    #)
  ) +
  
  theme_bw() +
  
  theme(
    plot.title = element_text(face = "bold", size = 12),
    axis.title = element_text(size = 11),
    axis.text = element_text(size = 10),
    panel.grid.minor = element_blank()
  )

print(p_concordance)


predictor_labels <- c(
  distRivers = "Distance to rivers",
  distRoads  = "Distance to roads",
  elevation  = "Elevation",
  WnoPdist   = "Distance to western boundary (without private reserves)",
  WPdist     = "Distance to western boundary (including private reserves)",
  Sdist      = "Distance to southern boundary",
  slope      = "Slope",
  EVI        = "Enhanced Vegetation Index"
)

# ============================================================
# SECTION 18:
# ANNUAL COEFFICIENT ESTIMATES
#
# Mean +/- 1 standard deviation across repetitions
# Horizontal dashed lines = full-model annual coefficients
# ============================================================

# ============================================================
# PREPARE COEFFICIENT DATA FOR PLOTTING
#
# Uses the annual coefficient summaries calculated in Section 16.
# Training_percent is the x-axis variable used in Section 18.
# ============================================================

coefficient_plot_data <- coefficient_summary %>%
  mutate(
    Training_percent = Training_percentage
  ) %>%
  filter(
    is.finite(Mean_estimate),
    is.finite(SD_estimate),
    N_finite >= 2
  )

cat("\nCoefficient plotting dataset:\n")

print(
  as.data.frame(coefficient_plot_data),
  row.names = FALSE
)


# Predictor order for the combined figure
plot_order <- c(
  "elevation",
  "slope",
  "EVI",
  "distRivers",
  "distRoads",
  "WnoPdist",
  "WPdist",
  "Sdist"
)

# Create one plot per predictor
coefficient_plots <- list()

for (pred in plot_order) {
  
  plot_data <- coefficient_plot_data %>%
    filter(
      Predictor == pred,
      is.finite(Mean_estimate),
      is.finite(SD_estimate)
    )
  
  # Full-model annual coefficient reference values
  reference_lines <- full_annual_coefficients %>%
    filter(
      Predictor == pred,
      is.finite(Estimate)
    ) %>%
    mutate(
      Year = as.character(Year)
    )
  
  p <- ggplot(
    plot_data,
    aes(
      x = Training_percent,
      y = Mean_estimate,
      colour = Year,
      fill = Year,
      group = Year
    )
  ) +
    
    geom_errorbar(
      aes(
        ymin = Mean_estimate - SD_estimate,
        ymax = Mean_estimate + SD_estimate
      ),
      width = 1.2,
      linewidth = 0.4
    ) +
    
    geom_ribbon(
      aes(
        ymin = Mean_estimate - SD_estimate,
        ymax = Mean_estimate + SD_estimate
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
        yintercept = Estimate,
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

# Combine plots into a 2 x 4 figure
combined_coefficient_plot <- patchwork::wrap_plots(
  coefficient_plots[plot_order],
  ncol = 4,
  nrow = 2,
  guides = "collect"
) +
  patchwork::plot_annotation(
    tag_levels = "a",
    tag_prefix = ,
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


ggsave(
  filename = "Annual_coefficient_estimates.png",
  plot = combined_coefficient_plot,
  width = 18,
  height = 9,
  units = "in",
  dpi = 600,
  bg = "white"
)







# ============================================================
# SECTION 19:
# CALCULATE PERCENTAGE DIFFERENCES
#
# Reference = fully fitted model at 100%
# ============================================================

# ------------------------------------------------------------
# 19A. Concordance percentage differences
# ------------------------------------------------------------

concordance_percentage_data <- concordance_summary %>%
  mutate(
    Training_percent = Training * 100,
    
    Percentage_difference =
      100 * (Mean_concordance - full_concordance) /
      abs(full_concordance),
    
    Percentage_SD =
      100 * SD_concordance /
      abs(full_concordance)
  )

# Add the full-model reference at 100%
full_concordance_percentage <- data.frame(
  Training = 1,
  Training_percent = 100,
  N_repetitions = 1,
  N_successful = 1,
  Mean_concordance = full_concordance,
  SD_concordance = 0,
  Percentage_difference = 0,
  Percentage_SD = 0
)

concordance_percentage_plot_data <- bind_rows(
  concordance_percentage_data,
  full_concordance_percentage
) %>%
  arrange(desc(Training_percent))


# ------------------------------------------------------------
# 19B. Annual coefficient percentage differences
# ------------------------------------------------------------


# Predictor order for the combined figure
plot_order <- c(
  "elevation",
  "slope",
  "EVI",
  "distRivers",
  "distRoads",
  "WnoPdist",
  "WPdist",
  "Sdist"
)

# Create one plot per predictor
coefficient_percentage_plots <- list()

for (pred in plot_order) {
  
  plot_data <- coefficient_percentage_plot_data %>%
    filter(
      Predictor == pred,
      is.finite(Percentage_difference),
      is.finite(Percentage_SD)
    )
  
  p <- ggplot(
    plot_data,
    aes(
      x = Training_percent,
      y = Percentage_difference,
      colour = Year,
      fill = Year,
      group = Year
    )
  ) +
    
    # Standard deviation error bars
    geom_errorbar(
      aes(
        ymin = Percentage_difference - Percentage_SD,
        ymax = Percentage_difference + Percentage_SD
      ),
      width = 1.2,
      linewidth = 0.4
    ) +
    
    # Standard deviation ribbons
    geom_ribbon(
      aes(
        ymin = Percentage_difference - Percentage_SD,
        ymax = Percentage_difference + Percentage_SD
      ),
      alpha = 0.12,
      colour = NA
    ) +
    
    # Connect estimates across training proportions
    geom_line(
      linewidth = 0.8
    ) +
    
    # Mean percentage differences
    geom_point(
      size = 2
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
      y = "Percentage difference from full-model coefficient (%)"
    ) +
    
    theme_bw() +
    
    theme(
      plot.title = element_blank(),
      axis.title = element_text(size = 10),
      axis.text = element_text(size = 9),
      legend.position = "right",
      panel.grid.minor = element_blank()
    )
  
  coefficient_percentage_plots[[pred]] <- p
}

# ------------------------------------------------------------
# Combine plots into a 2 x 4 figure
# ------------------------------------------------------------

combined_coefficient_percentage_plot <- patchwork::wrap_plots(
  coefficient_percentage_plots[plot_order],
  ncol = 4,
  nrow = 2,
  guides = "collect"
) +
  
  patchwork::plot_annotation(
    tag_levels = "a",
    tag_prefix = "(",
    tag_suffix = ")"
  ) &
  
  theme(
    plot.tag = element_text(
      face = "bold",
      size = 12
    ),
    plot.tag.position = c(0.02, 0.98),
    plot.tag.location = "panel",
    legend.position = "right"
  )

# Display combined figure
print(combined_coefficient_percentage_plot)

# ------------------------------------------------------------
# Automatically save the combined figure
# ------------------------------------------------------------

ggsave(
  filename = "Annual_coefficient_percentage_differences.png",
  plot = combined_coefficient_percentage_plot,
  width = 18,
  height = 9,
  units = "in",
  dpi = 600,
  bg = "white"
)
# ============================================================
# SECTION 20:
# PERCENTAGE DIFFERENCE IN CONCORDANCE
#
# Mean +/- 1 standard deviation across repetitions
# Reference = fully fitted model
# ============================================================

p_concordance_percentage <- ggplot(
  concordance_percentage_plot_data,
  aes(
    x = Training_percent,
    y = Percentage_difference
  )
) +
  
  geom_errorbar(
    aes(
      ymin = Percentage_difference - Percentage_SD,
      ymax = Percentage_difference + Percentage_SD
    ),
    width = 1.2,
    linewidth = 0.5,
    colour = "steelblue"
  ) +
  
  geom_ribbon(
    aes(
      ymin = Percentage_difference - Percentage_SD,
      ymax = Percentage_difference + Percentage_SD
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
  
  geom_hline(
    yintercept = 0,
    linetype = "dashed",
    colour = "black",
    linewidth = 0.7
  ) +
  
  scale_x_reverse(
    breaks = training_breaks,
    limits = c(95, 5)
  ) +
  
  labs(
    x = "Percentage of sampling sets used for fitting (%)",
    y = "Difference from full-model concordance (%)",
    title = "Percentage difference in concordance",
    subtitle = "Mean +/- 1 standard deviation across repetitions",
    caption = paste(
      "The horizontal dashed line represents the fully fitted model.",
      "The 100% value has zero percentage difference."
    )
  ) +
  
  theme_bw() +
  
  theme(
    plot.title = element_text(face = "bold", size = 12),
    axis.title = element_text(size = 11),
    axis.text = element_text(size = 10),
    panel.grid.minor = element_blank()
  )

print(p_concordance_percentage)

# ============================================================
# SECTION 21:
# PERCENTAGE DIFFERENCE IN ANNUAL COEFFICIENTS
#
# Mean +/- 1 standard deviation across repetitions
# Reference = full-model annual coefficients
#
# Y-axis limits calculated using training percentages
# from 95% to 40% only
# ============================================================

coefficient_percentage_plots <- list()

for (pred in predictors) {
  
  plot_data <- coefficient_percentage_plot_data %>%
    filter(
      Predictor == pred,
      is.finite(Percentage_difference),
      is.finite(Percentage_SD)
    )
  
  # ----------------------------------------------------------
  # Calculate y-axis limits using 95% to 20% only
  # ----------------------------------------------------------
  
  y_axis_data <- plot_data %>%
    filter(
      Training_percent >= 40,
      Training_percent <= 95
    )
  
  y_min <- min(
    y_axis_data$Percentage_difference -
      y_axis_data$Percentage_SD,
    na.rm = TRUE
  )
  
  y_max <- max(
    y_axis_data$Percentage_difference +
      y_axis_data$Percentage_SD,
    na.rm = TRUE
  )
  
  # Add a small margin (5%) to the calculated limits
  y_range <- y_max - y_min
  
  y_min <- y_min - 0.05 * y_range
  y_max <- y_max + 0.05 * y_range
  
  # Ensure zero remains visible
  y_min <- min(y_min, 0)
  y_max <- max(y_max, 0)
  
  # ----------------------------------------------------------
  # Plot
  # ----------------------------------------------------------
  
  p <- ggplot(
    plot_data,
    aes(
      x = Training_percent,
      y = Percentage_difference,
      colour = Year,
      fill = Year,
      group = Year
    )
  ) +
    
    geom_ribbon(
      aes(
        ymin = Percentage_difference - Percentage_SD,
        ymax = Percentage_difference + Percentage_SD
      ),
      alpha = 0.12,
      colour = NA
    ) +
    
    geom_errorbar(
      aes(
        ymin = Percentage_difference - Percentage_SD,
        ymax = Percentage_difference + Percentage_SD
      ),
      width = 1.2,
      linewidth = 0.4
    ) +
    
    geom_line(
      linewidth = 0.8
    ) +
    
    geom_point(
      size = 2
    ) +
    
    geom_hline(
      yintercept = 0,
      linetype = "dashed",
      colour = "black",
      linewidth = 0.7
    ) +
    
    scale_x_reverse(
      breaks = c(95, 90, 80, 70, 60, 50, 40),
      limits = c(95, 40)
    ) +
    
    coord_cartesian(
      ylim = c(y_min, y_max)
    ) +
    
    labs(
      x = "Percentage of sampling sets used for fitting (%)",
      y = "Difference from full-model coefficient (%)",
      title = predictor_labels[pred]
      #paste(
      #   "Percentage difference in annual coefficients:",
      #   pred
      # ),
      # subtitle = paste(
      #   "Mean +/- 1 standard deviation;",
      #   "y-axis limits based on training percentages from 95% to 20%"
      # ),
      # colour = "Year",
      # fill = "Year",
      # caption = paste(
      #   "The horizontal dashed line represents the full-model coefficient.",
      #   "Observations at 10% and 5% are outside the displayed x-axis range."
      # )
    ) +
    
    theme_bw() +
    
    theme(
      plot.title = element_text(face = "bold", size = 12),
      axis.title = element_text(size = 11),
      axis.text = element_text(size = 10),
      legend.position = "right",
      panel.grid.minor = element_blank()
    )
  
  coefficient_percentage_plots[[pred]] <- p
  
  print(p)
}





# ============================================================
# SECTION 22:
# COMPREHENSIVE RESULTS TABLES
#
# Tables for interpretation and manuscript preparation
#
# Table 1: Dataset and sampling-set characteristics
# Table 2: Repeated holdout concordance
# Table 3: Full-model annual coefficients
# Table 4: Annual coefficient stability
# Table 5: Percentage differences from full-model coefficients
# Table 6: Model fitting diagnostics
# Table 7: Detailed coefficient estimates by repetition
# ============================================================


# ============================================================
# 22A. DATASET AND SAMPLING-SET CHARACTERISTICS
# ============================================================

table_1_dataset <- validation_check %>%
  
  group_by(Year) %>%
  
  summarise(
    N_sampling_sets = n(),
    
    N_observations = sum(n),
    
    N_incidents = sum(n_used),
    
    N_available_locations = sum(n_available),
    
    Mean_controls_per_set = mean(n_available),
    
    .groups = "drop"
  ) %>%
  
  arrange(Year)

# Add overall totals

table_1_total <- validation_check %>%
  summarise(
    Year = "Total",
    N_sampling_sets = n(),
    N_observations = sum(n),
    N_incidents = sum(n_used),
    N_available_locations = sum(n_available),
    Mean_controls_per_set = mean(n_available)
  )

table_1_dataset <- bind_rows(
  table_1_dataset,
  table_1_total
)

cat("\n\n============================================================\n")
cat("TABLE 1. DATASET AND SAMPLING-SET CHARACTERISTICS\n")
cat("============================================================\n")

print(table_1_dataset, n = Inf)


# ============================================================
# 22B. REPEATED HOLDOUT CONCORDANCE
# ============================================================

table_2_concordance <- concordance_summary %>%
  
  transmute(
    Training_percentage = Training_percent,
    
    Validation_percentage = 100 - Training_percent,
    
    N_repetitions,
    
    N_successful,
    
    N_failed = N_repetitions - N_successful,
    
    Mean_concordance,
    
    SD_concordance,
    
    Minimum,
    
    Maximum
  ) %>%
  
  arrange(desc(Training_percentage))

# Add the full-model apparent concordance

table_2_full <- tibble(
  
  Training_percentage = 100,
  
  Validation_percentage = 0,
  
  N_repetitions = 1L,
  
  N_successful = 1L,
  
  N_failed = 0L,
  
  Mean_concordance = full_concordance,
  
  SD_concordance = NA_real_,
  
  Minimum = full_concordance,
  
  Maximum = full_concordance
  
)

table_2_concordance <- bind_rows(
  table_2_full,
  table_2_concordance
)

cat("\n\n============================================================\n")
cat("TABLE 2. CONCORDANCE ACROSS TRAINING SAMPLE SIZES\n")
cat("============================================================\n")

print(table_2_concordance, n = Inf)


# ============================================================
# 22C. FULL-MODEL ANNUAL COEFFICIENTS
# ============================================================
table_3_full_coefficients <- full_annual_coefficients %>%
  select(
    Predictor,
    Year,
    Estimate
  ) %>%
  arrange(
    Predictor,
    Year
  )

print(table_3_full_coefficients, n = Inf)


# ============================================================
# 22D. ANNUAL COEFFICIENT STABILITY
#
# Mean and SD across 100 holdout repetitions
# ============================================================

table_4_coefficient_stability <- coefficient_summary %>%
  
  transmute(
    
    Predictor,
    
    Year,
    
    Training_percentage,
    
    N_repetitions,
    
    N_finite,
    
    N_nonfinite,
    
    N_fits_with_warnings,
    
    Mean_estimate,
    
    SD_estimate,
    
    Minimum,
    
    Maximum
    
  ) %>%
  
  arrange(
    Predictor,
    Year,
    desc(Training_percentage)
  )

cat("\n\n============================================================\n")
cat("TABLE 4. ANNUAL COEFFICIENT STABILITY\n")
cat("============================================================\n")

print(table_4_coefficient_stability, n = Inf)


# ============================================================
# 22E. PERCENTAGE DIFFERENCES FROM FULL-MODEL COEFFICIENTS
#
# Reference = full-model annual coefficients
# ============================================================

table_5_percentage_differences <-
  
  coefficient_percentage_plot_data %>%
  
  filter(
    Training_percent < 100
  ) %>%
  
  transmute(
    
    Predictor,
    
    Year,
    
    Training_percentage = Training_percent,
    
    Full_model_estimate = Full_estimate,
    
    Mean_estimate,
    
    SD_estimate,
    
    Percentage_difference,
    
    Percentage_SD
    
  ) %>%
  
  arrange(
    Predictor,
    Year,
    desc(Training_percentage)
  )

cat("\n\n============================================================\n")
cat("TABLE 5. PERCENTAGE DIFFERENCES FROM FULL-MODEL COEFFICIENTS\n")
cat("============================================================\n")

print(table_5_percentage_differences, n = Inf)


# ============================================================
# 22F. MODEL FITTING AND CONVERGENCE DIAGNOSTICS
# ============================================================

table_6_diagnostics <- validation_results %>%
  
  group_by(Training) %>%
  
  summarise(
    
    Training_percentage = first(Training) * 100,
    
    N_repetitions = n(),
    
    N_successful_fits = sum(
      Fit_error == ""
    ),
    
    N_failed_fits = sum(
      Fit_error != ""
    ),
    
    N_fits_with_warnings = sum(
      Fit_warning
    ),
    
    N_successful_predictions = sum(
      is.finite(Concordance)
    ),
    
    N_failed_predictions = sum(
      !is.finite(Concordance)
    ),
    
    .groups = "drop"
    
  ) %>%
  
  arrange(desc(Training_percentage))

cat("\n\n============================================================\n")
cat("TABLE 6. MODEL FITTING AND CONVERGENCE DIAGNOSTICS\n")
cat("============================================================\n")

print(table_6_diagnostics, n = Inf)


# ============================================================
# 22G. DETAILED COEFFICIENT ESTIMATES
#
# Individual estimates from every repetition
# Useful for supplementary material and further diagnostics
# ============================================================

table_7_repetition_estimates <- annual_coefficient_results %>%
  
  transmute(
    
    Training_percentage,
    
    Repetition,
    
    Predictor,
    
    Year,
    
    Estimate,
    
    Fit_warning
    
  ) %>%
  
  arrange(
    Predictor,
    Year,
    desc(Training_percentage),
    Repetition
  )

cat("\n\n============================================================\n")
cat("TABLE 7. INDIVIDUAL ANNUAL COEFFICIENT ESTIMATES\n")
cat("============================================================\n")

print(table_7_repetition_estimates, n = Inf)


# ============================================================
# 22H. WARNING DETAILS
#
# Identify the nature and frequency of fitting warnings
# ============================================================


table_8_warnings <- validation_results %>%
  
  filter(
    Fit_warning == TRUE,
    !is.na(Fit_warnings),
    Fit_warnings != ""
  ) %>%
  
  count(
    Training,
    Fit_warnings,
    name = "Frequency"
  ) %>%
  
  mutate(
    Training_percentage = Training * 100
  ) %>%
  
  select(
    Training_percentage,
    Frequency,
    Fit_warnings
  ) %>%
  
  arrange(
    desc(Training_percentage),
    desc(Frequency)
  )

cat("\n\n============================================================\n")
cat("TABLE 8. FREQUENCY AND TYPE OF FITTING WARNINGS\n")
cat("============================================================\n")

print(as.data.frame(table_8_warnings), row.names = FALSE)


# ============================================================
# 22I. SUMMARY OF COEFFICIENT DEVIATIONS
#
# Absolute percentage deviation from the full model
#
# Excludes coefficients with near-zero reference estimates
# ============================================================

table_9_deviation_summary <-
  
  table_5_percentage_differences %>%
  
  filter(
    is.finite(Percentage_difference)
  ) %>%
  
  group_by(
    Predictor,
    Year
  ) %>%
  
  summarise(
    
    Mean_absolute_difference = mean(
      abs(Percentage_difference),
      na.rm = TRUE
    ),
    
    Maximum_absolute_difference = max(
      abs(Percentage_difference),
      na.rm = TRUE
    ),
    
    Mean_percentage_SD = mean(
      Percentage_SD,
      na.rm = TRUE
    ),
    
    .groups = "drop"
    
  ) %>%
  
  arrange(
    Predictor,
    Year
  )

cat("\n\n============================================================\n")
cat("TABLE 9. OVERALL ANNUAL COEFFICIENT DEVIATIONS\n")
cat("============================================================\n")

print(table_9_deviation_summary, n = Inf)


# ============================================================
# 22J. OVERALL SUMMARY BY TRAINING SAMPLE SIZE
#
# Average absolute percentage deviation across annual
# coefficients and predictors
# ============================================================

table_10_overall_stability <-
  
  table_5_percentage_differences %>%
  
  filter(
    is.finite(Percentage_difference)
  ) %>%
  
  group_by(
    Training_percentage
  ) %>%
  
  summarise(
    
    N_coefficients = n(),
    
    Mean_absolute_percentage_difference = mean(
      abs(Percentage_difference),
      na.rm = TRUE
    ),
    
    Median_absolute_percentage_difference = median(
      abs(Percentage_difference),
      na.rm = TRUE
    ),
    
    Maximum_absolute_percentage_difference = max(
      abs(Percentage_difference),
      na.rm = TRUE
    ),
    
    Mean_percentage_SD = mean(
      Percentage_SD,
      na.rm = TRUE
    ),
    
    .groups = "drop"
    
  ) %>%
  
  arrange(desc(Training_percentage))

cat("\n\n============================================================\n")
cat("TABLE 10. OVERALL MODEL STABILITY BY TRAINING SAMPLE SIZE\n")
cat("============================================================\n")

print(table_10_overall_stability, n = Inf)


# ============================================================
# 22K. OPTIONAL: EXPORT ALL TABLES AS CSV FILES
# ============================================================

results_tables <- list(
  
  Table_1_Dataset = table_1_dataset,
  
  Table_2_Concordance = table_2_concordance,
  
  Table_3_Full_Annual_Coefficients =
    table_3_full_coefficients,
  
  Table_4_Coefficient_Stability =
    table_4_coefficient_stability,
  
  Table_5_Percentage_Differences =
    table_5_percentage_differences,
  
  Table_6_Fitting_Diagnostics =
    table_6_diagnostics,
  
  Table_7_Repetition_Estimates =
    table_7_repetition_estimates,
  
  Table_8_Warnings =
    table_8_warnings,
  
  Table_9_Coefficient_Deviations =
    table_9_deviation_summary,
  
  Table_10_Overall_Stability =
    table_10_overall_stability
  
)

# Uncomment to export all tables to the working directory

# dir.create(
#   "Holdout_Validation_Tables",
#   showWarnings = FALSE
# )

# invisible(
#   lapply(names(results_tables), function(table_name) {
#
#     write.csv(
#       results_tables[[table_name]],
#       file = file.path(
#         "Holdout_Validation_Tables",
#         paste0(table_name, ".csv")
#       ),
#       row.names = FALSE
#     )
#
#   })
# )

cat("\n\n============================================================\n")
cat("ALL RESULTS TABLES HAVE BEEN GENERATED\n")
cat("============================================================\n")



# ============================================================
# SECTION 23:
# SAVE ALL PLOTS
#
# Export all figures as:
#   - PNG (600 dpi, publication quality)
#   - PDF (vector format)
#
# Output directory:
#   Holdout_Validation_Plots/
#
# Subfolders:
#   1. Concordance
#   2. Annual_Coefficients
#   3. Percentage_Differences
# ============================================================


# ============================================================
# 23A. CREATE OUTPUT DIRECTORIES
# ============================================================

plot_directory <- "Holdout_Validation_Plots"

dir.create(
  plot_directory,
  showWarnings = FALSE,
  recursive = TRUE
)

concordance_directory <- file.path(
  plot_directory,
  "Concordance"
)

coefficient_directory <- file.path(
  plot_directory,
  "Annual_Coefficients"
)

percentage_directory <- file.path(
  plot_directory,
  "Percentage_Differences"
)

dir.create(
  concordance_directory,
  showWarnings = FALSE
)

dir.create(
  coefficient_directory,
  showWarnings = FALSE
)

dir.create(
  percentage_directory,
  showWarnings = FALSE
)


# ============================================================
# 23B. DEFINE SAVE FUNCTION
# ============================================================

save_publication_plot <- function(
    plot,
    filename,
    directory,
    width = 9,
    height = 6
) {
  
  # Save high-resolution PNG
  
  ggsave(
    filename = file.path(
      directory,
      paste0(filename, ".png")
    ),
    plot = plot,
    width = width,
    height = height,
    units = "in",
    dpi = 600,
    bg = "white"
  )
  
  
  # Save vector PDF
  
  ggsave(
    filename = file.path(
      directory,
      paste0(filename, ".pdf")
    ),
    plot = plot,
    width = width,
    height = height,
    units = "in",
    device = "pdf",
    bg = "white"
  )
  
}


# ============================================================
# 23C. SAVE CONCORDANCE PLOTS
# ============================================================

save_publication_plot(
  plot = p_concordance,
  filename = "Concordance_Training_Sample_Size",
  directory = concordance_directory,
  width = 9,
  height = 6
)

save_publication_plot(
  plot = p_concordance_percentage,
  filename = "Concordance_Percentage_Difference",
  directory = percentage_directory,
  width = 9,
  height = 6
)


# ============================================================
# 23D. SAVE ANNUAL COEFFICIENT PLOTS
# ============================================================

for (pred in names(coefficient_plots)) {
  
  save_publication_plot(
    plot = coefficient_plots[[pred]],
    filename = paste0(
      "Annual_Coefficient_",
      pred
    ),
    directory = coefficient_directory,
    width = 10,
    height = 6
  )
  
}


# ============================================================
# 23E. SAVE ANNUAL COEFFICIENT PERCENTAGE DIFFERENCE PLOTS
# ============================================================

for (pred in names(coefficient_percentage_plots)) {
  
  save_publication_plot(
    plot = coefficient_percentage_plots[[pred]],
    filename = paste0(
      "Annual_Coefficient_Percentage_Difference_",
      pred
    ),
    directory = percentage_directory,
    width = 10,
    height = 6
  )
  
}


# ============================================================
# 23F. REPORT SAVED FIGURES
# ============================================================

saved_png <- list.files(
  plot_directory,
  pattern = "\\.png$",
  recursive = TRUE,
  full.names = TRUE
)

saved_pdf <- list.files(
  plot_directory,
  pattern = "\\.pdf$",
  recursive = TRUE,
  full.names = TRUE
)

cat("\n\n============================================================\n")
cat("SECTION 23. PLOT EXPORT COMPLETED\n")
cat("============================================================\n")

cat(
  "\nOutput directory:",
  normalizePath(plot_directory),
  "\n"
)

cat(
  "\nNumber of PNG files saved:",
  length(saved_png),
  "\n"
)

cat(
  "Number of PDF files saved:",
  length(saved_pdf),
  "\n"
)

cat("\nSaved PNG files:\n")
print(saved_png)

cat("\nSaved PDF files:\n")
print(saved_pdf)

cat("\n============================================================\n")

