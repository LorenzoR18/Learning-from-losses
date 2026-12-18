
# ============================================================
# WHITE RHINO POACHING
# POOLED MODEL WITH YEAR-BY-COVARIATE INTERACTIONS
#
# Model 5
# Southern Kruger National Park, 2011-2017
#
# Road distance:   distRoads_both
# River distance:  distRivers_12
#
# Retained predictors:
#   distRoads_both, distRivers_12, elevation,
#   Edist, WPdist, Sdist, slope, EVI
#
# WnoPdist is retained for the VIF assessment but excluded
# from the final pooled interaction model.
# ============================================================


# ============================================================
# 1. PACKAGES
# ============================================================

library(survival)
library(dplyr)
library(car)
library(ggplot2)
library(ggh4x)


# ============================================================
# 2. PREPARE POOLED DATA
# ============================================================

years <- 2011:2017

# Check that all required variables are available
required_variables <- c(
  "used",
  "YearDied",
  "stratum",
  "distRivers_12",
  "distRoads_both",
  "elevation",
  "Edist",
  "WnoPdist",
  "WPdist",
  "Sdist",
  "slope",
  paste0("EVI_", years)
)

missing_variables <- setdiff(
  required_variables,
  names(dw_stv1)
)

if (length(missing_variables) > 0) {
  stop(
    "The following variables are missing from dw_stv1: ",
    paste(missing_variables, collapse = ", ")
  )
}


# Combine all years and select the appropriate annual EVI value

dw_pooled <- dw_stv1 %>%
  filter(YearDied %in% years) %>%
  mutate(
    Year = factor(YearDied, levels = years),
    
    # Select the EVI value corresponding to the year
    EVI = case_when(
      YearDied == 2011 ~ EVI_2011,
      YearDied == 2012 ~ EVI_2012,
      YearDied == 2013 ~ EVI_2013,
      YearDied == 2014 ~ EVI_2014,
      YearDied == 2015 ~ EVI_2015,
      YearDied == 2016 ~ EVI_2016,
      YearDied == 2017 ~ EVI_2017,
      TRUE ~ NA_real_
    ),
    
    # Ensure that strata are unique across years
    stratum_pool = interaction(
      YearDied,
      stratum,
      drop = TRUE
    )
  )


# Remove incomplete and non-finite observations

pooled_variables <- c(
  "used",
  "Year",
  "stratum_pool",
  "distRivers_12",
  "distRoads_both",
  "elevation",
  "Edist",
  "WnoPdist",
  "WPdist",
  "Sdist",
  "slope",
  "EVI"
)

complete_rows <- complete.cases(
  dw_pooled[, pooled_variables, drop = FALSE]
)

numeric_variables <- pooled_variables[
  vapply(
    dw_pooled[, pooled_variables, drop = FALSE],
    is.numeric,
    logical(1)
  )
]

finite_rows <- Reduce(
  `&`,
  lapply(
    dw_pooled[, numeric_variables, drop = FALSE],
    is.finite
  )
)

dw_pooled <- dw_pooled[
  complete_rows & finite_rows,
] %>%
  droplevels()


# ============================================================
# 3. CHECK OBSERVATIONS AND STRATA
# ============================================================

cat("\nObservations in pooled dataset:\n")
print(nrow(dw_pooled))

cat("\nObservations by year:\n")
print(
  dw_pooled %>%
    count(Year, used)
)

cat("\nNumber of observations per stratum:\n")

strata_summary <- dw_pooled %>%
  group_by(Year, stratum_pool) %>%
  summarise(
    n = n(),
    n_used = sum(used == 1),
    n_available = sum(used == 0),
    .groups = "drop"
  )

print(
  strata_summary %>%
    count(Year, n, n_used, n_available)
)


# ============================================================
# 4. VIF ASSESSMENT
# INCLUDING BOTH Edist AND WnoPdist
# ============================================================

predictors <- c(
  "distRivers_12",
  "distRoads_both",
  "elevation",
  "slope",
  "WnoPdist",
  "WPdist",
  "Edist",
  "Sdist",
  "EVI"
)

vif_by_year_all <- lapply(
  split(dw_pooled, dw_pooled$Year),
  function(dat) {
    
    vif_model <- lm(
      reformulate(predictors, response = "used"),
      data = dat
    )
    
    car::vif(vif_model)
  }
)

cat("\nVIF results including Edist, WnoPdist and EVI:\n")
print(vif_by_year_all)


# ============================================================
# 5. VIF ASSESSMENT
# EXCLUDING Edist AND RETAINING WnoPdist
# ============================================================

predictors <- c(
  "distRivers_12",
  "distRoads_both",
  "elevation",
  "slope",
  "WnoPdist",
  "WPdist",
  "Sdist",
  "EVI"
)

vif_by_year <- lapply(
  split(dw_pooled, dw_pooled$Year),
  function(dat) {
    
    vif_model <- lm(
      reformulate(predictors, response = "used"),
      data = dat
    )
    
    car::vif(vif_model)
  }
)

cat("\nVIF results excluding Edist and retaining WnoPdist:\n")
print(vif_by_year)

# ============================================================
# 6. POOLED MODEL
# YEAR-BY-COVARIATE INTERACTIONS
# ============================================================

m_interaction <- clogit(
  
  used ~ Year:(
    distRivers_12 +
      distRoads_both +
      elevation +
      WnoPdist +
      WPdist +
      Sdist +
      slope +
      EVI
  ) +
    
    distRivers_12 +
    distRoads_both +
    elevation +
    WnoPdist +
    WPdist +
    Sdist +
    slope +
    EVI,
  
  data = dw_pooled,
  method = "approximate"
)


# Model summary

summary(m_interaction)


# ============================================================
# 7. ANNUAL COEFFICIENTS FROM THE POOLED INTERACTION MODEL
# NUMERICAL RESULTS AND COEFFICIENT PLOT WITH 95% CIs
# ============================================================


# ------------------------------------------------------------
# 7.1 Extract model coefficients and variance-covariance matrix
# ------------------------------------------------------------

b <- coef(m_interaction)
V <- vcov(m_interaction)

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


# ------------------------------------------------------------
# 7.2 Calculate annual coefficients and uncertainty
# ------------------------------------------------------------

annual_results <- do.call(
  rbind,
  lapply(predictors, function(pred) {
    
    do.call(
      rbind,
      lapply(years, function(yr) {
        
        # Construct linear contrast
        L <- setNames(
          rep(0, length(b)),
          names(b)
        )
        
        # Main effect (reference year: 2011)
        L[pred] <- 1
        
        # Add year-specific interaction
        if (yr != 2011) {
          
          interaction_name <- paste0(
            "Year",
            yr,
            ":",
            pred
          )
          
          if (!interaction_name %in% names(b)) {
            stop(
              paste(
                "Missing interaction coefficient:",
                interaction_name
              )
            )
          }
          
          L[interaction_name] <- 1
        }
        
        # Annual coefficient
        estimate <- sum(L * b)
        
        # Standard error accounting for covariance
        se <- sqrt(
          drop(t(L) %*% V %*% L)
        )
        
        # Wald test
        z <- estimate / se
        p <- 2 * pnorm(-abs(z))
        
        # 95% confidence interval
        conf.low <- estimate - 1.96 * se
        conf.high <- estimate + 1.96 * se
        
        data.frame(
          Predictor = pred,
          Year = yr,
          Estimate = estimate,
          SE = se,
          z = z,
          p = p,
          CI_low = conf.low,
          CI_high = conf.high
        )
      })
    )
  })
)


# ------------------------------------------------------------
# 7.3 Add predictor labels and significance symbols
# ------------------------------------------------------------

annual_results <- annual_results %>%
  mutate(
    
    Year = factor(
      Year,
      levels = years
    ),
    
    Predictor_label = dplyr::recode(
      Predictor,
      "distRivers_12" = "DRV",
      "distRoads_both" = "DRD",
      "elevation" = "ELE",
      "WnoPdist" = "WnP",
      "WPdist" = "WPD",
      "Sdist" = "DSB",
      "slope" = "SLP",
      "EVI" = "EVI"
    ),
    
    Group = case_when(
      
      Predictor_label %in% c(
        "ELE",
        "SLP",
        "EVI",
        "DRV"
      ) ~ "Environmental conditions",
      
      Predictor_label %in% c(
        "DRD",
        "WnP",
        "WPD",
        "DSB"
      ) ~ "Access and protection"
    ),
    
    # Explicit facet order
    Predictor_label = factor(
      Predictor_label,
      levels = c(
        "ELE",
        "SLP",
        "EVI",
        "DRV",
        "DRD",
        "WnP",
        "WPD",
        "DSB"
      )
    ),
    
    Significance = case_when(
      p < 0.001 ~ "***",
      p < 0.01  ~ "**",
      p < 0.05  ~ "*",
      p < 0.10  ~ ".",
      TRUE ~ ""
    )
  )


# ------------------------------------------------------------
# 7.4 Inspect numerical results
# ------------------------------------------------------------

annual_results_table <- annual_results %>%
  dplyr::select(
    Predictor_label,
    Year,
    Estimate,
    SE,
    CI_low,
    CI_high,
    z,
    p,
    Significance
  ) %>%
  as.data.frame()

print(annual_results_table)


# ------------------------------------------------------------
# 7.5 Prepare significance-symbol positions
# ------------------------------------------------------------

plot_data <- annual_results %>%
  group_by(Predictor_label) %>%
  mutate(
    
    rng_min = min(
      CI_low,
      na.rm = TRUE
    ),
    
    rng_max = max(
      CI_high,
      na.rm = TRUE
    ),
    
    rng_pad = rng_max - rng_min,
    
    rng_pad = ifelse(
      rng_pad == 0,
      1,
      rng_pad
    ),
    
    star_y = CI_high + rng_pad * 0.25 * 0.35
    
  ) %>%
  ungroup()


# ------------------------------------------------------------
# 7.6 Plot annual coefficients with 95% CIs
# ------------------------------------------------------------

# Colours in EXACT facet order

facet_colours <- c(
  "#DCEBE5",  # ELE - light green
  "#DCEBE5",  # SLP - light green
  "#DCEBE5",  # EVI - light green
  "#DCEBE5",  # DRV - light green
  "#F2E3D6",  # DRD - light terracotta
  "#F2E3D6",  # WnP  - light terracotta
  "#F2E3D6",  # WPD - light terracotta
  "#F2E3D6"   # DSB - light terracotta
)


p_interaction <- ggplot(
  plot_data,
  aes(
    x = Year,
    y = Estimate
  )
) +
  
  geom_hline(
    yintercept = 0,
    linetype = "dashed",
    colour = "grey40"
  ) +
  
  geom_text(
    data = data.frame(
      Predictor_label = factor(
        c(
          "ELE",
          "SLP",
          "EVI",
          "DRV",
          "DRD",
          "WnP",
          "WPD",
          "DSB"
        ),
        levels = levels(plot_data$Predictor_label)
      ),
      label = paste0(
        letters[1:8],
        ")"
      )
    ),
    aes(
      x = -Inf,
      y = Inf,
      label = label
    ),
    inherit.aes = FALSE,
    hjust = -0.3,
    vjust = 1.3,
    fontface = "bold",
    size = 3
  ) +
  
  geom_pointrange(
    aes(
      ymin = CI_low,
      ymax = CI_high
    )
  ) +
  
  geom_text(
    aes(
      label = Significance,
      y = star_y
    ),
    size = 3,
    vjust = 0
  ) +
  
  ggh4x::facet_wrap2(
    ~ Predictor_label,
    scales = "free_y",
    ncol = 2,
    strip.position = "top",
    strip = ggh4x::strip_themed(
      background_x = ggh4x::elem_list_rect(
        fill = facet_colours,
        colour = "black"
      )
    )
  ) +
  
  scale_y_continuous(
    expand = expansion(
      mult = c(0.05, 0.15)
    )
  ) +
  
  theme_bw() +
  
  theme(
    strip.text = element_text(
      colour = "black",
      face = "bold"
    ),
    
    strip.background = element_rect(
      colour = "black"
    ),
    
    axis.text = element_text(
      colour = "black"
    )
  ) +
  
  labs(
    x = "Year",
    y = "Coefficient"
  )


# Display plot

print(p_interaction)


# Save plot if required

# ggsave(
#   filename = "annual_interaction_coefficients_Model5.png",
#   plot = p_interaction,
#   width = 17.51,
#   height = 15.51,
#   units = "cm",
#   dpi = 300,
#   bg = "white"
# )


# ============================================================
# 8. JOINT INTERACTION TEST FOR BOUNDARIES
#
# Reduced model:
# Retain annual interactions for environmental predictors,
# roads and rivers, but remove annual interactions for
# boundary-distance predictors.
# ============================================================


m_no_boundary_interactions <- clogit(
  
  used ~ Year:(
    distRivers_12 +
      distRoads_both +
      elevation +
      slope +
      EVI
  ) +
    
    distRivers_12 +
    distRoads_both +
    elevation +
    WnoPdist +
    WPdist +
    Sdist +
    slope +
    EVI,
  
  data = dw_pooled,
  method = "approximate"
)


# Likelihood-ratio test

boundary_interaction_test <- anova(
  m_no_boundary_interactions,
  m_interaction,
  test = "Chisq"
)

print(boundary_interaction_test)


# ============================================================
# 9. SAVE RESULTS
# ============================================================

# write.csv(
#   annual_results_table,
#   "annual_coefficients_Model5.csv",
#   row.names = FALSE
# )
# 
# write.csv(
#   strata_summary,
#   "strata_summary_pooled_Model5.csv",
#   row.names = FALSE
# )
# 
# write.csv(
#   as.data.frame(boundary_interaction_test),
#   "boundary_interaction_test_Model5.csv",
#   row.names = TRUE
# )
# 
# saveRDS(
#   dw_pooled,
#   "dw_pooled_Model5.rds"
# )
# 
# saveRDS(
#   m_interaction,
#   "m_interaction_Model5.rds"
# )
# 
# saveRDS(
#   annual_results,
#   "annual_results_Model5.rds"
# )
# 
# saveRDS(
#   vif_by_year_all,
#   "vif_Model5_all_boundary_distances.rds"
# )
# 
# saveRDS(
#   vif_by_year,
#   "vif_Model5_excluding_WnoPdist.rds"
# )
