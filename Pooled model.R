library(survival)
library(dplyr)

# Combine all years
dw_pooled <- dw_stv1 %>%
  filter(YearDied >= 2011 & YearDied <= 2017) %>%
  mutate(
    Year = factor(YearDied),
    
    # Select the EVI value corresponding to the year
    EVI = case_when(
      YearDied == 2011 ~ evi2011,
      YearDied == 2012 ~ evi2012,
      YearDied == 2013 ~ evi2013,
      YearDied == 2014 ~ evi2014,
      YearDied == 2015 ~ evi2015,
      YearDied == 2016 ~ evi2016,
      YearDied == 2017 ~ evi2017
    ),
    
    # Ensure that strata are unique across years
    stratum_pool = interaction(YearDied, stratum, drop = TRUE)
  )

# Remove incomplete observations
dw_pooled <- dw_pooled %>%
  filter(complete.cases(
    used, Year, stratum_pool,
    distRivers, distRoads, elevation,
    WnoPdist, WPdist, Sdist, slope, EVI
  )) %>%
  droplevels()


dw_pooled %>%
  group_by(Year, stratum_pool) %>%
  summarise(
    n = n(),
    n_used = sum(used == 1),
    n_available = sum(used == 0),
    .groups = "drop"
  ) %>%
  count(Year, n, n_used, n_available)

#VIF for the considered variables

library(car)

# Environmental predictors included in the pooled model
predictors <- c(
  "distRivers",
  "distRoads",
  "elevation",
  "slope",
  "WnoPdist",
  "WPdist",
  "Edist", #Excluded for it was yielding the highest value and above 10
  "Sdist",
  "EVI"
)

# Calculate VIF separately for each year
vif_by_year <- lapply(
  split(dw_pooled, dw_pooled$Year),
  function(dat) {
    
    # Linear model used only to assess the predictor design matrix
    vif_model <- lm(
      reformulate(predictors, response = "used"),
      data = dat
    )
    
    car::vif(vif_model)
  }
)

# Display results
vif_by_year

#VIF for the considered variables excluding EDist

# Environmental predictors included in the pooled model
predictors <- c(
  "distRivers",
  "distRoads",
  "elevation",
  "slope",
  "WnoPdist",
  "WPdist",
  #"Edist", Excluded for it was yielding the highest value and above 10 for every year (except for 2017)
  "Sdist",
  "EVI"
)

# Calculate VIF separately for each year
vif_by_year <- lapply(
  split(dw_pooled, dw_pooled$Year),
  function(dat) {
    
    # Linear model used only to assess the predictor design matrix
    vif_model <- lm(
      reformulate(predictors, response = "used"),
      data = dat
    )
    
    car::vif(vif_model)
  }
)

# Display results
vif_by_year



# Pooled Model: Year-by-covariate interactions

m_interaction <- clogit(
  used ~ Year:(distRivers + distRoads +
                 elevation + WnoPdist + WPdist +
                 Sdist + slope + EVI) +
    distRivers + distRoads +
    elevation + WnoPdist + WPdist +
    Sdist + slope + EVI,
  data = dw_pooled,
  method = "approximate"
)

summary(m_interaction)



# ============================================================
# ANNUAL COEFFICIENTS FROM THE POOLED INTERACTION MODEL
# Numerical results + coefficient plot with 95% CIs
# ============================================================

library(dplyr)
library(ggplot2)
library(ggh4x)

# ------------------------------------------------------------
# 1. Extract model coefficients and variance-covariance matrix
# ------------------------------------------------------------

b <- coef(m_interaction)
V <- vcov(m_interaction)

predictors <- c(
  "distRivers", "distRoads", "elevation", "WnoPdist",
  "WPdist", "Sdist", "slope", "EVI"
)

years <- 2011:2017

# ------------------------------------------------------------
# 2. Calculate annual coefficients and uncertainty
# ------------------------------------------------------------

annual_results <- do.call(rbind, lapply(predictors, function(pred) {
  
  do.call(rbind, lapply(years, function(yr) {
    
    # Construct linear contrast
    L <- setNames(rep(0, length(b)), names(b))
    
    # Main effect (reference year: 2011)
    L[pred] <- 1
    
    # Add year-specific interaction
    if (yr != 2011) {
      interaction_name <- paste0("Year", yr, ":", pred)
      
      if (!interaction_name %in% names(b)) {
        stop(paste("Missing interaction coefficient:", interaction_name))
      }
      
      L[interaction_name] <- 1
    }
    
    # Annual coefficient
    estimate <- sum(L * b)
    
    # Standard error accounting for covariance
    se <- sqrt(drop(t(L) %*% V %*% L))
    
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
  }))
}))

# ------------------------------------------------------------
# 3. Add predictor labels and significance symbols
# ------------------------------------------------------------

annual_results <- annual_results %>%
  mutate(
    Year = factor(Year, levels = years),
    
    Predictor_label = dplyr::recode(
      Predictor,
      "distRivers" = "DRV",
      "distRoads" = "DRD",
      "elevation" = "ELE",
      "WnoPdist" = "WnP",
      "WPdist" = "WPD",
      "Sdist" = "DSB",
      "slope" = "SLP",
      "EVI" = "EVI"
    ),
    
    Group = case_when(
      Predictor_label %in% c("ELE", "SLP", "EVI", "DRV") ~
        "Environmental conditions",
      
      Predictor_label %in% c("DRD", "WnP", "WPD", "DSB") ~
        "Access and protection"
    ),
    
    # Explicit facet order
    Predictor_label = factor(
      Predictor_label,
      levels = c(
        "ELE", "SLP", "EVI", "DRV",
        "DRD", "WnP", "WPD", "DSB"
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
# 4. Inspect numerical results
# ------------------------------------------------------------

annual_results_table <- annual_results %>%
  dplyr::select(
    Predictor_label, Year, Estimate, SE,
    CI_low, CI_high, z, p, Significance
  ) %>%
  as.data.frame()

print(annual_results_table)


# ------------------------------------------------------------
# 5. Prepare significance-symbol positions
# ------------------------------------------------------------

plot_data <- annual_results %>%
  group_by(Predictor_label) %>%
  mutate(
    rng_min = min(CI_low, na.rm = TRUE),
    rng_max = max(CI_high, na.rm = TRUE),
    rng_pad = rng_max - rng_min,
    
    rng_pad = ifelse(rng_pad == 0, 1, rng_pad),
    
    star_y = CI_high + rng_pad * 0.25 * 0.35
  ) %>%
  ungroup()



# ------------------------------------------------------------
# 6. Plot annual coefficients with 95% CIs
# ------------------------------------------------------------

# Colours in EXACT facet order
facet_colours <- c(
  "#DCEBE5",  # ELE - light green
  "#DCEBE5",  # SLP - light green
  "#DCEBE5",  # EVI - light green
  "#DCEBE5",  # DRV - light green
  "#F2E3D6",  # DRD - light terracotta
  "#F2E3D6",  # WnP - light terracotta
  "#F2E3D6",  # WPD - light terracotta
  "#F2E3D6"   # DSB - light terracotta
)

p_interaction <- ggplot(
  plot_data,
  aes(x = Year, y = Estimate)
) +
  
  geom_hline(
    yintercept = 0,
    linetype = "dashed",
    colour = "grey40"
  ) +
  
  geom_text(
    data = data.frame(
      Predictor_label = factor(
        c("ELE", "SLP", "EVI", "DRV", "DRD", "WnP", "WPD", "DSB"),
        levels = levels(plot_data$Predictor_label)
      ),
      label = paste0(letters[1:8], ")")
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
    aes(ymin = CI_low, ymax = CI_high)
  ) +
  
  geom_text(
    aes(label = Significance, y = star_y),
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
    expand = expansion(mult = c(0.05, 0.15))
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

# ggsave(
#   filename = "annual_interaction_coefficients.png",
#   plot = p_interaction,
#   width = 17.51,
#   height = 15.51 ,
#   units = "cm",
#   dpi = 300,
#   bg = "white"
# )

#Joint Interaction Test for Boundaries
# Reduced model: retain annual interactions for environmental
# and road-distance predictors, but remove boundary interactions


m_no_boundary_interactions <- clogit(
  used ~ Year:(distRivers + distRoads +
                 elevation + slope + EVI) +
    distRivers + distRoads +
    elevation + WnoPdist + WPdist +
    Sdist + slope + EVI ,
  data = dw_pooled,
  method = "approximate"
)

# Likelihood-ratio test
anova(
  m_no_boundary_interactions,
  m_interaction,
  test = "Chisq"
)
