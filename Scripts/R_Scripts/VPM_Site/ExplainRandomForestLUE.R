#=============================================
#Abstract
#==============================================
# ============================================================
# EXTRACT AND PRINT TEST SET MAE & R2 IMPROVEMENT PARAGRAPH
# ============================================================

# Extract test MAE and R2 values for LUERF and VI from final_table
get_val <- function(model_name, col_name) {
  val_str <- final_table %>% dplyr::filter(Model == model_name) %>% dplyr::pull(!!col_name)
  as.numeric(stringr::str_extract(val_str, "^[0-9\\.]+"))
}

luerf_mae <- get_val("GPPLUERF", "Test_MAE")
vi_mae    <- get_val("GPPVI", "Test_MAE")
luerf_r2  <- get_val("GPPLUERF", "Test_R2")
vi_r2     <- get_val("GPPVI", "Test_R2")

# Calculate % MAE reduction relative to VI
mae_reduction_pct <- ((vi_mae - luerf_mae) / vi_mae) * 100

# Format and construct the paragraph line
summary_paragraph <- sprintf(
  paste0(
    "The model was evaluated on three held-out site-seasons and reduced mean absolute error (MAE) ",
    "of GPP prediction by approximately %.0f%% relative to a regression model that estimated GPP using a single VI ",
    "(%.2f vs. %.2f g C m\u207b\u00b2 d\u207b\u00b9), with corresponding R\u00b2 values of %.2f and %.2f."
  ),
  mae_reduction_pct,
  luerf_mae, vi_mae,
  luerf_r2, vi_r2
)

cat("\n\n===== EVALUATION SUMMARY PARAGRAPH =====\n\n")
cat(summary_paragraph, "\n")

# ============================================================
# ESTIMATE LOESS TURNING POINTS AND PLATEAU ONSETS
# Observed LUE vs RF-predicted LUE
# ============================================================
library(dplyr)
library(purrr)
library(ggplot2)
rf_data$LUEpredicted <- rf_data$LUE_predicted
xvars <- c("DAP", "Tair_site", "MLSWI26")
yvars <- c("LUE", "LUEpredicted")
# -----------------------------------------------------------
# Function to estimate transitions
# ------------------------------------------------------------
find_transitions <- function(data, xvar, yvar,
                             span = 0.75,
                             n_grid = 1000,
                             plateau_fraction = 0.10,
                             sustained_points = 10) {
  # Prepare data
  dat <- data.frame(
    x = data[[xvar]],
    y = data[[yvar]]
  ) |>
    dplyr::filter(is.finite(x), is.finite(y)) |>
    dplyr::group_by(x) |>
    dplyr::summarise(y = mean(y), .groups = "drop") |>
    dplyr::arrange(x)
  
  # Standard output for failed fits
  failure_result <- function(message) {
    data.frame(
      variable = xvar,
      LUE_series = yvar,
      transition = message,
      x_value = NA_real_,
      fitted_LUE = NA_real_
    )
  }
  
  if (nrow(dat) < 10 || dplyr::n_distinct(dat$x) < 5) {
    return(failure_result("Insufficient data"))
  }
  
  # Fit LOESS
  # Construct the formula explicitly within this function.
  loess_formula <- stats::as.formula("y ~ x", env = environment())
  
  fit <- tryCatch(
    stats::loess(
      formula = loess_formula,
      data = dat,
      span = span,
      control = stats::loess.control(surface = "direct")
    ),
    error = function(e) {
      message(
        "LOESS failed for ", xvar, " / ", yvar,
        ": ", conditionMessage(e)
      )
      NULL
    }
  )
  
  if (is.null(fit)) {
    return(failure_result("LOESS fitting failed"))
  }
  
  # Predict over the observed range
  grid <- data.frame(
    x = seq(
      min(dat$x),
      max(dat$x),
      length.out = n_grid
    )
  )
  
  grid$yhat <- tryCatch(
    as.numeric(stats::predict(fit, newdata = grid)),
    error = function(e) rep(NA_real_, nrow(grid))
  )
  
  grid <- grid[is.finite(grid$yhat), , drop = FALSE]
  
  if (nrow(grid) < 20) {
    return(failure_result("Insufficient predictions"))
  }
  
  # First derivative: approximate rate of change in fitted LUE
  grid$slope <- c(
    NA_real_,
    diff(grid$yhat) / diff(grid$x)
  )
  
  # Overall fitted maximum
  i_max <- which.max(grid$yhat)
  
  results <- list(
    data.frame(
      variable = xvar,
      LUE_series = yvar,
      transition = "Fitted maximum",
      x_value = grid$x[i_max],
      fitted_LUE = grid$yhat[i_max]
    )
  )
  
  # ----------------------------------------------------------
  # DAP: estimate sustained plateau onset after rapid increase
  # ----------------------------------------------------------
  if (xvar == "DAP") {
    
    valid_slopes <- which(is.finite(grid$slope))
    max_positive_slope <- max(grid$slope, na.rm = TRUE)
    
    if (is.finite(max_positive_slope) &&
        max_positive_slope > 0) {
      
      threshold <- plateau_fraction * max_positive_slope
      
      # Begin searching after the steepest positive slope.
      steepest_index <- which.max(grid$slope)
      
      search_start <- steepest_index + 1L
      
      # Search after the steepest rise, not only before the
      # global maximum. This allows gradual plateaus.
      if (search_start <= nrow(grid) - sustained_points + 1L) {
        
        plateau_start <- NA_integer_
        
        for (i in seq.int(
          search_start,
          nrow(grid) - sustained_points + 1L
        )) {
          
          slope_window <- grid$slope[
            i:(i + sustained_points - 1L)
          ]
          
          if (all(is.finite(slope_window)) &&
              all(abs(slope_window) < threshold)) {
            
            plateau_start <- i
            break
          }
        }
        
        if (!is.na(plateau_start)) {
          results[[length(results) + 1L]] <- data.frame(
            variable = xvar,
            LUE_series = yvar,
            transition = "Estimated plateau onset",
            x_value = grid$x[plateau_start],
            fitted_LUE = grid$yhat[plateau_start]
          )
        }
      }
    }
  }
  
  # ----------------------------------------------------------
  # Air temperature and MLSWI26: turning points
  # ----------------------------------------------------------
  if (xvar %in% c("Tair_site", "MLSWI26")) {
    # Smooth the derivative slightly to avoid counting
    # every tiny numerical fluctuation as a turning point.
    slope_smoothed <- stats::filter(
      grid$slope,
      filter = rep(1 / 11, 11),
      sides = 2
    )
    slope_smoothed <- as.numeric(slope_smoothed)
    # Ignore slopes very close to zero.
    finite_slopes <- slope_smoothed[is.finite(slope_smoothed)]
    if (length(finite_slopes) > 0) {
      slope_tolerance <- 0.02 * max(abs(finite_slopes))
      
      slope_sign <- ifelse(
        !is.finite(slope_smoothed) |
          abs(slope_smoothed) < slope_tolerance,
        0,
        sign(slope_smoothed)
      )
      
      # Fill zero-slope gaps using the nearest previous
      # nonzero sign to reduce false turning points.
      for (i in seq_along(slope_sign)) {
        if (slope_sign[i] == 0 && i > 1) {
          slope_sign[i] <- slope_sign[i - 1]
        }
      }
      
      valid <- which(slope_sign != 0)
      
      if (length(valid) > 1) {
        
        changes <- which(
          diff(slope_sign[valid]) != 0
        )
        
        for (j in changes) {
          
          i <- valid[j + 1L]
          
          # Require the new direction to persist for a
          # minimum number of grid points.
          end_i <- min(
            i + sustained_points - 1L,
            length(slope_sign)
          )
          
          new_signs <- slope_sign[i:end_i]
          new_signs <- new_signs[new_signs != 0]
          
          if (length(new_signs) < sustained_points / 2) {
            next
          }
          
          if (sum(new_signs == slope_sign[i]) <
              length(new_signs) * 0.8) {
            next
          }
          
          results[[length(results) + 1L]] <- data.frame(
            variable = xvar,
            LUE_series = yvar,
            transition = if (slope_sign[valid[j]] > 0) {
              "Increasing to declining"
            } else {
              "Declining to increasing"
            },
            x_value = grid$x[i],
            fitted_LUE = grid$yhat[i]
          )
        }
      }
    }
  }
  
  dplyr::bind_rows(results)
}
transition_results <- purrr::map_dfr(xvars, function(x) {
  purrr::map_dfr(yvars, function(y_name) {
    find_transitions(
      data = rf_data,
      xvar = x,
      yvar = y_name
    )
  })
})
print(as.data.frame(transition_results), row.names = FALSE)
print(tibble::as_tibble(transition_results), n = Inf)

# ============================================================
#3.2.2 Temporal pattern of GPP across the growing season. 
# ============================================================
# Ensure model names are characters
peaks <- peaks %>%
  mutate(model = as.character(model))

# Calculate mean and SD across site-seasons
peak_summary <- peaks %>%
  group_by(model) %>%
  summarise(
    mean_gpp = mean(peak_gpp, na.rm = TRUE),
    sd_gpp   = sd(peak_gpp, na.rm = TRUE),
    mean_gdd = mean(peak_gdd, na.rm = TRUE),
    sd_gdd   = sd(peak_gdd, na.rm = TRUE),
    .groups = "drop"
  )

# Extract statistics for each model
get_stats <- function(model_name) {
  x <- peak_summary %>% dplyr::filter(model == model_name)
  
  if (nrow(x) != 1) {
    stop(paste("Model not found or duplicated:", model_name))
  }
  
  x
}

EC    <- get_stats("EC")
LUERF <- get_stats("LUERF")
VI    <- get_stats("VI")
VPM   <- get_stats("VPM")

# Difference between average peak GPP for VPM and EC
vpm_gpp_difference <- VPM$mean_gpp - EC$mean_gpp

# Format values and construct the complete paragraph
paragraph <- sprintf(
  paste0(
    "On average, GPP[EC] reached a maximum of %.2f \u00B1 %.2f ",
    "g C m-2 day-1 at GDDcum %.1f \u00B1 %.1f \u2103, while ",
    "GPP[LUERF] matched the timing and magnitude with an average ",
    "peak of %.2f \u00B1 %.2f g C m-2 day-1 at GDDcum ",
    "%.1f \u00B1 %.1f \u2103. The GPP[VI] model produced slightly ",
    "lower average peak GPP (%.2f \u00B1 %.2f g C m-2 day-1) ",
    "and peaked later (GDDcum %.1f \u00B1 %.1f \u2103). In contrast, ",
    "the GPP[VPM] model predicted an average peak of %.2f \u00B1 %.2f ",
    "g C m-2 day-1, %.2f g C m-2 day-1 higher than EC, and a ",
    "peak timing of GDDcum %.1f \u00B1 %.1f \u2103."
  ),
  EC$mean_gpp, EC$sd_gpp, EC$mean_gdd, EC$sd_gdd,
  LUERF$mean_gpp, LUERF$sd_gpp, LUERF$mean_gdd, LUERF$sd_gdd,
  VI$mean_gpp, VI$sd_gpp, VI$mean_gdd, VI$sd_gdd,
  VPM$mean_gpp, VPM$sd_gpp, vpm_gpp_difference,
  VPM$mean_gdd, VPM$sd_gdd
)

cat("\n\n===== MANUSCRIPT PARAGRAPH =====\n\n")
cat(paragraph, "\n")
# ============================================================
# EXTRACT AND PRINT LUE SEASONAL PATTERN & ASSOCIATION PARAGRAPHS
# ============================================================

# 1. Extract values from transition_results dataframe
# Maximum fitted LUE and its corresponding GDD / DAP values
max_lue_row <- transition_results %>% dplyr::filter(variable == "DAP" & LUE_series == "LUE" & transition == "Fitted maximum")
plateau_row <- transition_results %>% dplyr::filter(variable == "DAP" & LUE_series == "LUE" & transition == "Estimated plateau onset")

temp_max_row <- transition_results %>% dplyr::filter(variable == "Tair_site" & LUE_series == "LUE" & transition == "Increasing to declining")
temp_min_row <- transition_results %>% dplyr::filter(variable == "Tair_site" & LUE_series == "LUE" & transition == "Declining to increasing")

mlswi_inc_row <- transition_results %>% dplyr::filter(variable == "MLSWI26" & LUE_series == "LUE" & transition == "Increasing to declining")

# 2. Construct Paragraph 1: Seasonal Patterns & Peak LUE
paragraph_1 <- sprintf(
  paste0(
    "The observed LUE (LUE_observed) values vary across the whole growing season and show a non-linear pattern ",
    "with GDD_cum (Fig. 1). After screening for physically implausible values (LUE_observed < 0), LUE_observed ",
    "was lowest during early crop establishment and tillering (below ~300 °C GDD_cum). After 500 GDD_cum, ",
    "the value of LUE_observed starts to increase with the increase of GDD_cum. It increased through the late vegetative ",
    "and reproductive phases to a seasonal peak of ~%.2f gC mol-1 photon at ~1000–1100 °C GDD_cum, ",
    "which approximately corresponds to panicle development through heading phase. ",
    "LUE_observed declined and plateaued at ~%.2f gC mol-1 photon during grain filling and ripening, before harvest."
  ),
  max_lue_row$fitted_LUE,
  plateau_row$fitted_LUE
)

# 3. Construct Paragraph 2: Associations and Correlations
paragraph_2 <- sprintf(
  paste0(
    "The LUERF predictions exhibited similar patterns of association with environmental and vegetation variables ",
    "as compared to LUE_observed. LUE_observed and LUERF showed negative associations with VPD_site and nonlinear associations ",
    "with DAP, MLSWI26, and air temperature (Fig. 2). LUE_observed increasing and then plateauing across DAP %.0f ",
    "and increasing before declining at higher air temperatures up to %.1f°C, while the association with MLSWI26 was weak. ",
    "We assessed the strength and direction of associations using both Kendall’s tau (τ) and Pearson’s correlation coefficient (r) ",
    "to evaluate linear and monotonic relationships between LUE and predictor variables. The magnitudes and directions of the Kendall’s τ ",
    "and Pearson’s r coefficients were generally similar between LUE_observed and LUERF, indicating the RF predictions retained ",
    "the observed relationships between LUE and the environmental and vegetation variables."
  ),
  plateau_row$x_value,
  temp_max_row$x_value
)

cat("\n\n===== LUE SEASONAL PATTERNS PARAGRAPH =====\n\n")
cat(paragraph_1, "\n\n")
cat(paragraph_2, "\n")

# ============================================================
# EXTRACT AND PRINT PEAK TIMING ERROR PARAGRAPH (FIXED)
# ============================================================
# Extract rounded values for dPeak
bda_luerf <- round(peak_delta %>% dplyr::filter(site == "US-BDA 2015" & model == "LUERF") %>% dplyr::pull(dPeak))
of4_luerf  <- round(peak_delta %>% dplyr::filter(site == "US-OF4 2018" & model == "LUERF") %>% dplyr::pull(dPeak))

get_dpeak_rounded <- function(s, m) {
  round(peak_delta %>% dplyr::filter(site == s & model == m) %>% dplyr::pull(dPeak))
}

# Construct the dynamic paragraph line using %+.0f or %d for integers
peak_timing_paragraph <- sprintf(
  paste0(
    "GPP_LUERF tracked peak GDD_cum timing most accurately ",
    "(\u0394Peak_GDD = %d to %d \u00B0C GDD_cum at US-BDA 2015 and US-OF4 2018), ",
    "while GPP_VI and GPP_VPM delayed peak timing by +%d ",
    "to +%d \u00B0C GDD_cum. At US-HRC 2017, ",
    "all models exhibited a delayed peak (\u0394Peak_GDD ",
    "= +%d to +%d \u00B0C GDD_cum)."
  ),
  bda_luerf, of4_luerf,
  min(get_dpeak_rounded("US-BDA 2015", "VI"), get_dpeak_rounded("US-OF4 2018", "VI")),
  max(get_dpeak_rounded("US-BDA 2015", "VPM"), get_dpeak_rounded("US-OF4 2018", "VPM")),
  min(get_dpeak_rounded("US-HRC 2017", "LUERF"), get_dpeak_rounded("US-HRC 2017", "VI")),
  max(get_dpeak_rounded("US-HRC 2017", "VI"), get_dpeak_rounded("US-HRC 2017", "VPM"))
)

cat("\n\n===== PEAK TIMING PARAGRAPH =====\n\n")
cat(peak_timing_paragraph, "\n")


# ============================================================
#The inclusion of environmental and meteorological variables improved GPP estimate
# ============================================================
luerf_mag_pct <- ((LUERF$mean_gpp - EC$mean_gpp) / EC$mean_gpp) * 100
vi_mag_pct    <- ((VI$mean_gpp - EC$mean_gpp) / EC$mean_gpp) * 100
vpm_mag_pct   <- ((VPM$mean_gpp - EC$mean_gpp) / EC$mean_gpp) * 100

# Percentage differences for peak timing (GDDcum) relative to EC
luerf_gdd_pct <- ((LUERF$mean_gdd - EC$mean_gdd) / EC$mean_gdd) * 100
vi_gdd_pct    <- ((VI$mean_gdd - EC$mean_gdd) / EC$mean_gdd) * 100
vpm_gdd_pct   <- ((VPM$mean_gdd - EC$mean_gdd) / EC$mean_gdd) * 100

# Format the percentage comparison paragraph
pct_paragraph <- sprintf(
  paste0(
    "On average across the test sites, GPP_LUERF predicted a peak magnitude ",
    "~%.1f%% lower and a peak timing ~%.1f%% later in GDDcum than GPP_EC, ",
    "while GPP_VI underestimated peak magnitude by ~%.1f%% and delayed peak ",
    "timing by ~%.1f%% in GDDcum relative to GPP_EC. GPP_VPM overestimated ",
    "peak magnitude by ~%.1f%% and delayed peak timing by ~%.1f%% in GDDcum relative to GPP_EC."
  ),
  abs(luerf_mag_pct), abs(luerf_gdd_pct),
  abs(vi_mag_pct), vi_gdd_pct,
  vpm_mag_pct, vpm_gdd_pct
)

cat("\n\n===== PERCENTAGE SUMMARY PARAGRAPH =====\n\n")
cat(pct_paragraph, "\n")


# Assuming 'metrics' dataframe contains columns: site, model, R2, MAE, MBE
# Calculate average metrics across the test site-seasons for each model
model_avg_metrics <- metrics %>%
  group_by(model) %>%
  summarise(
    mean_R2  = mean(R2, na.rm = TRUE),
    mean_MAE = mean(MAE, na.rm = TRUE),
    mean_MBE = mean(MBE, na.rm = TRUE),
    .groups = "drop"
  )

# Extract values for LUERF, VI, and VPM
luerf_m <- model_avg_metrics %>% dplyr::filter(model == "LUERF")
vi_m   <- model_avg_metrics %>% dplyr::filter(model == "VI")
vpm_m  <- model_avg_metrics %>% dplyr::filter(model == "VPM")

# Calculate percentage differences relative to VI and VPM
# R2: higher is better (% higher = (LUERF - Other) / Other * 100)
r2_vs_vi_pct  <- ((luerf_m$mean_R2 - vi_m$mean_R2) / vi_m$mean_R2) * 100
r2_vs_vpm_pct <- ((luerf_m$mean_R2 - vpm_m$mean_R2) / vpm_m$mean_R2) * 100

# MAE: lower is better (% lower = (Other - LUERF) / Other * 100)
mae_vs_vi_pct  <- ((vi_m$mean_MAE - luerf_m$mean_MAE) / vi_m$mean_MAE) * 100
mae_vs_vpm_pct <- ((vpm_m$mean_MAE - luerf_m$mean_MAE) / vpm_m$mean_MAE) * 100

# Format and generate the results paragraph
stats_paragraph <- sprintf(
  paste0(
    "In the independent test set of three site seasons, GPP_LUERF achieved an MAE of %.2f g C m-2 day-1, ",
    "R2 of %.2f, and MBE of %.2f g C m-2 day-1. ",
    "GPP_LUERF showed ~%.1f%% and ~%.1f%% higher R2, and ~%.1f%% and ~%.1f%% lower MAE ",
    "compared to GPP_VI and GPP_VPM, respectively."
  ),
  luerf_m$mean_MAE, luerf_m$mean_R2, luerf_m$mean_MBE,
  r2_vs_vi_pct, r2_vs_vpm_pct,
  mae_vs_vi_pct, mae_vs_vpm_pct
)

cat("\n\n===== STATS SUMMARY PARAGRAPH =====\n\n")
cat(stats_paragraph, "\n")


luerf_test_mae <- luerf_m$mean_MAE # or your specific test MAE value (~1.32 or 1.62)
vi_test_mae    <- vi_m$mean_MAE    # or your specific test MAE value (~2.64)
comparison_paragraph <- sprintf(
  paste0(
    "The GPP_LUERF model outperforms GPP_VI in all metrics (MAE, and R2) ",
    "except MBE in the training and validation sets. The MAE difference ",
    "(%.2f vs. %.2f g C m-2 day-1) in the testing set is noticeable but ",
    "still within an acceptable range for many applications, especially ",
    "where simplicity and scalability are important."
  ),
  luerf_test_mae, vi_test_mae
)

cat("\n\n===== COMPARISON PARAGRAPH =====\n\n")
cat(comparison_paragraph, "\n")

#
# ============================================================
# 4.3 Spatial Transferability and Regional Applicability
# ============================================================
if (exists("spatial_comparison") && nrow(spatial_comparison) >= 2) {
  
  # Extract GPP values from spatial_comparison using Metric row filtering
  ne_to_cent_r2  <- spatial_comparison$NE_to_Central_GPP[spatial_comparison$Metric == "R2"]
  ne_to_cent_mae <- spatial_comparison$NE_to_Central_GPP[spatial_comparison$Metric == "MAE"]
  
  cent_to_ne_r2  <- spatial_comparison$Central_to_NE_GPP[spatial_comparison$Metric == "R2"]
  cent_to_ne_mae <- spatial_comparison$Central_to_NE_GPP[spatial_comparison$Metric == "MAE"]
  
  # Format and construct paragraph
  spatial_paragraph <- sprintf(
    paste0(
      "Looking at GPP predictions between NE and Central Arkansas, GPP_LUERF model ",
      "shows strong spatial transferability. When trained on NE sites and tested on Central sites, ",
      "the model achieves R2 = %.2f and MAE = %.2f g C m-2 day-1, indicating that it explains ",
      "over 80%% of the variability in GPP with relatively low average error. Conversely, when trained ",
      "on Central sites and tested on NE sites, the model maintains strong performance with R2 = %.2f ",
      "and MAE = %.2f g C m-2 day-1, showing slightly lower average error but a marginally reduced R2."
    ),
    ne_to_cent_r2, ne_to_cent_mae,
    cent_to_ne_r2, cent_to_ne_mae
  )
  
  cat("\n\n===== SPATIAL TRANSFER PARAGRAPH =====\n\n")
  cat(spatial_paragraph, "\n")
  
} else {
  cat("\nspatial_comparison does not exist or has fewer than 2 rows.\n")
}


# ==============================================================================
# 4.5 Environmental factors correlating with GPP
# ==============================================================================
top_5_vars <- mean_importance %>%
  arrange(desc(Mean_IncMSE)) %>%
  slice_head(n = 5)

# Extract individual %IncMSE values and names for the top 5
imp_vals  <- top_5_vars$Mean_IncMSE
var_names <- as.character(top_5_vars$Variable)

# Define line_1 here so it exists before being printed
line_1 <- sprintf(
  paste0(
    "The five most important predictors for LUE are %s, %s, %s, %s, and %s, ",
    "identified based on variable importance (%s Increase in MSE), ",
    "with importance values of %.2f, %.2f, %.2f, %.2f, and %.2f, respectively (Fig. S10)."
  ),
  var_names[1], var_names[2], var_names[3], var_names[4], var_names[5],
  "%",
  imp_vals[1], imp_vals[2], imp_vals[3], imp_vals[4], imp_vals[5]
)

cat("\n\n===== TOP 5 VARIABLE IMPORTANCE PARAGRAPH =====\n\n")
cat(line_1, "\n")

# ============================================================
# CONCLUSION: POOLED INDEPENDENT TEST-SET PERFORMANCE
# ============================================================
get_metric_val <- function(model_name, col_name) {
  val_str <- final_table %>%
    dplyr::filter(Model == model_name) %>%
    dplyr::pull(!!rlang::sym(col_name))
  
  as.numeric(stringr::str_extract(val_str, "^[0-9.]+"))
}
# Extract pooled testing R2 and MAE
luerf_test_r2  <- get_metric_val("GPPLUERF", "Test_R2")
vi_test_r2     <- get_metric_val("GPPVI", "Test_R2")
vpm_test_r2    <- get_metric_val("GPPVPM", "Test_R2")
luerf_test_mae <- get_metric_val("GPPLUERF", "Test_MAE")
vi_test_mae    <- get_metric_val("GPPVI", "Test_MAE")
vpm_test_mae   <- get_metric_val("GPPVPM", "Test_MAE")
# Calculate percentage improvement in pooled test-set R2
r2_vs_vi_pct  <- ((luerf_test_r2 - vi_test_r2) / vi_test_r2) * 100
r2_vs_vpm_pct <- ((luerf_test_r2 - vpm_test_r2) / vpm_test_r2) * 100
# Calculate percentage reduction in pooled test-set MAE
mae_vs_vi_pct  <- ((vi_test_mae - luerf_test_mae) / vi_test_mae) * 100
mae_vs_vpm_pct <- ((vpm_test_mae - luerf_test_mae) / vpm_test_mae) * 100
# Generate results paragraph
testing_paragraph <- sprintf(
  paste0(
    "Across the pooled independent test set comprising three site-seasons, ",
    "GPPLUERF achieved %.2f%% and %.2f%% higher R2 than GPPVI and GPPVPM, ",
    "respectively, while reducing MAE by %.2f%% and %.2f%%, respectively."
  ),
  r2_vs_vi_pct, r2_vs_vpm_pct,
  mae_vs_vi_pct, mae_vs_vpm_pct
)
cat("\n\n===== POOLED INDEPENDENT TEST-SET SUMMARY =====\n\n")
cat(testing_paragraph, "\n")

# ============================================================
# EXTRACT AND PRINT VARIABLE IMPORTANCE PARAGRAPH
# ============================================================

# Extract top variables based on %IncMSE (Mean_IncMSE)
top_mse_vars <- mean_importance %>%
  dplyr::arrange(dplyr::desc(Mean_IncMSE)) %>%
  dplyr::pull(Variable)

# Extract top variables based on Gini index (Mean_IncNodePurity)
top_gini_vars <- mean_importance %>%
  dplyr::arrange(dplyr::desc(Mean_IncNodePurity)) %>%
  dplyr::pull(Variable)

# Format and construct the paragraph
importance_paragraph <- sprintf(
  paste0(
    "Using GPPLUERF, our results showed that %s was the most important feature ",
    "based on the %%IncMSE (Fig. S9 (A)) and the Gini index, followed by %s, %s, %s, ",
    "and %s for predicting LUERF.\n",
    "Gini variable importance ranked %s, %s, %s, and %s ",
    "as the most important variables (Fig. S9 (B))."
  ),
  top_mse_vars[1], top_mse_vars[2], top_mse_vars[3], top_mse_vars[4], top_mse_vars[5],
  top_gini_vars[1], top_gini_vars[2], top_gini_vars[3], top_gini_vars[4]
)

cat("\n\n===== VARIABLE IMPORTANCE PARAGRAPH =====\n\n")
cat(importance_paragraph, "\n")

# ============================================================
# TWO-PANEL FIGURE: RI4XS AND MLSWI26
# ============================================================
pA <- plot_dual("RI4XS",   "RI4XS",   show_y = TRUE) + plot_style
pB <- plot_dual("MLSWI26", "MLSWI26") + plot_style + labs(y = NULL)

LUEbiophysical_2panel <- (pA | pB) +
  plot_annotation(
    tag_levels = "A",
    theme = theme(
      plot.tag = element_text(
        size = 18, face = "bold",
        hjust = 0, vjust = 1
      ),
      plot.tag.position = "topright"
    )
  ) +
  plot_layout(guides = "collect") &
  theme(
    legend.position = "bottom",
    legend.direction = "horizontal",
    legend.justification = "center",
    legend.key.width = unit(3.5, "cm"),
    legend.text = element_text(size = 10),
    legend.title = element_text(size = 12, face = "bold")
  )

LUEbiophysical_2panel

ggsave(
  "LUEbiophysical_RI4XS_MLSWI26.png",
  LUEbiophysical_2panel,
  path = "C:/Users/rbmahbub/Documents/RProjects/GapfillingOtherRiceSites/Figure/PaperFigure",
  width = 12,
  height = 5.5,
  dpi = 300,
  units = "in"
)


