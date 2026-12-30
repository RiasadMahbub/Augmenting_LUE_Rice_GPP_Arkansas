#############################################
## Main Analysis Script for LUE and GPP Modeling
## Using Random Forest with Cross-Validation
#############################################
# source("VIMeteoCheck.R")  # Loads sitecombineddata and VImeteo20152018combine

# ===========================================================
# 1. LIBRARIES
# ===========================================================
library(ggplot2)
library(dplyr)
library(tidyr)
library(ggpubr)
library(randomForest)
library(viridis)
library(Metrics)
library(utils)

# hydroGOF is reloaded last so its functions (e.g. NSE) sit on top of the
# search path. NOTE: it also masks Metrics::mae / Metrics::rmse. If you want
# the Metrics versions, call them explicitly as Metrics::mae().
unloadNamespace("hydroGOF")
library(hydroGOF)
# ===========================================================
# 2. PARAMETERS
# ===========================================================
tbase <- 10   # base temperature (deg C) for growing degree days
calculate_gdd <- function(tmax, tmin, tbase) {
  tmax_adjusted <- ifelse(tmax > 30, 30, tmax)
  tmin_adjusted <- ifelse(tmin < 10, 10, tmin)
  tmean <- (tmax_adjusted + tmin_adjusted) / 2
  gdd <- tmean - tbase
  ifelse(gdd < 0, 0, gdd)
}
calculate_fapar_beer <- function(LAI, K = 0.5) {
  1 - exp(-K * LAI)
}
make_metric_df <- function(train_metric, val_metric, metric_name) {# Stack train/validation metric values into one long data frame
  bind_rows(
    data.frame(MetricValue = train_metric, Dataset = "Train",      Metric = metric_name),
    data.frame(MetricValue = val_metric,   Dataset = "Validation", Metric = metric_name)
  )
}
plot_pred_vs_obs <- function(observed, predicted, title, metrics, color) {# Predicted vs observed scatter with metrics text
# metrics order: R2, MAE, RMSE, Bias, NSE
  valid_indices <- complete.cases(observed, predicted)
  df <- data.frame(
    Observed  = observed[valid_indices],
    Predicted = predicted[valid_indices]
  )
  
  m <- as.numeric(unlist(metrics))
  metrics_text <- paste0(
    "R² = ",   round(m[1], 3), "\n",
    "MAE = ",  round(m[2], 3), "\n",
    "RMSE = ", round(m[3], 3), "\n",
    "Bias = ", round(m[4], 3), "\n",
    "NSE = ",  round(m[5], 3)
  )
  
  ggplot(df, aes(x = Observed, y = Predicted)) +
    geom_point(alpha = 0.4, color = color) +
    geom_abline(slope = 1, intercept = 0, color = "red", linetype = "dashed") +
    ggtitle(title) +
    theme_minimal() +
    annotate("text",
             x = min(df$Observed, na.rm = TRUE),
             y = max(df$Predicted, na.rm = TRUE),
             label = metrics_text,
             hjust = 0, vjust = 1,
             size = 4, color = "black",
             fontface = "bold", lineheight = 1.1)
}

# ===========================================================
# 4. DATA PREPARATION (done once)
# ===========================================================
# Join site (flux tower) data with satellite/meteorology data
joined_df <- sitecombineddata %>%
  dplyr::left_join(
    VImeteo20152018combine %>% dplyr::select(-Date, -DOY),
    by = "siteyeardate"
  )
stopifnot(nrow(joined_df) == nrow(sitecombineddata))          # 2420
stopifnot(!anyDuplicated(joined_df[c("siteyear", "Date")]))

# Cumulative sum within each site-year, treating NA as 0
cum_by_siteyear <- function(x, siteyear) {
  ave(x, siteyear, FUN = function(v) cumsum(ifelse(is.na(v), 0, v)))
}

joined_df <- joined_df %>%
  dplyr::mutate(
    gdd             = calculate_gdd(tmax, tmin, tbase),
    cumulative_gdd  = cum_by_siteyear(gdd,  siteyear),
    cumulative_VARI = cum_by_siteyear(VARI, siteyear),
    cumulative_dayl = cum_by_siteyear(dayl, siteyear),
    fAPAR = calculate_fapar_beer(Lai),
    APAR  = fAPAR * PAR_site,
    LUE   = GPP_site / APAR,
    LUE   = ifelse(is.finite(LUE), LUE, NA),
    Et    = Ec + Ei + Es          # total evapotranspiration
  )

# Main modeling data frame (created AFTER all derived columns exist)
rf_data <- joined_df

# Site-year groups
original_train_siteyears <- c("USBDA2016", "USBDC2016", "USOF22017", "USHRC2016",
                              "USOF62018", "USOF52018", "USHRC2015", "USHRA2015",
                              "USBDC2015", "USOF32017")
original_val_siteyears <- c("USOF12017", "USHRA2016", "USHRA2017")
original_test_siteyears <- c("USHRC2017", "USBDA2015", "USOF42018")
# -------------------------------------------------------------------
# Model Setup
# -------------------------------------------------------------------
final_features <- c("VPD_site", "DOP", "MLSWI26",
                    "RI4XS", "Et", "DAP", 
                    "dayl", "Tair_site", "swir1", "MRBVI")

# keep the columns needed for GPP conversion, merging and plotting
keep_columns <- unique(c(
  "siteyeardate", "siteyear", "Variety",
  "GPP_site", "PAR_site", "fAPAR", "Lai", "LUE",
  "EVI", "LSWI","IAVI","cumulative_gdd",  "rH_site", "cumulative_gdd",
  final_features
))

rf_data_full <- joined_df          # all columns preserved
rf_data <- joined_df %>%
  dplyr::select(dplyr::all_of(keep_columns)) %>%
  dplyr::filter(is.finite(LUE) & !is.na(LUE))

# everything in rf_data that is not a predictor
cols_to_remove_for_model <- setdiff(names(rf_data), final_features)

# These are now directly the 'original' names from the mock data section
cv_pool_siteyears <- c(original_train_siteyears, original_val_siteyears)
fixed_test_siteyears <- original_test_siteyears
# -------------------------------------------------------------------
# Cross-Validation Setup
# -------------------------------------------------------------------
set.seed(54)
validation_combinations <- combn(unique(cv_pool_siteyears), 3)
num_combinations <- ncol(validation_combinations)

cv_results <- data.frame(
  Fold = integer(num_combinations),
  Val_SiteYears = character(num_combinations),
  Train_R2 = numeric(num_combinations), Train_MAE = numeric(num_combinations),
  Train_RMSE = numeric(num_combinations), Train_Bias = numeric(num_combinations),
  Train_NSE = numeric(num_combinations),
  Val_R2 = numeric(num_combinations), Val_MAE = numeric(num_combinations),
  Val_RMSE = numeric(num_combinations), Val_Bias = numeric(num_combinations),
  Val_NSE = numeric(num_combinations),
  GPP_Train_R2 = numeric(num_combinations), GPP_Train_MAE = numeric(num_combinations),
  GPP_Train_RMSE = numeric(num_combinations), GPP_Train_Bias = numeric(num_combinations),
  GPP_Train_NSE = numeric(num_combinations),
  GPP_Val_R2 = numeric(num_combinations), GPP_Val_MAE = numeric(num_combinations),
  GPP_Val_RMSE = numeric(num_combinations), GPP_Val_Bias = numeric(num_combinations),
  GPP_Val_NSE = numeric(num_combinations),
  stringsAsFactors = FALSE
)

# List to store predictions from each validation fold for later averaging
all_cv_val_preds <- list()

# List to store variable importance matrices from each fold
all_lue_importance_measures <- list()

# -------------------------------------------------------------------
# Cross-Validation Loop
# -------------------------------------------------------------------

print("Starting Cross-Validation...")

for (i in 1:num_combinations) {
  current_val_sites <- validation_combinations[, i]
  current_train_sites <- setdiff(unique(cv_pool_siteyears), current_val_sites)
  
  cat(paste0("\nCV Fold ", i, "/", num_combinations, "\n"))
  cat("Validation Site-Years: ", paste(current_val_sites, collapse = ", "), "\n")
  
  # Subset data using the original rf_data which includes 'siteyeardate'
  current_train_set <- subset(rf_data, siteyear %in% current_train_sites)
  current_val_set <- subset(rf_data, siteyear %in% current_val_sites)
  
  if (nrow(current_train_set) == 0 || nrow(current_val_set) == 0) {
    cat("Skipping fold due to empty train or validation set.\n")
    # Store NA for importance if fold is skipped
    all_lue_importance_measures[[i]] <- NA
    next
  }
  
  # Prepare model input: select only actual predictors + LUE response
  # Use setdiff to exclude all columns that are not predictors for the RF model
  predictor_names_for_rf <- setdiff(names(current_train_set),
                                    c(cols_to_remove_for_model, "LUE"))
  
  train_model_input <- current_train_set %>%
    dplyr::select(all_of(predictor_names_for_rf))
  train_model_input$LUE <- current_train_set$LUE # Add LUE back as response
  
  val_predict_data <- current_val_set %>%
    dplyr::select(all_of(predictor_names_for_rf))
  
  # Train Random Forest
  # Ensure the model is trained on complete cases for LUE and predictors
  rf_model <- randomForest(
    LUE ~ ., data = train_model_input,
    ntree = 200, importance = TRUE, na.action = na.omit # Set importance to TRUE
  )
  
  # Store variable importance for this fold
  all_lue_importance_measures[[i]] <- randomForest::importance(rf_model)
  
  # Predict LUE
  current_train_set$LUE_pred <- predict(rf_model, newdata = train_model_input)
  current_val_set$LUE_pred <- predict(rf_model, newdata = val_predict_data)
  
  # Calculate GPP
  current_train_set$GPP_pred <- current_train_set$LUE_pred * current_train_set$PAR_site * current_train_set$fAPAR
  current_val_set$GPP_pred <- current_val_set$LUE_pred * current_val_set$PAR_site * current_val_set$fAPAR
  # Store predictions for this fold's validation set, along with siteyeardate
  val_preds_for_this_fold <- current_val_set %>%
    dplyr::select(siteyeardate, LUE_pred, GPP_pred)
  all_cv_val_preds[[i]] <- val_preds_for_this_fold
  
  # Store metrics
  cv_results[i, "Fold"] <- i
  cv_results[i, "Val_SiteYears"] <- paste(current_val_sites, collapse = ", ")
  
  # LUE Metrics (using Metrics:: for clarity and avoiding potential conflicts)
  # Ensure no NA values in LUE or LUE_pred for metric calculations
  valid_lue_train <- complete.cases(current_train_set$LUE, current_train_set$LUE_pred)
  valid_lue_val <- complete.cases(current_val_set$LUE, current_val_set$LUE_pred)
  
  cv_results[i, "Train_R2"] <- cor(current_train_set$LUE[valid_lue_train], current_train_set$LUE_pred[valid_lue_train])^2
  cv_results[i, c("Train_MAE", "Train_RMSE")] <- c(
    Metrics::mae(current_train_set$LUE[valid_lue_train], current_train_set$LUE_pred[valid_lue_train]),
    Metrics::rmse(current_train_set$LUE[valid_lue_train], current_train_set$LUE_pred[valid_lue_train])
  )
  cv_results[i, "Train_Bias"] <- mean(current_train_set$LUE_pred[valid_lue_train] - current_train_set$LUE[valid_lue_train])
  # Check if hydroGOF is loaded, otherwise use a placeholder or alternative NSE
  if ("package:hydroGOF" %in% search()) {
    cv_results[i, "Train_NSE"] <- hydroGOF::NSE(sim = as.vector(current_train_set$LUE_pred[valid_lue_train]), obs = as.vector(current_train_set$LUE[valid_lue_train]))
  } else {
    cv_results[i, "Train_NSE"] <- NA # Or implement a simple NSE if hydroGOF is not desired
  }
  
  cv_results[i, "Val_R2"] <- cor(current_val_set$LUE[valid_lue_val], current_val_set$LUE_pred[valid_lue_val])^2
  cv_results[i, c("Val_MAE", "Val_RMSE")] <- c(
    Metrics::mae(current_val_set$LUE[valid_lue_val], current_val_set$LUE_pred[valid_lue_val]),
    Metrics::rmse(current_val_set$LUE[valid_lue_val], current_val_set$LUE_pred[valid_lue_val])
  )
  cv_results[i, "Val_Bias"] <- mean(current_val_set$LUE_pred[valid_lue_val] - current_val_set$LUE[valid_lue_val])
  if ("package:hydroGOF" %in% search()) {
    cv_results[i, "Val_NSE"] <- hydroGOF::NSE(sim = as.vector(current_val_set$LUE_pred[valid_lue_val]), obs = as.vector(current_val_set$LUE[valid_lue_val]))
  } else {
    cv_results[i, "Val_NSE"] <- NA
  }
  
  # GPP Metrics
  valid_gpp_train <- complete.cases(current_train_set$GPP_site, current_train_set$GPP_pred)
  valid_gpp_val <- complete.cases(current_val_set$GPP_site, current_val_set$GPP_pred)
  
  cv_results[i, "GPP_Train_R2"] <- cor(current_train_set$GPP_site[valid_gpp_train], current_train_set$GPP_pred[valid_gpp_train])^2
  cv_results[i, c("GPP_Train_MAE", "GPP_Train_RMSE")] <- c(
    Metrics::mae(current_train_set$GPP_site[valid_gpp_train], current_train_set$GPP_pred[valid_gpp_train]),
    Metrics::rmse(current_train_set$GPP_site[valid_gpp_train], current_train_set$GPP_pred[valid_gpp_train])
  )
  cv_results[i, "GPP_Train_Bias"] <- mean(current_train_set$GPP_pred[valid_gpp_train] - current_train_set$GPP_site[valid_gpp_train])
  if ("package:hydroGOF" %in% search()) {
    cv_results[i, "GPP_Train_NSE"] <- hydroGOF::NSE(sim = as.vector(current_train_set$GPP_pred[valid_gpp_train]), obs = as.vector(current_train_set$GPP_site[valid_gpp_train]))
  } else {
    cv_results[i, "GPP_Train_NSE"] <- NA
  }
  
  cv_results[i, "GPP_Val_R2"] <- cor(current_val_set$GPP_site[valid_gpp_val], current_val_set$GPP_pred[valid_gpp_val])^2
  cv_results[i, c("GPP_Val_MAE", "GPP_Val_RMSE")] <- c(
    Metrics::mae(current_val_set$GPP_site[valid_gpp_val], current_val_set$GPP_pred[valid_gpp_val]),
    Metrics::rmse(current_val_set$GPP_site[valid_gpp_val], current_val_set$GPP_pred[valid_gpp_val])
  )
  cv_results[i, "GPP_Val_Bias"] <- mean(current_val_set$GPP_pred[valid_gpp_val] - current_val_set$GPP_site[valid_gpp_val])
  if ("package:hydroGOF" %in% search()) {
    cv_results[i, "GPP_Val_NSE"] <- hydroGOF::NSE(sim = as.vector(current_val_set$GPP_pred[valid_gpp_val]), obs = as.vector(current_val_set$GPP_site[valid_gpp_val]))
  } else {
    cv_results[i, "GPP_Val_NSE"] <- NA
  }
  
  # Print metrics for current fold
  cat(sprintf("LUE Train - R2: %.3f, MAE: %.3f, NSE: %.3f\n",
              cv_results[i, "Train_R2"], cv_results[i, "Train_MAE"], cv_results[i, "Train_NSE"]))
  cat(sprintf("LUE Val   - R2: %.3f, MAE: %.3f, NSE: %.3f\n",
              cv_results[i, "Val_R2"], cv_results[i, "Val_MAE"], cv_results[i, "Val_NSE"]))
  cat(sprintf("GPP Train - R2: %.3f, MAE: %.3f, NSE: %.3f\n",
              cv_results[i, "GPP_Train_R2"], cv_results[i, "GPP_Train_MAE"], cv_results[i, "GPP_Train_NSE"]))
  cat(sprintf("GPP Val   - R2: %.3f, MAE: %.3f, NSE: %.3f\n\n",
              cv_results[i, "GPP_Val_R2"], cv_results[i, "GPP_Val_MAE"], cv_results[i, "GPP_Val_NSE"]))
}

print("Cross-Validation Complete.")

# -------------------------------------------------------------------
# Process and Average Variable Importance from CV runs
# -------------------------------------------------------------------

print("Calculating mean variable importance from CV runs...")

# Filter out NA entries (from skipped folds)
valid_importance_measures <- all_lue_importance_measures[!is.na(all_lue_importance_measures)]

if (length(valid_importance_measures) > 0) {
  # Combine all importance matrices into a single data frame
  # This ensures proper alignment by variable name
  combined_importance_df <- bind_rows(lapply(valid_importance_measures, function(x) {
    as.data.frame(x) %>%
      tibble::rownames_to_column("Variable")
  }))
  
  # Calculate the mean for each importance metric for each variable
  mean_importance <- combined_importance_df %>%
    group_by(Variable) %>%
    summarise(
      Mean_IncMSE = mean(`%IncMSE`, na.rm = TRUE),
      Mean_IncNodePurity = mean(`IncNodePurity`, na.rm = TRUE),
      .groups = 'drop'
    ) %>%
    # Sort by Mean_IncMSE in descending order for better readability
    arrange(desc(Mean_IncMSE))
  
  cat("\n=== Mean LUE Variable Importance Across CV Folds ===\n")
  print(mean_importance)
  
} else {
  cat("\nNo valid variable importance measures to average from CV runs.\n")
}


# Final Model Training
# ===================================================

print("\nTraining final model on full CV pool...")
# Prepare model input for final training, excluding non-predictors
final_train_set <- subset(rf_data, siteyear %in% cv_pool_siteyears)
predictor_names_for_final_rf <- setdiff(names(final_train_set),
                                        c(cols_to_remove_for_model, "LUE"))

final_train_input <- final_train_set %>%
  dplyr::select(all_of(predictor_names_for_final_rf))
final_train_input$LUE <- final_train_set$LUE

final_rf_model <- randomForest(LUE ~ ., data = final_train_input,
                               ntree = 100, importance = TRUE, na.action = na.omit)

# Test Set Evaluation
# ====================================================

test_set <- subset(rf_data, siteyear %in% fixed_test_siteyears)
# Prepare test input, excluding non-predictors
predictor_names_for_test_input <- setdiff(names(test_set),
                                          c(cols_to_remove_for_model, "LUE"))
test_input <- test_set %>%
  dplyr::select(all_of(predictor_names_for_test_input))

# LUE predictions and metrics
test_set$LUE_pred <- predict(final_rf_model, newdata = test_input)

# Filter for complete cases for test set metrics as well
valid_lue_test <- complete.cases(test_set$LUE, test_set$LUE_pred)
test_LUE_R2 <- cor(test_set$LUE[valid_lue_test], test_set$LUE_pred[valid_lue_test])^2
test_LUE_MAE <- Metrics::mae(test_set$LUE[valid_lue_test], test_set$LUE_pred[valid_lue_test])
test_LUE_RMSE <- Metrics::rmse(test_set$LUE[valid_lue_test], test_set$LUE_pred[valid_lue_test])
test_LUE_Bias <- mean(test_set$LUE_pred[valid_lue_test] - test_set$LUE[valid_lue_test], na.rm = TRUE)
if ("package:hydroGOF" %in% search()) {
  test_LUE_NSE <- hydroGOF::NSE(sim = as.vector(test_set$LUE_pred[valid_lue_test]), obs = as.vector(test_set$LUE[valid_lue_test]))
} else {
  test_LUE_NSE <- NA
}

# GPP predictions and metrics
test_set$GPP_pred <- test_set$LUE_pred * test_set$PAR_site * test_set$fAPAR

valid_gpp_test <- complete.cases(test_set$GPP_site, test_set$GPP_pred)
test_GPP_R2 <- cor(test_set$GPP_site[valid_gpp_test], test_set$GPP_pred[valid_gpp_test])^2
test_GPP_MAE <- Metrics::mae(test_set$GPP_site[valid_gpp_test], test_set$GPP_pred[valid_gpp_test])
test_GPP_RMSE <- Metrics::rmse(test_set$GPP_site[valid_gpp_test], test_set$GPP_pred[valid_gpp_test])
test_GPP_Bias <- mean(test_set$GPP_pred[valid_gpp_test] - test_set$GPP_site[valid_gpp_test], na.rm = TRUE)
if ("package:hydroGOF" %in% search()) {
  test_GPP_NSE <- hydroGOF::NSE(sim = as.vector(test_set$GPP_pred[valid_gpp_test]), obs = as.vector(test_set$GPP_site[valid_gpp_test]))
} else {
  test_GPP_NSE <- NA
}

# Add LUE_predicted and GPP_predicted columns to rf_data
# ================

# Step 1: Calculate mean CV predictions for the cv_pool_siteyears
# Combine all validation predictions collected during the CV loop
combined_cv_val_preds <- bind_rows(all_cv_val_preds)

# Group by siteyeardate and calculate the mean prediction
mean_cv_predictions <- combined_cv_val_preds %>%
  group_by(siteyeardate) %>%
  summarise(
    LUE_predicted_cv_mean = mean(LUE_pred, na.rm = TRUE),
    GPP_predicted_cv_mean = mean(GPP_pred, na.rm = TRUE),
    .groups = 'drop' # Important to drop grouping after summarising
  )

# Step 2: Prepare final test set predictions with distinct names
final_test_predictions_df <- test_set %>%
  dplyr::select(siteyeardate, LUE_pred, GPP_pred) %>%
  rename(LUE_predicted_final_test = LUE_pred, GPP_predicted_final_test = GPP_pred)

# Step 3: Initialize rf_data with the new prediction columns
rf_data_with_final_predictions <- rf_data %>%
  mutate(LUE_predicted = NA_real_, GPP_predicted = NA_real_)

# Step 4: Populate LUE_predicted and GPP_predicted based on siteyear category

# For siteyears in cv_pool_siteyears, use the mean CV predictions
rf_data_with_final_predictions <- rf_data_with_final_predictions %>%
  left_join(mean_cv_predictions, by = "siteyeardate") %>%
  mutate(
    LUE_predicted = ifelse(siteyear %in% cv_pool_siteyears, LUE_predicted_cv_mean, LUE_predicted),
    GPP_predicted = ifelse(siteyear %in% cv_pool_siteyears, GPP_predicted_cv_mean, GPP_predicted)
  ) %>%
  dplyr::select(-LUE_predicted_cv_mean, -GPP_predicted_cv_mean) # Clean up temporary columns

# For siteyears in fixed_test_siteyears, use the final test set predictions
rf_data_with_final_predictions <- rf_data_with_final_predictions %>%
  left_join(final_test_predictions_df, by = "siteyeardate") %>%
  mutate(
    LUE_predicted = ifelse(siteyear %in% fixed_test_siteyears, LUE_predicted_final_test, LUE_predicted),
    GPP_predicted = ifelse(siteyear %in% fixed_test_siteyears, GPP_predicted_final_test, GPP_predicted)
  ) %>%
  dplyr::select(-LUE_predicted_final_test, -GPP_predicted_final_test) # Clean up temporary columns

# Overwrite the original rf_data with the updated version
rf_data <- rf_data_with_final_predictions

# At this point, rf_data now contains the 'LUE_predicted' and 'GPP_predicted' columns
# with values populated as per your requirements.
# You can inspect the first few rows to verify:
# print(head(rf_data %>% dplyr::select(siteyeardate, LUE, LUE_predicted, GPP_site, GPP_predicted)))


# Visualization Functions
# ================================================
metrics <- c(
  as.numeric(test_LUE_R2),
  as.numeric(test_LUE_MAE),
  as.numeric(test_LUE_RMSE),
  as.numeric(test_LUE_Bias),
  as.numeric(test_LUE_NSE)
)

plot_pred_vs_obs(
  test_set$LUE,
  test_set$LUE_pred,
  "Final RF Model: Predicted vs Observed LUE (Test Set)",
  metrics,
  "#F7DC6F"
)

plot_pred_vs_obs <- function(observed, predicted, title, metrics, color) {
  # 1. Handle missing values
  valid_indices <- complete.cases(observed, predicted)
  df <- data.frame(
    Observed = observed[valid_indices], 
    Predicted = predicted[valid_indices]
  )
  
  # 2. Create the annotation text
  # Ensure the metrics are stripped of any S7/class attributes
  m <- as.numeric(unlist(metrics))
  
  metrics_text <- paste0(
    "R\u00B2 = ", round(m[1], 3), "\n",
    "MAE = ", round(m[2], 3), "\n",
    "RMSE = ", round(m[3], 3), "\n",
    "Bias = ", round(m[4], 3), "\n",
    "NSE = ", round(m[5], 3)
  ) 
  
  # 3. Generate the plot
  # Explicitly use ggplot2:: to avoid namespace conflicts
  ggplot2::ggplot(df, ggplot2::aes(x = Observed, y = Predicted)) +
    ggplot2::geom_point(alpha = 0.4, color = color) +
    ggplot2::geom_abline(slope = 1, intercept = 0, color = "red", linetype = "dashed") +
    ggplot2::ggtitle(title) +
    ggplot2::theme_minimal() +
    ggplot2::annotate("text",
                      x = min(df$Observed, na.rm = TRUE),
                      y = max(df$Predicted, na.rm = TRUE),
                      label = metrics_text,
                      hjust = 0, vjust = 1,
                      size = 4, color = "black",
                      fontface = "bold",
                      lineheight = 1.1)
}



plot_performance_metrics <- function(df_all, df_test_points, title, colors) {
  ggplot2::ggplot(df_all, aes(x = Dataset, y = MetricValue, fill = Dataset)) +
    geom_boxplot(alpha = 0.6, outlier.shape = NA) +
    geom_jitter(width = 0.1, alpha = 0.4, size = 0.8, color = "black") +
    geom_point(data = df_test_points, aes(x = Dataset, y = MetricValue),
               color = colors["Test"], size = 4) +
    facet_wrap(~Metric, scales = "free_y", nrow = 2) +
    theme_minimal() +
    labs(title = title, y = "Metric Value", x = "") +
    scale_fill_manual(values = colors) +
    theme(legend.position = "none",
          strip.text = element_text(size = 12, face = "bold"))
}

# Generate Plots
# =========================================================

# Custom colors
custom_colors <- c("Train" = "#C39BD3", "Validation" = "#85C1E9", "Test" = "#F7DC6F")

# LUE Plots
plot_pred_vs_obs(test_set$LUE, test_set$LUE_pred,
                 "Final RF Model: Predicted vs Observed LUE (Test Set)",
                 c(test_LUE_R2, test_LUE_MAE, test_LUE_RMSE, test_LUE_Bias, test_LUE_NSE),
                 "#F7DC6F")
class("#F7DC6F")
class(test_LUE_NSE)
class(test_LUE_R2)
# Prepare LUE metric data
df_lue_all <- bind_rows(
  make_metric_df(cv_results$Train_R2, cv_results$Val_R2, "R2"),
  make_metric_df(cv_results$Train_MAE, cv_results$Val_MAE, "MAE"),
  make_metric_df(cv_results$Train_RMSE, cv_results$Val_RMSE, "RMSE"),
  make_metric_df(cv_results$Train_Bias, cv_results$Val_Bias, "Bias"),
  make_metric_df(cv_results$Train_NSE, cv_results$Val_NSE, "NSE")
)

df_lue_test_points <- data.frame(
  MetricValue = c(test_LUE_R2, test_LUE_MAE, test_LUE_RMSE, test_LUE_Bias, test_LUE_NSE),
  Dataset = factor("Test", levels = c("Train", "Validation", "Test")),
  Metric = c("R2", "MAE", "RMSE", "Bias", "NSE")
)

plot_performance_metrics(df_lue_all, df_lue_test_points,
                         "LUE Performance Metrics Across CV and Test Sets",
                         custom_colors)

# GPP Plots
plot_pred_vs_obs(test_set$GPP_site, test_set$GPP_pred,
                 "Final RF Model: Predicted vs Observed GPP (Test Set)",
                 c(test_GPP_R2, test_GPP_MAE, test_GPP_RMSE, test_GPP_Bias, test_GPP_NSE),
                 "#F7DC6F")

# Prepare GPP metric data
df_gpp_all <- bind_rows(
  make_metric_df(cv_results$GPP_Train_R2, cv_results$GPP_Val_R2, "R2"),
  make_metric_df(cv_results$GPP_Train_MAE, cv_results$GPP_Val_MAE, "MAE"),
  make_metric_df(cv_results$GPP_Train_RMSE, cv_results$GPP_Val_RMSE, "RMSE"),
  make_metric_df(cv_results$GPP_Train_Bias, cv_results$GPP_Val_Bias, "Bias"),
  make_metric_df(cv_results$GPP_Train_NSE, cv_results$GPP_Val_NSE, "NSE")
)

df_gpp_test_points <- data.frame(
  MetricValue = c(test_GPP_R2, test_GPP_MAE, test_GPP_RMSE, test_GPP_Bias, test_GPP_NSE),
  Dataset = factor("Test", levels = c("Train", "Validation", "Test")),
  Metric = c("R2", "MAE", "RMSE", "Bias", "NSE")
)

plot_performance_metrics(df_gpp_all, df_gpp_test_points,
                         "GPP Performance Metrics Across CV and Test Sets",
                         custom_colors)

# Variable Importance
# =====================================================
# Only run if final_rf_model was successfully trained and is not NULL
if (!is.null(final_rf_model)) {
  varImpPlot(final_rf_model, main = "Random Forest Variable Importance (Final Model)")
} else {
  cat("\nFinal Random Forest model was not trained. Skipping Variable Importance Plot.\n")
}

# Results Summary
# ========================================================

cat("\n=== Final Model Performance ===\n")
cat("LUE Test R2:", round(test_LUE_R2, 3), "\n")
cat("LUE Test MAE:", round(test_LUE_MAE, 3), "\n")
cat("LUE Test RMSE:", round(test_LUE_RMSE, 3), "\n")
cat("LUE Test Bias:", round(test_LUE_Bias, 3), "\n")
cat("LUE Test NSE:", round(test_LUE_NSE, 3), "\n\n")

cat("GPP Test R2:", round(test_GPP_R2, 3), "\n")
cat("GPP Test MAE:", round(test_GPP_MAE, 3), "\n")
cat("GPP Test RMSE:", round(test_GPP_RMSE, 3), "\n")
cat("GPP Test Bias:", round(test_GPP_Bias, 3), "\n")
cat("GPP Test NSE:", round(test_GPP_NSE, 3), "\n")

# Identify problematic site-years
# Split the Val_SiteYears string into a list (assuming cv_results is populated)
siteyear_list <- strsplit(cv_results$Val_SiteYears, ",\\s*")

# Flatten to a single vector of site-years
all_siteyears <- unlist(siteyear_list)

# Count occurrences
siteyear_counts <- sort(table(all_siteyears), decreasing = TRUE)

# Show site-years that appear more than once
problematic_siteyears <- names(siteyear_counts[siteyear_counts > 1])
if (length(problematic_siteyears) > 0) {
  cat("\nProblematic Site-Years (appearing more than once in validation sets):\n")
  print(siteyear_counts[problematic_siteyears])
} else {
  cat("\nNo site-years appeared more than once in validation sets.\n")
}

# Output result
cat("\nOverall Site-Year Counts in Validation Sets:\n")
print(siteyear_counts)

# Create a helper function to format mean ± SD
format_mean_sd <- function(x) {
  sprintf("%.2f \U00B1 %.2f", mean(x, na.rm = TRUE), sd(x, na.rm = TRUE)) # Using unicode for +/-
}

# Create the summary table
mean_sd_metrics <- data.frame(
  Metric = c("R2", "MAE", "RMSE", "Bias", "NSE"),
  Train = c(format_mean_sd(cv_results$GPP_Train_R2),
            format_mean_sd(cv_results$GPP_Train_MAE),
            format_mean_sd(cv_results$GPP_Train_RMSE),
            format_mean_sd(cv_results$GPP_Train_Bias),
            format_mean_sd(cv_results$GPP_Train_NSE)),
  Validation = c(format_mean_sd(cv_results$GPP_Val_R2),
                 format_mean_sd(cv_results$GPP_Val_MAE),
                 format_mean_sd(cv_results$GPP_Val_RMSE),
                 format_mean_sd(cv_results$GPP_Val_Bias),
                 format_mean_sd(cv_results$GPP_Val_NSE)),
  Test = sprintf("%.2f", c(test_GPP_R2, test_GPP_MAE, test_GPP_RMSE, test_GPP_Bias, test_GPP_NSE))
)

cat("\n=== GPP Performance Summary (Mean ± SD for CV, Single Value for Test) ===\n")
print(mean_sd_metrics, row.names = FALSE)




# LUE Performance Summary Table
mean_sd_metrics_lue <- data.frame(
  Metric = c("R2", "MAE", "RMSE", "Bias", "NSE"),
  Train = c(format_mean_sd(cv_results$Train_R2),
            format_mean_sd(cv_results$Train_MAE),
            format_mean_sd(cv_results$Train_RMSE),
            format_mean_sd(cv_results$Train_Bias),
            format_mean_sd(cv_results$Train_NSE)),
  Validation = c(format_mean_sd(cv_results$Val_R2),
                 format_mean_sd(cv_results$Val_MAE),
                 format_mean_sd(cv_results$Val_RMSE),
                 format_mean_sd(cv_results$Val_Bias),
                 format_mean_sd(cv_results$Val_NSE)),
  Test = sprintf("%.2f", c(test_LUE_R2, test_LUE_MAE, test_LUE_RMSE, test_LUE_Bias, test_LUE_NSE))
)
# ==============================================================================
# 6. PLOT AVERAGED VARIABLE IMPORTANCE =========================================
# ==============================================================================

if (!is.null(mean_importance) && nrow(mean_importance) > 0) {
  # Plot for Mean %IncMSE
  importance_plot <- ggplot(mean_importance, aes(x = Mean_IncMSE, y = reorder(Variable, Mean_IncMSE))) +
    geom_bar(stat = "identity", fill = "#4CAF50") + # Using a single pleasant green color
    labs(
      x = "% Increase in MSE (Mean)",
      y = NULL,
      title = "Mean Variable Importance (%IncMSE) Across CV Folds"
    ) +
    theme_minimal(base_size = 14) +
    theme(legend.position = "none") # No legend needed for single fill
  
  print(importance_plot) # Display the plot
  
  # Note: ggsave commented out as saving to local path might not be relevant in all environments
  # ggsave(
  #   filename = "C:/Users/rbmahbub/Documents/RProjects/GapfillingOtherRiceSites/Figure/PaperFigure/mean_incmse_importance.png",
  #   plot = importance_plot,
  #   width = 10,
  #   height = 8,
  #   dpi = 300
  # )
  
  # Plot for Mean Decrease in Gini (Node Impurity)
  gini_plot <- ggplot(mean_importance, aes(x = Mean_IncNodePurity, y = reorder(Variable, Mean_IncNodePurity))) +
    geom_bar(stat = "identity", fill = "#2196F3") + # Using a single pleasant blue color
    labs(
      x = "Mean Decrease in Gini (Node Impurity)",
      y = NULL,
      title = "Mean Variable Importance (Node Impurity) Across CV Folds"
    ) +
    theme_minimal(base_size = 14) +
    theme(legend.position = "none") # No legend needed for single fill
  
  print(gini_plot) # Display the plot
  
  # Note: ggsave commented out as saving to local path might not be relevant in all environments
  # ggsave(
  #   filename = "C:/Users/rbmahbub/Documents/RProjects/GapfillingOtherRiceSites/Figure/PaperFigure/mean_gini_importance.png",
  #   plot = gini_plot,
  #   width = 10,
  #   height = 8,
  #   dpi = 300
  # )
} else {
  cat("\nCannot plot variable importance: 'mean_importance' dataframe is empty or NULL.\n")
}
colnames(rf_data)
mean_importance$Variable
mean_importance


#------------------------------------------
#Central Arkansas on validation set and predict on NE Arkansas
#----------------------------------------------


#------------------------------------------
# -------------------------------------------------------------------
# 3. Spatial Transferability Logic
# -------------------------------------------------------------------

# Geography Definitions
central_sites <- c("USHRA2015", "USHRA2016", "USHRA2017", "USHRC2015",
                   "USHRC2016", "USHRC2017")
ne_sites      <- setdiff(unique(rf_data$siteyear), central_sites)

run_spatial_transfer <- function(data, train_sites, test_sites, title_suffix) {
  cat(paste0("\n--- Starting Spatial Transfer: ", title_suffix, " ---\n"))
  train_pool <- data %>%  dplyr::filter(siteyear %in% train_sites)
  test_set   <- data %>%  dplyr::filter(siteyear %in% test_sites)
  # A. Internal CV (Leave-One-Site-Year-Out)
  cv_results_list <- list()
  unique_train_years <- unique(train_pool$siteyear)
  for(sy in unique_train_years) {
    fold_train <- train_pool %>% dplyr::filter(siteyear != sy)
    fold_val   <- train_pool %>% dplyr::filter(siteyear == sy)
    
    rf_fold <- randomForest(as.formula(paste("LUE ~", paste(predictor_names_for_rf, collapse = "+"))),
                            data = fold_train, ntree = 150, importance = FALSE, na.action = na.omit)
    preds <- predict(rf_fold, newdata = fold_val)
    obs   <- fold_val$LUE
    valid_idx <- complete.cases(obs, preds)
    cv_results_list[[sy]] <- data.frame(
      Fold = sy,
      R2   = cor(obs[valid_idx], preds[valid_idx])^2,
      RMSE = Metrics::rmse(obs[valid_idx], preds[valid_idx])
    )
  }
  
  # B. Final Regional Model
  final_regional_rf <- randomForest(as.formula(paste("LUE ~", paste(predictor_names_for_rf, collapse = "+"))),
                                    data = train_pool, ntree = 200, importance = TRUE, na.action = na.omit)
  
  test_set$LUE_pred <- predict(final_regional_rf, newdata = test_set)
  test_set$GPP_pred <- test_set$LUE_pred * test_set$PAR_site * test_set$fAPAR
  
  # C. Metrics Calculation
  calc_metrics <- function(obs, pred) {
    obs <- as.numeric(obs)
    pred <- as.numeric(pred)
    idx <- complete.cases(obs, pred)
    c(cor(obs[idx], pred[idx])^2,
      Metrics::mae(obs[idx], pred[idx]),
      Metrics::rmse(obs[idx], pred[idx]),
      mean(pred[idx] - obs[idx]),
      hydroGOF::NSE(pred[idx], obs[idx]))
  }
  
  m_lue <- calc_metrics(test_set$LUE, test_set$LUE_pred)
  m_gpp <- calc_metrics(test_set$GPP_site, test_set$GPP_pred)
  
  # D. Plots
  print(plot_pred_vs_obs(test_set$LUE, test_set$LUE_pred, paste("LUE:", title_suffix), m_lue, "#85C1E9"))
  print(plot_pred_vs_obs(test_set$GPP_site, test_set$GPP_pred, paste("GPP:", title_suffix), m_gpp, "#C39BD3"))
  
  # E. Importance
  imp_df <- as.data.frame(randomForest::importance(final_regional_rf)) %>%
    tibble::rownames_to_column("Variable") %>% arrange(desc(`%IncMSE`))
  
  return(list(lue_metrics = m_lue, gpp_metrics = m_gpp, importance = imp_df))
}

# -------------------------------------------------------------------
# 4. Execution
# -------------------------------------------------------------------
# Scenario A: NE -> Central
# SCENARIO A: Training on North East (NE), Testing on Central
# ---------------------------------------------------------
# Purpose: Can a model 'learned' in the NE predict Central AR?
# TRAIN: ne_sites
# TEST : central_sites
results_NE_to_Central <- run_spatial_transfer(rf_data, ne_sites, central_sites, "NE to Central AR")

# SCENARIO B: Training on Central, Testing on North East (NE)
# ---------------------------------------------------------
# Purpose: Can a model 'learned' in Central predict NE Arkansas?
# TRAIN: central_sites
# TEST : ne_sites
# Scenario B: Central -> NE
results_Central_to_NE <- run_spatial_transfer(rf_data, central_sites, ne_sites, "Central to NE AR")
# -------------------------------------------------------------------
# 5. Summary Tables
# -------------------------------------------------------------------
# Processed & validated 14 site-years of US-HRA/US-HRC flux data for 
#official AmeriFlux/ LBNL publication (National GHG Inventory standard).
spatial_comparison <- data.frame(
  Metric = c("R2", "MAE", "RMSE", "Bias", "NSE"),
  NE_to_Central_LUE = round(results_NE_to_Central$lue_metrics, 3),
  Central_to_NE_LUE = round(results_Central_to_NE$lue_metrics, 3),
  NE_to_Central_GPP = round(results_NE_to_Central$gpp_metrics, 3),
  Central_to_NE_GPP = round(results_Central_to_NE$gpp_metrics, 3)
)

print(spatial_comparison)
#NE Arkansas on validation set and predict on Central Arkansas
#----------------------------------------------
# =============================================================================
# FINAL DATA / VARIABLE CHECK
# =============================================================================

cat("\n============================================================\n")
cat("FINAL DATA AND VARIABLE CHECK\n")
cat("============================================================\n")

# -------------------------------------------------------------------
# 1. ORIGINAL DATASET
# -------------------------------------------------------------------

cat("\n--- ORIGINAL joined_df ---\n")
cat("Rows:", nrow(joined_df), "\n")
cat("Columns:", ncol(joined_df), "\n")
cat("Dimensions:", paste(dim(joined_df), collapse = " x "), "\n")

# -------------------------------------------------------------------
# 2. MAIN RF DATASET
# -------------------------------------------------------------------
cat("\n--- FINAL rf_data ---\n")
cat("Rows:", nrow(rf_data), "\n")
cat("Columns:", ncol(rf_data), "\n")
cat("Dimensions:", paste(dim(rf_data), collapse = " x "), "\n")

cat("\nColumn names in final rf_data:\n")
print(colnames(rf_data))

# Check important prediction variables
required_rf_variables <- c(
  "siteyear",
  "siteyeardate",
  "GPP_site",
  "PAR_site",
  "fAPAR",
  "LUE",
  "LUE_predicted",
  "GPP_predicted"
)

cat("\n--- Required RF variables ---\n")
rf_variable_check <- data.frame(
  Variable = required_rf_variables,
  Present = required_rf_variables %in% colnames(rf_data)
)
print(rf_variable_check, row.names = FALSE)

# -------------------------------------------------------------------
# 3. SITE-YEAR INFORMATION
# -------------------------------------------------------------------

cat("\n--- Site-year information ---\n")
cat("Number of unique site-years:", length(unique(rf_data$siteyear)), "\n")

cat("\nSite-years:\n")
print(sort(unique(rf_data$siteyear)))

cat("\nRows per site-year:\n")
print(table(rf_data$siteyear))

# -------------------------------------------------------------------
# 4. PREDICTION COVERAGE
# -------------------------------------------------------------------

cat("\n--- Prediction coverage ---\n")

if ("LUE_predicted" %in% names(rf_data)) {
  cat(
    "LUE_predicted non-NA:",
    sum(!is.na(rf_data$LUE_predicted)),
    "of", nrow(rf_data), "\n"
  )
}

if ("GPP_predicted" %in% names(rf_data)) {
  cat(
    "GPP_predicted non-NA:",
    sum(!is.na(rf_data$GPP_predicted)),
    "of", nrow(rf_data), "\n"
  )
}

# -------------------------------------------------------------------
# 5. TRAIN / VALIDATION / TEST SITE-YEAR COUNTS
# -------------------------------------------------------------------

cat("\n--- CV / Test site-year structure ---\n")

cat("CV pool site-years:",
    length(cv_pool_siteyears), "\n")

cat("Fixed test site-years:",
    length(fixed_test_siteyears), "\n")

cat("Total CV + test site-years:",
    length(unique(c(cv_pool_siteyears, fixed_test_siteyears))), "\n")

cat("\nCV pool:\n")
print(cv_pool_siteyears)

cat("\nFixed test set:\n")
print(fixed_test_siteyears)

# -------------------------------------------------------------------
# 6. CROSS-VALIDATION RESULTS
# -------------------------------------------------------------------

cat("\n--- Cross-validation results ---\n")

cat("Number of CV folds:", nrow(cv_results), "\n")
cat("CV result columns:", ncol(cv_results), "\n")

cat("\nCV results dimensions:",
    paste(dim(cv_results), collapse = " x "), "\n")

# Check validation-site-year frequency
if ("Val_SiteYears" %in% names(cv_results)) {
  siteyear_list <- strsplit(cv_results$Val_SiteYears, ",\\s*")
  validation_siteyear_counts <- sort(
    table(unlist(siteyear_list)),
    decreasing = TRUE
  )
  
  cat("\nValidation site-year frequencies:\n")
  print(validation_siteyear_counts)
}

# -------------------------------------------------------------------
# 7. VARIABLE IMPORTANCE
# -------------------------------------------------------------------

cat("\n--- Variable importance ---\n")

if (exists("mean_importance") &&
    !is.null(mean_importance) &&
    nrow(mean_importance) > 0) {
  
  cat("Rows:", nrow(mean_importance), "\n")
  cat("Columns:", ncol(mean_importance), "\n")
  cat("Dimensions:",
      paste(dim(mean_importance), collapse = " x "), "\n")
  
  cat("\nVariables ranked by Mean %IncMSE:\n")
  print(mean_importance)
  
} else {
  cat("mean_importance is empty or does not exist.\n")
}

# -------------------------------------------------------------------
# 8. SPATIAL TRANSFER RESULTS
# -------------------------------------------------------------------

cat("\n--- Spatial transfer results ---\n")

if (exists("spatial_comparison")) {
  
  cat("Rows:", nrow(spatial_comparison), "\n")
  cat("Columns:", ncol(spatial_comparison), "\n")
  cat("Dimensions:",
      paste(dim(spatial_comparison), collapse = " x "), "\n")
  
  cat("\nSpatial comparison table:\n")
  print(spatial_comparison, row.names = FALSE)
  
} else {
  cat("spatial_comparison does not exist.\n")
}

# -------------------------------------------------------------------
# 9. FINAL MODEL OBJECTS
# -------------------------------------------------------------------

cat("\n--- Final model objects ---\n")

cat("final_rf_model exists:",
    exists("final_rf_model"), "\n")

if (exists("final_rf_model") && !is.null(final_rf_model)) {
  cat("Final RF model type:",
      class(final_rf_model)[1], "\n")
  
  cat("Number of trees:",
      final_rf_model$ntree, "\n")
  
  cat("Number of RF predictors:",
      length(final_rf_model$forest$xlevels), "\n")
}

# -------------------------------------------------------------------
# 10. FINAL SUMMARY
# -------------------------------------------------------------------

cat("\n============================================================\n")
cat("FINAL SUMMARY\n")
cat("============================================================\n")

cat("joined_df: ",
    nrow(joined_df), " rows x ",
    ncol(joined_df), " columns\n", sep = "")

cat("rf_data: ",
    nrow(rf_data), " rows x ",
    ncol(rf_data), " columns\n", sep = "")

cat("CV folds: ",
    nrow(cv_results), "\n", sep = "")

if (exists("mean_importance") &&
    !is.null(mean_importance)) {
  cat("mean_importance: ",
      nrow(mean_importance), " rows x ",
      ncol(mean_importance), " columns\n", sep = "")
}

if (exists("spatial_comparison")) {
  cat("spatial_comparison: ",
      nrow(spatial_comparison), " rows x ",
      ncol(spatial_comparison), " columns\n", sep = "")
}

cat("\n============================================================\n")
cat("CHECK COMPLETE\n")
cat("============================================================\n")





