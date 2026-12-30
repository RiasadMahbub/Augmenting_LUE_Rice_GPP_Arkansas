# -------------------------------------------------------
# 1. Libraries
# -------------------------------------------------------
library(dplyr)
library(randomForest)
library(foreach)
library(doParallel)
library(ggplot2)

# -------------------------------------------------------
# 2. Parallel backend
# -------------------------------------------------------
num_cores <- max(parallel::detectCores() - 1, 1)
cl <- parallel::makeCluster(num_cores)
doParallel::registerDoParallel(cl)
cat("Parallel processing enabled using", num_cores, "cores.\n")

# -------------------------------------------------------
# 3. Candidate predictors (numeric, varying only)
# -------------------------------------------------------
predictor_names <- setdiff(
  names(rf_data),
  c(cols_to_remove_for_model, "LUE", "LUE_predicted", "GPP_predicted")
)

predictor_names <- predictor_names[
  vapply(rf_data[predictor_names], is.numeric, logical(1))
]

predictor_names <- predictor_names[
  vapply(rf_data[predictor_names], function(x) {
    length(unique(x[is.finite(x)])) > 1
  }, logical(1))
]

predictor_names <- unique(predictor_names)

# Test feature counts 1 to 141
max_features <- min(141, length(predictor_names))
cat("Number of unique candidate predictors:", length(predictor_names), "\n")
cat("Feature counts to test: 1 to", max_features, "\n")

# -------------------------------------------------------
# 4. Validation folds: ALL 3-site-year combinations
#    13 site-years -> C(13,3) = 286 folds
# -------------------------------------------------------
set.seed(54)
validation_combinations <- combn(
  unique(cv_pool_siteyears), 3, simplify = FALSE
)

n_folds <- length(validation_combinations)
cat("Number of three-site-year validation folds:", n_folds, "\n")

if (n_folds != 286) {
  warning("Expected 286 folds (C(13,3)) but got ", n_folds,
          ". Check that cv_pool_siteyears has 13 site-years.")
}

# -------------------------------------------------------
# 5. Run all 286 folds in parallel
#    MAE (and RMSE) for every k = 1..max_features
# -------------------------------------------------------
fold_results <- foreach(
  fold = seq_along(validation_combinations),
  .packages = c("dplyr", "randomForest"),
  .export = c(
    "rf_data", "cv_pool_siteyears", "predictor_names",
    "validation_combinations", "max_features"
  ),
  .inorder = TRUE
) %dopar% {
  
  val_sites   <- validation_combinations[[fold]]
  train_sites <- setdiff(cv_pool_siteyears, val_sites)
  
  train_df <- rf_data %>%
    dplyr::filter(siteyear %in% train_sites) %>%
    dplyr::filter(is.finite(LUE))
  
  val_df <- rf_data %>%
    dplyr::filter(siteyear %in% val_sites) %>%
    dplyr::filter(is.finite(LUE))
  
  if (nrow(train_df) < 10 || nrow(val_df) == 0) return(NULL)
  
  # Non-finite predictor values -> NA
  x_train <- as.data.frame(train_df[, predictor_names, drop = FALSE])
  x_val   <- as.data.frame(val_df[, predictor_names, drop = FALSE])
  
  for (nm in predictor_names) {
    x_train[[nm]][!is.finite(x_train[[nm]])] <- NA_real_
    x_val[[nm]][!is.finite(x_val[[nm]])]     <- NA_real_
  }
  
  # Median imputation using TRAINING-fold medians only (no leakage)
  train_medians <- vapply(x_train, function(x) {
    if (all(is.na(x))) 0 else median(x, na.rm = TRUE)
  }, numeric(1))
  
  for (nm in predictor_names) {
    x_train[[nm]][is.na(x_train[[nm]])] <- train_medians[[nm]]
    x_val[[nm]][is.na(x_val[[nm]])]     <- train_medians[[nm]]
  }
  
  # Rank features on the training fold only
  rank_df <- data.frame(LUE = train_df$LUE, x_train, check.names = FALSE)
  
  set.seed(1000 + fold)
  rank_model <- randomForest::randomForest(
    LUE ~ ., data = rank_df, ntree = 200, importance = TRUE
  )
  
  imp <- randomForest::importance(rank_model, type = 1)
  ranked_features <- rownames(imp)[order(imp[, 1], decreasing = TRUE)]
  
  # Fit one model per feature count
  fold_result <- vector("list", max_features)
  
  for (k in seq_len(max_features)) {
    
    features_k <- ranked_features[seq_len(k)]
    
    model_df <- data.frame(
      LUE = train_df$LUE,
      x_train[, features_k, drop = FALSE],
      check.names = FALSE
    )
    validation_df <- data.frame(
      x_val[, features_k, drop = FALSE],
      check.names = FALSE
    )
    
    set.seed(2000 + fold * 1000 + k)
    fit <- randomForest::randomForest(
      LUE ~ ., data = model_df, ntree = 200
    )
    
    predictions <- predict(fit, newdata = validation_df)
    
    fold_result[[k]] <- data.frame(
      Fold            = fold,
      N_features      = k,
      Validation_MAE  = mean(abs(val_df$LUE - predictions)),
      Validation_RMSE = sqrt(mean((val_df$LUE - predictions)^2))
    )
  }
  
  dplyr::bind_rows(fold_result)
}

parallel::stopCluster(cl)
foreach::registerDoSEQ()

# -------------------------------------------------------
# 6. Combine + summarize across the 286 folds
# -------------------------------------------------------
mae_by_features <- dplyr::bind_rows(fold_results)

mae_summary <- mae_by_features %>%
  dplyr::group_by(N_features) %>%
  dplyr::summarise(
    Mean_MAE  = mean(Validation_MAE, na.rm = TRUE),
    SD_MAE    = sd(Validation_MAE, na.rm = TRUE),
    N_folds   = sum(is.finite(Validation_MAE)),
    SE_MAE    = SD_MAE / sqrt(N_folds),
    Mean_RMSE = mean(Validation_RMSE, na.rm = TRUE),
    .groups   = "drop"
  )

# -------------------------------------------------------
# 7. 1-SE rule -> optimal parsimonious feature count
# -------------------------------------------------------
best <- mae_summary %>%
  dplyr::slice_min(Mean_MAE, n = 1)

threshold_1se <- best$Mean_MAE[1] + best$SE_MAE[1]

optimal <- mae_summary %>%
  dplyr::filter(Mean_MAE <= threshold_1se) %>%
  dplyr::slice_min(N_features, n = 1)

optimal_k <- optimal$N_features[1]

cat("\nMinimum MAE at", best$N_features[1],
    "features (Mean MAE =", round(best$Mean_MAE[1], 4), ")\n")
cat("1-SE threshold MAE =", round(threshold_1se, 4), "\n")
cat("Optimal parsimonious feature count (1-SE rule):", optimal_k, "\n")

# -------------------------------------------------------
# 8. Name the optimal features
#    (ranked once on ALL training site-years)
# -------------------------------------------------------
full_train_df <- rf_data %>%
  dplyr::filter(siteyear %in% cv_pool_siteyears) %>%
  dplyr::filter(is.finite(LUE))

x_full <- as.data.frame(full_train_df[, predictor_names, drop = FALSE])
for (nm in predictor_names) {
  x_full[[nm]][!is.finite(x_full[[nm]])] <- NA_real_
}
full_medians <- vapply(x_full, function(x) {
  if (all(is.na(x))) 0 else median(x, na.rm = TRUE)
}, numeric(1))
for (nm in predictor_names) {
  x_full[[nm]][is.na(x_full[[nm]])] <- full_medians[[nm]]
}

rank_df_full <- data.frame(
  LUE = full_train_df$LUE, x_full, check.names = FALSE
)

set.seed(999)
rank_model_full <- randomForest::randomForest(
  LUE ~ ., data = rank_df_full, ntree = 500, importance = TRUE
)

imp_full <- randomForest::importance(rank_model_full, type = 1)
ranked_full <- rownames(imp_full)[order(imp_full[, 1], decreasing = TRUE)]

optimal_features <- ranked_full[seq_len(optimal_k)]

cat("\nOptimal features (1-SE rule, in importance order):\n")
print(optimal_features)

# -------------------------------------------------------
# 9. Plot: MAE vs number of features (x = 1..141)
# -------------------------------------------------------
p <- ggplot(mae_summary, aes(x = N_features, y = Mean_MAE)) +
  geom_ribbon(
    aes(ymin = Mean_MAE - SE_MAE, ymax = Mean_MAE + SE_MAE),
    alpha = 0.2
  ) +
  geom_line() +
  geom_point(size = 1.2) +
  geom_vline(
    xintercept = optimal_k,
    linetype = "dashed", color = "#F21A00", linewidth = 0.8
  ) +
  annotate(
    "text",
    x = optimal_k, y = max(mae_summary$Mean_MAE),
    label = paste0("1-SE optimum: ", optimal_k),
    vjust = 1.3, hjust = -0.05, color = "#F21A00", size = 4
  ) +
  scale_x_continuous(
    breaks = seq(0, max_features, by = 10),
    limits = c(1, max_features)
  ) +
  labs(
    x = "Number of predictors",
    y = "Mean validation MAE for LUE",
    title = "Validation MAE versus Number of Predictors",
    subtitle = paste0(
      n_folds,
      " three-site-year validation folds; ranking recalculated per fold; ",
      "1-SE rule optimum = ", optimal_k, " features"
    )
  ) +
  theme_minimal(base_size = 14)

print(p)

# -------------------------------------------------------
# 10. Save outputs
# -------------------------------------------------------
write.csv(
  mae_by_features,
  "mae_by_feature_count_each_fold.csv",
  row.names = FALSE
)
write.csv(
  mae_summary,
  "mae_by_feature_count_summary.csv",
  row.names = FALSE
)
write.csv(
  data.frame(rank = seq_along(optimal_features),
             feature = optimal_features),
  "optimal_features_1SE.csv",
  row.names = FALSE
)

ggplot2::ggsave(
  "mae_by_feature_count_141_features.png",
  plot = p, width = 10, height = 6, dpi = 300
)

# Reference: top-10 feature counts by raw MAE
mae_summary %>%
  dplyr::arrange(Mean_MAE) %>%
  dplyr::slice_head(n = 10) %>%
  print()


# -------------------------------------------------------
# 1. Libraries
# -------------------------------------------------------
library(dplyr)
library(randomForest)
library(foreach)
library(doParallel)
library(ggplot2)

# -------------------------------------------------------
# 2. Parallel backend
# -------------------------------------------------------
num_cores <- max(parallel::detectCores() - 1, 1)
cl <- parallel::makeCluster(num_cores)
doParallel::registerDoParallel(cl)
cat("Parallel processing enabled using", num_cores, "cores.\n")

# -------------------------------------------------------
# 3. Data source + candidate predictors (FULL 141 pool)
# -------------------------------------------------------
# >>> IF your full feature set lives in rf_data instead, change joined_df -> rf_data here <<<
analysis_df <- joined_df

all_candidates <- setdiff(
  features_to_combine,
  c("PAR_site", "GPP_site", "fAPAR", "siteyear")
)

# Diagnostic: which of the 141 are missing from the data frame?
missing_candidates <- setdiff(all_candidates, names(analysis_df))
if (length(missing_candidates) > 0) {
  warning("These candidate features are NOT in analysis_df and will be skipped:\n",
          paste(missing_candidates, collapse = ", "))
}

predictor_names <- intersect(all_candidates, names(analysis_df))

# numeric only
predictor_names <- predictor_names[
  vapply(analysis_df[predictor_names], is.numeric, logical(1))
]
# remove zero-variance
predictor_names <- predictor_names[
  vapply(analysis_df[predictor_names], function(x) {
    length(unique(x[is.finite(x)])) > 1
  }, logical(1))
]
predictor_names <- unique(predictor_names)

max_features <- min(141, length(predictor_names))
cat("Number of unique candidate predictors:", length(predictor_names), "\n")
cat("Feature counts to test: 1 to", max_features, "\n")
if (max_features != 141) {
  warning("Only ", max_features, " usable predictors found (expected 141).")
}

# -------------------------------------------------------
# 4. Validation folds: ALL 3-site-year combinations
#    13 site-years -> C(13,3) = 286 folds
# -------------------------------------------------------
set.seed(54)
validation_combinations <- combn(
  unique(cv_pool_siteyears), 3, simplify = FALSE
)

n_folds <- length(validation_combinations)
cat("Number of three-site-year validation folds:", n_folds, "\n")

if (n_folds != 286) {
  warning("Expected 286 folds (C(13,3)) but got ", n_folds,
          ". Check that cv_pool_siteyears has 13 site-years.")
}

# RFE-style k grid: fine steps where the curve drops, step-2 in the flat tail
k_grid <- sort(unique(c(1:min(15, max_features),
                        seq(17, max_features, by = 2))))
cat("Testing", length(k_grid), "feature counts per fold.\n")

# -------------------------------------------------------
# 5. Run all 286 folds in parallel
#    MAE, RMSE, and Bias for every k in k_grid
# -------------------------------------------------------
fold_results <- foreach(
  fold = seq_along(validation_combinations),
  .packages = c("dplyr", "randomForest"),
  .export = c(
    "analysis_df", "cv_pool_siteyears", "predictor_names",
    "validation_combinations", "max_features", "k_grid"
  ),
  .inorder = TRUE
) %dopar% {
  
  val_sites   <- validation_combinations[[fold]]
  train_sites <- setdiff(cv_pool_siteyears, val_sites)
  
  train_df <- analysis_df %>%
    dplyr::filter(siteyear %in% train_sites) %>%
    dplyr::filter(is.finite(LUE))
  
  val_df <- analysis_df %>%
    dplyr::filter(siteyear %in% val_sites) %>%
    dplyr::filter(is.finite(LUE))
  
  if (nrow(train_df) < 10 || nrow(val_df) == 0) return(NULL)
  
  # Non-finite predictor values -> NA
  x_train <- as.data.frame(train_df[, predictor_names, drop = FALSE])
  x_val   <- as.data.frame(val_df[, predictor_names, drop = FALSE])
  
  for (nm in predictor_names) {
    x_train[[nm]][!is.finite(x_train[[nm]])] <- NA_real_
    x_val[[nm]][!is.finite(x_val[[nm]])]     <- NA_real_
  }
  
  # Median imputation using TRAINING-fold medians only (no leakage)
  train_medians <- vapply(x_train, function(x) {
    if (all(is.na(x))) 0 else median(x, na.rm = TRUE)
  }, numeric(1))
  
  for (nm in predictor_names) {
    x_train[[nm]][is.na(x_train[[nm]])] <- train_medians[[nm]]
    x_val[[nm]][is.na(x_val[[nm]])]     <- train_medians[[nm]]
  }
  
  # Rank features on the training fold only
  rank_df <- data.frame(LUE = train_df$LUE, x_train, check.names = FALSE)
  
  set.seed(1000 + fold)
  rank_model <- randomForest::randomForest(
    LUE ~ ., data = rank_df, ntree = 200, importance = TRUE
  )
  
  imp <- randomForest::importance(rank_model, type = 1)
  ranked_features <- rownames(imp)[order(imp[, 1], decreasing = TRUE)]
  
  # Fit one model per feature count in k_grid
  fold_result <- vector("list", length(k_grid))
  
  for (i in seq_along(k_grid)) {
    
    k          <- k_grid[i]
    features_k <- ranked_features[seq_len(k)]
    
    model_df <- data.frame(
      LUE = train_df$LUE,
      x_train[, features_k, drop = FALSE],
      check.names = FALSE
    )
    validation_df <- data.frame(
      x_val[, features_k, drop = FALSE],
      check.names = FALSE
    )
    
    set.seed(2000 + fold * 1000 + k)
    fit <- randomForest::randomForest(
      LUE ~ ., data = model_df, ntree = 200
    )
    
    predictions <- predict(fit, newdata = validation_df)
    
    fold_result[[i]] <- data.frame(
      Fold            = fold,
      N_features      = k,
      Validation_MAE  = mean(abs(val_df$LUE - predictions)),
      Validation_RMSE = sqrt(mean((val_df$LUE - predictions)^2)),
      Validation_Bias = mean(predictions - val_df$LUE)
    )
  }
  
  dplyr::bind_rows(fold_result)
}

parallel::stopCluster(cl)
foreach::registerDoSEQ()

# -------------------------------------------------------
# 6. Combine + summarize across the 286 folds
# -------------------------------------------------------
mae_by_features <- dplyr::bind_rows(fold_results)

mae_summary <- mae_by_features %>%
  dplyr::group_by(N_features) %>%
  dplyr::summarise(
    Mean_MAE  = mean(Validation_MAE, na.rm = TRUE),
    SD_MAE    = sd(Validation_MAE, na.rm = TRUE),
    N_folds   = sum(is.finite(Validation_MAE)),
    SE_MAE    = SD_MAE / sqrt(N_folds),
    Mean_RMSE = mean(Validation_RMSE, na.rm = TRUE),
    Mean_Bias = mean(Validation_Bias, na.rm = TRUE),
    .groups   = "drop"
  ) %>%
  dplyr::arrange(N_features)

# -------------------------------------------------------
# 7. 1-SE rule -> optimal parsimonious feature count
# -------------------------------------------------------
best <- mae_summary %>%
  dplyr::slice_min(Mean_MAE, n = 1)

threshold_1se <- best$Mean_MAE[1] + best$SE_MAE[1]

optimal <- mae_summary %>%
  dplyr::filter(Mean_MAE <= threshold_1se) %>%
  dplyr::slice_min(N_features, n = 1)

optimal_k <- optimal$N_features[1]

cat("\nMinimum MAE at", best$N_features[1],
    "features (Mean MAE =", round(best$Mean_MAE[1], 4),
    ", Bias =", round(best$Mean_Bias[1], 4), ")\n")
cat("1-SE threshold MAE =", round(threshold_1se, 4), "\n")
cat("Optimal parsimonious feature count (1-SE rule):", optimal_k, "\n")
cat("Bias at the 1-SE optimum:",
    round(optimal$Mean_Bias[1], 4), "\n")

# -------------------------------------------------------
# 8. Name the optimal features
#    (ranked once on ALL training site-years)
# -------------------------------------------------------
full_train_df <- analysis_df %>%
  dplyr::filter(siteyear %in% cv_pool_siteyears) %>%
  dplyr::filter(is.finite(LUE))

x_full <- as.data.frame(full_train_df[, predictor_names, drop = FALSE])
for (nm in predictor_names) {
  x_full[[nm]][!is.finite(x_full[[nm]])] <- NA_real_
}
full_medians <- vapply(x_full, function(x) {
  if (all(is.na(x))) 0 else median(x, na.rm = TRUE)
}, numeric(1))
for (nm in predictor_names) {
  x_full[[nm]][is.na(x_full[[nm]])] <- full_medians[[nm]]
}

rank_df_full <- data.frame(
  LUE = full_train_df$LUE, x_full, check.names = FALSE
)

set.seed(999)
rank_model_full <- randomForest::randomForest(
  LUE ~ ., data = rank_df_full, ntree = 500, importance = TRUE
)

imp_full <- randomForest::importance(rank_model_full, type = 1)
ranked_full <- rownames(imp_full)[order(imp_full[, 1], decreasing = TRUE)]

optimal_features <- ranked_full[seq_len(optimal_k)]

cat("\nOptimal features (1-SE rule, in importance order):\n")
print(optimal_features)

# -------------------------------------------------------
# 9. Plot: MAE vs number of features (x = 1..141)
# -------------------------------------------------------
p <- ggplot(mae_summary, aes(x = N_features, y = Mean_MAE)) +
  geom_ribbon(
    aes(ymin = Mean_MAE - SE_MAE, ymax = Mean_MAE + SE_MAE),
    alpha = 0.2
  ) +
  geom_line() +
  geom_point(size = 1) +
  geom_vline(
    xintercept = optimal_k,
    linetype = "dashed", color = "#F21A00", linewidth = 0.8
  ) +
  annotate(
    "text",
    x = optimal_k + 3,
    y = max(mae_summary$Mean_MAE + mae_summary$SE_MAE, na.rm = TRUE),
    label = paste0("1-SE optimum: ", optimal_k),
    hjust = 0, vjust = 1.2, color = "#F21A00", size = 4
  ) +
  scale_x_continuous(
    breaks = seq(0, 141, by = 10),
    limits = c(1, 141)
  ) +
  labs(
    x = "Number of Variables",
    y = "Mean validation MAE for LUE",
    title = "Validation MAE versus Number of Predictors",
    subtitle = paste0(
      n_folds,
      " three-site-year validation folds; ranking recalculated per fold; ",
      "1-SE rule optimum = ", optimal_k, " features"
    )
  ) +
  theme_classic(base_size = 14)

print(p)

# -------------------------------------------------------
# 10. Save outputs
# -------------------------------------------------------
write.csv(
  mae_by_features,
  "mae_by_feature_count_each_fold.csv",
  row.names = FALSE
)
write.csv(
  mae_summary,
  "mae_by_feature_count_summary.csv",
  row.names = FALSE
)
write.csv(
  data.frame(rank = seq_along(optimal_features),
             feature = optimal_features),
  "optimal_features_1SE.csv",
  row.names = FALSE
)

ggplot2::ggsave(
  "mae_by_feature_count_141_features.png",
  plot = p, width = 10, height = 6, dpi = 300
)

# Reference tables
cat("\nTop-10 feature counts by raw MAE:\n")
mae_summary %>%
  dplyr::arrange(Mean_MAE) %>%
  dplyr::slice_head(n = 10) %>%
  print()

cat("\nSmallest k within 1 SE of best (all candidates):\n")
mae_summary %>%
  dplyr::filter(Mean_MAE <= threshold_1se) %>%
  dplyr::arrange(N_features) %>%
  print()




