# =====================================================================
# export_rf_for_gee_full_10var.R
# Exports the 10-feature R-trained LUE random forest for Google Earth Engine
# =====================================================================

suppressPackageStartupMessages({
  library(randomForest)
  if (!requireNamespace("jsonlite", quietly = TRUE))
    stop("Package 'jsonlite' is required. Run: install.packages('jsonlite')")
})

out_dir <- "PaperFigure/GEE_export"
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
written <- character(0)
wcsv <- function(x, name) {
  utils::write.csv(x, file.path(out_dir, name), row.names = FALSE, na = "", fileEncoding = "UTF-8")
  written <<- c(written, name)
}
fail <- function(...) stop("\n[export_rf_for_gee_full] ", ..., call. = FALSE)

# 1. Map workspace objects to export requirements
FEATURES  <- final_features
tr_all    <- rf_data %>% dplyr::filter(siteyear %in% cv_pool_siteyears)
test_all  <- rf_data %>% dplyr::filter(siteyear %in% fixed_test_siteyears)

# Ensure final model has keep.forest = TRUE for GEE node extraction
if (!exists("final_rf_model") || !inherits(final_rf_model, "randomForest")) {
  cat("Refitting final_rf_model with keep.forest = TRUE...\n")
  set.seed(777)
  final_train_set <- subset(rf_data, siteyear %in% cv_pool_siteyears)
  pred_names <- setdiff(names(final_train_set), c(cols_to_remove_for_model, "LUE"))
  t_in <- final_train_set %>% dplyr::select(all_of(pred_names))
  t_in$LUE <- final_train_set$LUE
  final_rf_model <- randomForest(LUE ~ ., data = t_in, ntree = 100, keep.forest = TRUE, importance = TRUE)
}
rf <- final_rf_model

EXPECTED_FEATURES <- FEATURES
EXPECTED_TEST     <- fixed_test_siteyears

if (is.null(rf$forest)) fail("rf$forest is NULL. Refit with keep.forest = TRUE.")
if (!identical(as.character(FEATURES), EXPECTED_FEATURES)) fail("Feature mismatch.")

# 2. Extract Parity & Tidy Trees
# 2. Extract Parity & Tidy Trees
Xtr <- as.matrix(tr_all[, FEATURES])
Xte <- as.matrix(test_all[, FEATURES])
pred_train <- as.numeric(predict(rf, Xtr))
pred_test  <- as.numeric(predict(rf, Xte))
oob_pred   <- as.numeric(rf$predicted)

parity <- rbind(
  data.frame(set = "dev", siteyear = tr_all$siteyear, date = as.character(tr_all$siteyeardate), tr_all[, FEATURES, drop=FALSE], LUE_obs = tr_all$LUE, LUE_pred_R = pred_train, LUE_pred_R_OOB = oob_pred, stringsAsFactors = FALSE),
  data.frame(set = "test", siteyear = test_all$siteyear, date = as.character(test_all$siteyeardate), test_all[, FEATURES, drop=FALSE], LUE_obs = test_all$LUE, LUE_pred_R = pred_test, LUE_pred_R_OOB = NA_real_, stringsAsFactors = FALSE)
)
wcsv(parity, "rf_parity_table.csv")
wcsv(parity, "rf_parity_table.csv")

# Tidy tree structures for GEE
ntree <- rf$ntree
tree_list <- vector("list", ntree)
for (k in seq_len(ntree)) {
  lab <- as.data.frame(getTree(rf, k = k, labelVar = TRUE), stringsAsFactors = FALSE, check.names = FALSE)
  idx <- as.data.frame(getTree(rf, k = k, labelVar = FALSE), check.names = FALSE)
  lab$`split var` <- as.character(lab$`split var`)
  tree_list[[k]] <- data.frame(
    tree = k, node = seq_len(nrow(lab)), lab,
    left = lab$`left daughter`, right = lab$`right daughter`,
    split_var = lab$`split var`, split_var_idx = idx$`split var`,
    split_point = lab$`split point`, status = lab$status,
    is_terminal = lab$status == -1, prediction_value = lab$prediction,
    check.names = FALSE, stringsAsFactors = FALSE, row.names = NULL
  )
}
trees <- do.call(rbind, tree_list)
wcsv(trees, "rf_trees_tidy.csv")

# 3. Model Configuration JSON & RDS
cfg <- list(
  model_name = "LUE_RF_10var", target = "LUE", type = rf$type,
  predictors_in_order = FEATURES, ntree = rf$ntree, mtry = rf$mtry,
  n_train = nrow(tr_all), n_test = nrow(test_all),
  exported_at = format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z")
)
writeLines(jsonlite::toJSON(cfg, auto_unbox = TRUE, pretty = TRUE, digits = NA),
           file.path(out_dir, "rf_model_configuration.json"))
saveRDS(rf, file.path(out_dir, "rf_LUE_final.rds"))

cat("\n==== GEE EXPORT COMPLETE ====\nFiles written to:", normalizePath(out_dir, winslash = "/"), "\n")
