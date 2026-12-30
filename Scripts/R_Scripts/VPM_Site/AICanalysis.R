# ============================================================
# SCRIPT 2: Model complexity comparison
# RF sizes 5, 8, 11, ..., 29 (step 3), top-k chosen inside each fold
# from the full RFE candidate pool.
# 286-fold leave-three-site-seasons-out CV (10 train / 3 validation)
# Independent test: 3 held-out site-seasons (used once)
# ============================================================
library(dplyr)
library(purrr)
library(tidyr)
library(tibble)
library(randomForest)
library(foreach)
library(doSNOW)
library(ggplot2)
library(patchwork)
# caret and MASS are not loaded (they mask dplyr functions).

out_dir <- "C:/Users/rbmahbub/Documents/RProjects/GapfillingOtherRiceSites/Figure/PaperFigure"
res_dir <- file.path(out_dir, "Model_complexity_results_5to29")
dir.create(res_dir, showWarnings = FALSE, recursive = TRUE)

ntree_rank        <- 200
ntree_fit         <- 200
top_n_show        <- 20
use_pretty_labels <- TRUE
rf_sizes          <- seq(5, 29, by = 3)      # 5, 8, 11, 14, 17, 20, 23, 26, 29
drop_features     <- character(0)            # e.g. c("dayl", "cumulative_dayl")

# VPM constants
Tmin <- 0; Tmax <- 48; Topt <- 30.02

t_start <- Sys.time()
n_steps <- 10
step <- function(i, msg) {
  cat(sprintf("\n[%d/%d] %s | %.1f min elapsed\n", i, n_steps, msg,
              as.numeric(difftime(Sys.time(), t_start, units = "mins"))))
  utils::flush.console()
}

# ------------------------------------------------------------
step(1, "Candidate pool (full RFE candidate list present in rf_data)")
# ------------------------------------------------------------
if (!exists("features_to_combine")) {
  stop("features_to_combine not found: run the setup block of Script 1 first.")
}
pool <- unique(setdiff(features_to_combine,
                       c("siteyear", "PAR_site", "GPP_site", "fAPAR", drop_features)))
pool <- pool[pool %in% names(rf_data)]
is_num <- vapply(rf_data[pool],
                 function(x) is.numeric(x) || inherits(x, "formattable"), logical(1))
rf_predictors <- pool[is_num]

# the baseline models need these columns too
need_cols <- c("LUE", "GPP_site", "PAR_site", "fAPAR", "IAVI", "siteyear",
               "LSWI", "Tair_site", "VPD_site", "rH_site")
stopifnot(all(need_cols %in% names(rf_data)))
cat("Candidate predictors available in rf_data:", length(rf_predictors), "\n")
stopifnot(max(rf_sizes) <= length(rf_predictors))
top_n <- min(top_n_show, length(rf_predictors))

# ------------------------------------------------------------
step(2, "Site-seasons")
# ------------------------------------------------------------
cv_sites   <- unique(c(original_train_siteyears, original_val_siteyears))
test_sites <- unique(original_test_siteyears)
stopifnot(length(cv_sites) == 13, length(test_sites) == 3,
          length(intersect(cv_sites, test_sites)) == 0)

# ------------------------------------------------------------
step(3, "Analysis data")
# ------------------------------------------------------------
d <- rf_data %>%
  dplyr::mutate(dplyr::across(dplyr::where(~ inherits(.x, "formattable")), as.vector)) %>%
  dplyr::filter(is.finite(LUE), is.finite(GPP_site), is.finite(PAR_site), is.finite(fAPAR),
                is.finite(IAVI), is.finite(LSWI), is.finite(Tair_site), !is.na(siteyear)) %>%
  dplyr::filter(dplyr::if_all(dplyr::all_of(rf_predictors), ~ is.finite(.x))) %>%
  dplyr::group_by(siteyear) %>%
  dplyr::mutate(LSWImax = max(LSWI)) %>%
  dplyr::ungroup() %>%
  dplyr::mutate(
    VI_PAR   = IAVI * PAR_site,
    APAR     = fAPAR * PAR_site,
    Ts       = ifelse(Tair_site < Tmin | Tair_site > Tmax, 0,
                      ((Tair_site - Tmin) * (Tair_site - Tmax)) /
                        (((Tair_site - Tmin) * (Tair_site - Tmax)) - (Tair_site - Topt)^2)),
    Ws       = (1 + LSWI) / (1 + LSWImax),
    VPM_unit = Ts * Ws * APAR
  ) %>%
  as.data.frame()

# drop zero-variance predictors
keep <- vapply(d[rf_predictors], function(x) length(unique(x)) > 1, logical(1))
rf_predictors <- rf_predictors[keep]
cat("Rows retained:", nrow(d), "| predictors kept:", length(rf_predictors), "\n")
stopifnot(max(rf_sizes) <= length(rf_predictors))

missing_sites <- setdiff(c(cv_sites, test_sites), unique(d$siteyear))
if (length(missing_sites) > 0) stop("No usable rows for: ", paste(missing_sites, collapse = ", "))
print(table(d$siteyear[d$siteyear %in% c(cv_sites, test_sites)]))

# ------------------------------------------------------------
step(4, "Models, ranking and metrics")
# ------------------------------------------------------------
get_importance <- function(train, seed = 1) {      # %IncMSE, sorted, training data only
  set.seed(seed)
  rf_rank <- randomForest::randomForest(
    x = train[, rf_predictors, drop = FALSE], y = train$LUE,
    ntree = ntree_rank, importance = TRUE)
  sort(randomForest::importance(rf_rank, type = 1)[, 1], decreasing = TRUE)
}

model_info <- tibble::tibble(
  model    = c("Const. LUE", "VPM (LUEmax fitted)", "Eq. 12 (VI x PAR)", "Eq. 12 + VPD,T,RH",
               paste0("RF ", rf_sizes)),
  n_inputs = c(2, 4, 2, 5, rf_sizes),
  family   = c("Const.~LUE", "GPP[VPM]", "GPP[VI]", "GPP[VI]", rep("GPP[LUERF]", length(rf_sizes))),
  label    = c("Const.~LUE~(2)", "GPP[VPM]~(4)", "GPP[VI]~(2)", "GPP[VI]~'+ VPD, T, RH'~(5)",
               paste0("GPP[LUERF]~(", rf_sizes, ")"))
)
models  <- model_info$model
rf_full <- "RF 11"        # RF model used in the paired comparison with Eq. 12

fam_lev    <- c("Const.~LUE", "GPP[VPM]", "GPP[VI]", "GPP[LUERF]")
fam_cols   <- c("Const.~LUE" = "grey50", "GPP[VPM]" = "#9986A5",
                "GPP[VI]" = "#F21A00", "GPP[LUERF]" = "#3B9AB2")
fam_labels <- expression(Const.~LUE, GPP[VPM], GPP[VI], GPP[LUERF])

fit_predict <- function(m, train, test, rk) {
  switch(
    m,
    "Const. LUE" = {
      as.numeric(stats::coef(stats::lm(GPP_site ~ 0 + APAR, data = train))) * test$APAR
    },
    "VPM (LUEmax fitted)" = {
      as.numeric(stats::coef(stats::lm(GPP_site ~ 0 + VPM_unit, data = train))) * test$VPM_unit
    },
    "Eq. 12 (VI x PAR)" = {
      stats::predict(stats::lm(GPP_site ~ VI_PAR, data = train), newdata = test)
    },
    "Eq. 12 + VPD,T,RH" = {
      stats::predict(stats::lm(GPP_site ~ VI_PAR + VPD_site + Tair_site + rH_site, data = train),
                     newdata = test)
    },
    {
      k    <- as.integer(sub("RF ", "", m))
      vars <- rk[seq_len(k)]
      set.seed(1)
      rf <- randomForest::randomForest(x = train[, vars, drop = FALSE], y = train$LUE,
                                       ntree = ntree_fit)
      as.numeric(stats::predict(rf, newdata = test[, vars, drop = FALSE])) *
        test$PAR_site * test$fAPAR
    }
  )
}

metric_tbl <- function(obs, pred) {
  obs <- as.numeric(obs); pred <- as.numeric(pred)
  ok <- is.finite(obs) & is.finite(pred)
  obs <- obs[ok]; pred <- pred[ok]
  tibble::tibble(
    MAE  = mean(abs(obs - pred)),
    RMSE = sqrt(mean((obs - pred)^2)),
    Bias = mean(pred - obs),
    NSE  = 1 - sum((obs - pred)^2) / sum((obs - mean(obs))^2)
  )
}

# ------------------------------------------------------------
step(5, "286-fold CV (13 choose 3), parallel, progress bar below")
# ------------------------------------------------------------
validation_combinations <- utils::combn(cv_sites, 3, simplify = FALSE)
n_folds <- length(validation_combinations)
stopifnot(n_folds == 286)

num_cores <- max(parallel::detectCores() - 1, 1)
cl <- parallel::makeCluster(num_cores)
doSNOW::registerDoSNOW(cl)
cat("Using", num_cores, "cores |", n_folds, "folds (10 train / 3 validation each)\n")

t0 <- Sys.time()
progress_fn <- function(n) {
  frac <- n / n_folds
  bar  <- paste0(strrep("=", round(frac * 30)), strrep(" ", 30 - round(frac * 30)))
  el   <- as.numeric(difftime(Sys.time(), t0, units = "mins"))
  cat(sprintf("\r[%s] %3d%% | %d/%d | elapsed %.1f min | ETA %.1f min   ",
              bar, round(100 * frac), n, n_folds, el, el / n * (n_folds - n)))
  utils::flush.console()
}

fold_out <- foreach::foreach(
  fold = seq_len(n_folds),
  .packages = c("randomForest", "tibble"),
  .inorder = TRUE,
  .options.snow = list(progress = progress_fn)
) %dopar% {
  val_sites <- validation_combinations[[fold]]
  tr <- d[d$siteyear %in% setdiff(cv_sites, val_sites), ]
  te <- d[d$siteyear %in% val_sites, ]
  if (nrow(tr) < 10 || nrow(te) == 0) return(NULL)
  
  imp <- get_importance(tr, seed = 1000 + fold)     # ranking from this fold's training data only
  rk  <- names(imp)
  
  res <- do.call(rbind, lapply(models, function(m) {
    pred <- fit_predict(m, tr, te, rk)
    cbind(data.frame(fold = fold, model = m, stringsAsFactors = FALSE),
          as.data.frame(metric_tbl(te$GPP_site, pred)))
  }))
  list(res = res, imp = imp)
}
cat("\n")
parallel::stopCluster(cl)
foreach::registerDoSEQ()
cat("Run time:", round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1), "min\n")

fold_out    <- Filter(Negate(is.null), fold_out)
cv_by_fold  <- dplyr::bind_rows(lapply(fold_out, `[[`, "res"))
imp_by_fold <- dplyr::bind_rows(lapply(fold_out, function(z) {
  data.frame(fold = z$res$fold[1], feature = names(z$imp),
             IncMSE = as.numeric(z$imp), stringsAsFactors = FALSE)
})) %>%
  dplyr::group_by(fold) %>%
  dplyr::mutate(rank = dplyr::row_number(dplyr::desc(IncMSE))) %>%
  dplyr::ungroup()

utils::write.csv(cv_by_fold,  file.path(res_dir, "cv_each_fold.csv"), row.names = FALSE)
utils::write.csv(imp_by_fold, file.path(res_dir, "feature_importance_each_fold.csv"), row.names = FALSE)

# ------------------------------------------------------------
step(6, "CV summary and 1-SE rule")
# ------------------------------------------------------------
summ <- cv_by_fold %>%
  dplyr::group_by(model) %>%
  dplyr::summarise(
    MAE_mean = mean(MAE, na.rm = TRUE),
    MAE_sd   = stats::sd(MAE, na.rm = TRUE),
    N_folds  = sum(is.finite(MAE)),
    MAE_se   = MAE_sd / sqrt(N_folds),
    RMSE     = mean(RMSE, na.rm = TRUE),
    NSE      = mean(NSE, na.rm = TRUE),
    .groups  = "drop"
  ) %>%
  dplyr::left_join(model_info, by = "model") %>%
  dplyr::arrange(match(model, models))

best_idx   <- which.min(summ$MAE_mean)
min_mae    <- summ$MAE_mean[best_idx]
min_mae_se <- summ$MAE_se[best_idx]
thr_cv     <- min_mae + min_mae_se
summ <- summ %>% dplyr::mutate(within_1SE = MAE_mean <= thr_cv)
print(summ, n = Inf)
utils::write.csv(summ, file.path(res_dir, "cv_summary.csv"), row.names = FALSE)

paired <- cv_by_fold %>%
  dplyr::filter(model %in% c("Eq. 12 (VI x PAR)", rf_full)) %>%
  dplyr::select(fold, model, MAE) %>%
  tidyr::pivot_wider(names_from = model, values_from = MAE) %>%
  dplyr::mutate(delta = .data[["Eq. 12 (VI x PAR)"]] - .data[[rf_full]])
print(c(mean_dMAE = mean(paired$delta, na.rm = TRUE),
        frac_RF_better = mean(paired$delta > 0, na.rm = TRUE),
        n_folds = sum(is.finite(paired$delta))))

# ------------------------------------------------------------
step(7, "Independent test (one fit on the 13, one prediction of the 3)")
# ------------------------------------------------------------
tr_all  <- d[d$siteyear %in% cv_sites, ]
te_all  <- d[d$siteyear %in% test_sites, ]
imp_all <- get_importance(tr_all, seed = 1)
rk_all  <- names(imp_all)
print(utils::head(rk_all, 30))

test_tbl <- purrr::map_dfr(seq_along(models), function(i) {
  cat(sprintf("\r  independent test: model %d/%d (%s)          ", i, length(models), models[i]))
  utils::flush.console()
  dplyr::bind_cols(
    tibble::tibble(model = models[i]),
    metric_tbl(te_all$GPP_site, fit_predict(models[i], tr_all, te_all, rk_all))
  )
}) %>%
  dplyr::left_join(model_info, by = "model") %>%
  dplyr::arrange(match(model, models))
cat("\n")
print(test_tbl, n = Inf)
utils::write.csv(test_tbl, file.path(res_dir, "independent_test.csv"), row.names = FALSE)

# ------------------------------------------------------------
step(8, "1-SE model selection")
# ------------------------------------------------------------
eligible_models <- summ %>% dplyr::filter(MAE_mean <= thr_cv) %>% dplyr::arrange(n_inputs, MAE_mean)
simplest_1se    <- eligible_models %>% dplyr::slice(1)

rf_summ <- summ %>% dplyr::filter(family == "GPP[LUERF]")
rf_best <- rf_summ %>% dplyr::slice_min(MAE_mean, n = 1, with_ties = FALSE)
rf_thr  <- rf_best$MAE_mean + rf_best$MAE_se
rf_simplest <- rf_summ %>% dplyr::filter(MAE_mean <= rf_thr) %>%
  dplyr::arrange(n_inputs) %>% dplyr::slice(1)
k_sel       <- rf_simplest$n_inputs
rf_features <- rk_all[seq_len(k_sel)]

# ------------------------------------------------------------
step(9, "Figures: CV, test, combined, importance")
# ------------------------------------------------------------
lev    <- rev(model_info$label)
cv_lab <- "3-site-season-out CV"

fig_cv <- summ %>%
  dplyr::mutate(label = factor(label, levels = lev), family = factor(family, levels = fam_lev)) %>%
  ggplot2::ggplot(ggplot2::aes(x = MAE_mean, y = label, color = family)) +
  ggplot2::geom_vline(xintercept = thr_cv, linetype = "dashed", color = "#EBCC2A") +
  ggplot2::geom_pointrange(ggplot2::aes(xmin = MAE_mean - MAE_se, xmax = MAE_mean + MAE_se),
                           size = 0.6, linewidth = 0.7) +
  ggplot2::scale_y_discrete(labels = function(x) parse(text = x)) +
  ggplot2::scale_color_manual(values = fam_cols, labels = fam_labels, name = NULL) +
  ggplot2::labs(x = expression("Leave-three-site-seasons-out MAE (g C m"^{-2}~"day"^{-1}*")"), y = NULL) +
  ggplot2::theme_minimal(base_size = 12) +
  ggplot2::theme(legend.position = "bottom", panel.grid.minor = ggplot2::element_blank())

fig_test <- test_tbl %>%
  dplyr::mutate(label = factor(label, levels = lev), family = factor(family, levels = fam_lev)) %>%
  ggplot2::ggplot(ggplot2::aes(x = MAE, y = label, color = family)) +
  ggplot2::geom_point(shape = 17, size = 3.2) +
  ggplot2::scale_y_discrete(labels = function(x) parse(text = x)) +
  ggplot2::scale_color_manual(values = fam_cols, labels = fam_labels, name = NULL) +
  ggplot2::labs(x = expression("Independent test MAE (g C m"^{-2}~"day"^{-1}*")"), y = NULL) +
  ggplot2::theme_minimal(base_size = 12) +
  ggplot2::theme(legend.position = "bottom", panel.grid.minor = ggplot2::element_blank())

plot_data <- dplyr::bind_rows(
  summ %>% dplyr::transmute(model, family, label, MAE = MAE_mean, MAE_se, evaluation = cv_lab),
  test_tbl %>% dplyr::transmute(model, family, label, MAE, MAE_se = NA_real_,
                                evaluation = "Independent test")
) %>%
  dplyr::mutate(label = factor(label, levels = lev), family = factor(family, levels = fam_lev),
                evaluation = factor(evaluation, levels = c(cv_lab, "Independent test")),
                y = as.numeric(label) + ifelse(evaluation == cv_lab, 0.17, -0.17))

fig_combined <- ggplot2::ggplot(plot_data, ggplot2::aes(x = MAE, y = y, color = family, shape = evaluation)) +
  ggplot2::geom_vline(ggplot2::aes(xintercept = thr_cv, linetype = "1-SE threshold"),
                      color = "#EBCC2A", linewidth = 0.8) +
  ggplot2::geom_linerange(ggplot2::aes(xmin = MAE - MAE_se, xmax = MAE + MAE_se),
                          linewidth = 0.7, na.rm = TRUE) +
  ggplot2::geom_point(size = 3.2) +
  ggplot2::scale_y_continuous(breaks = seq_along(lev), labels = parse(text = lev)) +
  ggplot2::scale_shape_manual(values = stats::setNames(c(16, 17), c(cv_lab, "Independent test")), name = NULL) +
  ggplot2::scale_color_manual(values = fam_cols, labels = fam_labels, name = NULL) +
  ggplot2::scale_linetype_manual(values = c("1-SE threshold" = "dashed"), name = NULL) +
  ggplot2::labs(x = expression("MAE (g C m"^{-2}~"day"^{-1}*")"), y = NULL) +
  ggplot2::theme_minimal(base_size = 12) +
  ggplot2::theme(legend.position = "bottom", legend.box = "vertical",
                 panel.grid.minor = ggplot2::element_blank()) +
  ggplot2::guides(linetype = ggplot2::guide_legend(
    override.aes = list(color = "#EBCC2A", linewidth = 0.8)))

print(fig_cv); print(fig_test); print(fig_combined)
ggplot2::ggsave(file.path(res_dir, "Fig_CV_MAE.png"),               fig_cv,       width = 8, height = 8,  dpi = 300)
ggplot2::ggsave(file.path(res_dir, "Fig_Independent_Test_MAE.png"), fig_test,     width = 8, height = 8,  dpi = 300)
ggplot2::ggsave(file.path(res_dir, "Fig_CV_and_Test_MAE.png"),      fig_combined, width = 8, height = 9,  dpi = 300)

# ---- importance across the 286 runs ----
importance_summary <- imp_by_fold %>%
  dplyr::group_by(feature) %>%
  dplyr::summarise(
    mean_IncMSE = mean(IncMSE),
    sd_IncMSE   = stats::sd(IncMSE),
    cv_pct      = 100 * sd_IncMSE / mean_IncMSE,
    mean_rank   = mean(rank),
    sd_rank     = stats::sd(rank),
    median_rank = stats::median(rank),
    pct_top_sel = round(100 * mean(rank <= k_sel), 1),
    n_folds     = dplyr::n(),
    .groups = "drop"
  ) %>%
  dplyr::arrange(dplyr::desc(mean_IncMSE)) %>%
  dplyr::mutate(order = dplyr::row_number())
top20 <- importance_summary %>% dplyr::slice_head(n = top_n)
utils::write.csv(importance_summary, file.path(res_dir, "feature_importance_mean_sd.csv"), row.names = FALSE)
utils::write.csv(top20,              file.path(res_dir, "top20_features.csv"),            row.names = FALSE)

label_map <- c(rH_site = "RH[site]", VPD_site = "VPD[site]", Tair_site = "T[air]", Et = "E[t]",
               cumulative_dayl = "Daylcum", cumulative_gdd = "GDD[cum]", dayl = "Daylength",
               swir1 = "SWIR[1]", swir2 = "SWIR[2]", MLSWI26 = "MLSWI[26]", AWEInsh = "AWEI[nsh]")
pretty_labels <- function(x) {
  if (!use_pretty_labels) return(x)
  lab <- ifelse(is.na(label_map[x]), x, label_map[x])
  parse(text = paste0("bold(", lab, ")"))
}

imp_plot <- top20 %>%
  dplyr::mutate(feature = factor(feature, levels = rev(feature)), in_sel = order <= k_sel)
fig_imp <- ggplot2::ggplot(imp_plot, ggplot2::aes(x = mean_IncMSE, y = feature, fill = in_sel)) +
  ggplot2::geom_col(width = 0.7) +
  ggplot2::geom_errorbar(ggplot2::aes(xmin = mean_IncMSE - sd_IncMSE, xmax = mean_IncMSE + sd_IncMSE),
                         orientation = "y", width = 0.3) +
  ggplot2::scale_fill_manual(values = c(`TRUE` = "#3B9AB2", `FALSE` = "grey75"), guide = "none") +
  ggplot2::scale_y_discrete(labels = pretty_labels) +
  ggplot2::labs(x = "%IncMSE (mean ± SD)", y = NULL) +
  ggplot2::theme_minimal(base_size = 12) +
  ggplot2::theme(panel.grid.major.y = ggplot2::element_blank())

rank_plot_data <- imp_by_fold %>%
  dplyr::filter(feature %in% top20$feature) %>%
  dplyr::mutate(in_sel = feature %in% top20$feature[seq_len(min(k_sel, top_n))],
                feature = factor(feature, levels = rev(top20$feature)))
fig_rank <- ggplot2::ggplot(rank_plot_data, ggplot2::aes(x = rank, y = feature, fill = in_sel)) +
  ggplot2::geom_boxplot(outlier.size = 0.5, width = 0.7) +
  ggplot2::scale_fill_manual(values = c(`TRUE` = "#3B9AB2", `FALSE` = "grey75"), guide = "none") +
  ggplot2::labs(x = "Rank (286 folds)", y = NULL) +
  ggplot2::theme_minimal(base_size = 12) +
  ggplot2::theme(panel.grid.major.y = ggplot2::element_blank(),
                 axis.text.y = ggplot2::element_blank(), axis.ticks.y = ggplot2::element_blank())

fig_top20 <- fig_imp + fig_rank + patchwork::plot_layout(widths = c(1.2, 1))
print(fig_top20)
ggplot2::ggsave(file.path(res_dir, "Top20_importance_and_rank.png"), fig_top20,
                width = 11, height = 7.5, dpi = 300)

# ------------------------------------------------------------
step(10, "Final printout")
# ------------------------------------------------------------
cat("\n========================================\n")
cat("1-SE MODEL SELECTION (", n_folds, " folds, 10 train / 3 validation)\n", sep = "")
cat("========================================\n")
cat("Best (minimum CV MAE) model:", summ$model[best_idx], "\n")
cat("Minimum CV MAE             :", round(min_mae, 4), "\n")
cat("SE of that model           :", round(min_mae_se, 4), "\n")
cat("1-SE threshold             :", round(thr_cv, 4), "\n")
cat("\nModels within 1 SE of the best (simplest first):\n")
print(eligible_models %>% dplyr::select(model, n_inputs, MAE_mean, MAE_se), n = Inf)
cat("\nSimplest model within 1 SE (all models):\n")
print(simplest_1se %>% dplyr::select(model, n_inputs, MAE_mean, MAE_se))
cat("\nAmong RF models only:\n")
cat("  best RF:", rf_best$model, "| MAE", round(rf_best$MAE_mean, 4),
    "| 1-SE threshold", round(rf_thr, 4), "\n")
cat("  simplest RF within 1 SE:", rf_simplest$model, "(", k_sel, "predictors )\n")
cat("  its predictors (ranked on the 13 development site-seasons):\n")
print(rf_features)
cat("\nIndependent test MAE of that model:",
    round(test_tbl$MAE[test_tbl$model == rf_simplest$model], 3), "\n")
cat("\nIMPORTANCE of the top", top_n, "candidates across", n_folds, "runs (mean ± SD, rank):\n")
print(top20 %>% dplyr::select(order, feature, mean_IncMSE, sd_IncMSE, cv_pct,
                              mean_rank, sd_rank, median_rank, pct_top_sel), n = Inf)
cat("\nOutputs saved to:", res_dir, "\n")