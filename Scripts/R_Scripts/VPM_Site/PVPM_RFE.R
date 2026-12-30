# ============================================================
# GPP error vs number of variables (LUE-RF converted to GPP)
# 286-fold leave-three-site-seasons-out CV on the 13 development site-seasons
# Ranking + RF fitted on LUE (training fold only); error evaluated on GPP
# The 3 test site-seasons are never used.
# MAE figure is saved directly in PaperFigure.
# ============================================================
library(dplyr)
library(tidyr)
library(tibble)
library(randomForest)
library(foreach)
library(doSNOW)
library(ggplot2)
library(patchwork)
# caret and MASS are NOT loaded (they mask dplyr functions).

out_dir <- "C:/Users/rbmahbub/Documents/RProjects/GapfillingOtherRiceSites/Figure/PaperFigure"
res_dir <- file.path(out_dir, "GPP_vs_features_results")
dir.create(res_dir, showWarnings = FALSE, recursive = TRUE)

chosen_k          <- 19          # previous RFE choice (black dashed line)
ntree_fit         <- 100
ntree_rank        <- 200
metric_plot       <- "MAE"       # "MAE" or "RMSE": used for the curve and the 1-SE rule
drop_features     <- character(0)  # e.g. c("dayl", "cumulative_dayl", "DAP")
top_n_show        <- 20
use_pretty_labels <- TRUE

t_start <- Sys.time()
n_steps <- 9
step <- function(i, msg) {
  cat(sprintf("\n[%d/%d] %s | %.1f min elapsed\n", i, n_steps, msg,
              as.numeric(difftime(Sys.time(), t_start, units = "mins"))))
  utils::flush.console()
}

# ============================================================
step(1, "Derived variables and site-seasons")
# ============================================================
calculate_gdd <- function(tmax, tmin, tbase) {
  tmax_adj <- ifelse(tmax > 30, 30, tmax)
  tmin_adj <- ifelse(tmin < 10, 10, tmin)
  gdd <- (tmax_adj + tmin_adj) / 2 - tbase
  ifelse(gdd < 0, 0, gdd)
}
calculate_fapar_beer <- function(LAI, K = 0.5) 1 - exp(-K * LAI)

joined_df <- joined_df %>%
  dplyr::mutate(
    gdd             = calculate_gdd(tmax, tmin, 10),
    cumulative_gdd  = ave(gdd,  siteyear, FUN = function(x) cumsum(ifelse(is.na(x), 0, x))),
    cumulative_dayl = ave(dayl, siteyear, FUN = function(x) cumsum(ifelse(is.na(x), 0, x))),
    fAPAR = calculate_fapar_beer(Lai),
    APAR  = fAPAR * PAR_site,
    LUE   = GPP_site / APAR,
    LUE   = ifelse(is.finite(LUE), LUE, NA),
    Et    = Ec + Ei + Es
  )

features_to_combine <- c(
  "PAR_site", "GPP_site", "fAPAR", "VPD_site", "Tair_site", "rH_site",
  "dayl", "cumulative_gdd", "DOP", "DAP", "nir",
  "MBWI", "MLSWI26", "TVI", "GDVI", "NDWI", "IAVI", "kNDVI",
  "NDVI", "VARI", "TSAVI", "RNDVI", "IPVI", "PI", "EVI", "ATSAVI", "LSWI",
  "ARVI", "AVI", "AWEInsh", "AWEIsh", "BCC",
  "BI", "BITM", "BIXS", "BNDVI", "BWDRVI", "BaI",
  "CIG", "CVI", "DBSI", "DSI", "DSWI1", "DSWI2",
  "DSWI3", "DSWI4", "DSWI5", "DVI", "EMBI", "ENDVI",
  "EVI2", "EVIv", "ExG", "ExGR", "ExR",
  "FCVI", "GARI", "GBNDVI", "GCC", "GEMI",
  "GLI", "GNDVI", "GOSAVI", "GRNDVI", "GRVI", "GSAVI",
  "GVMI", "IKAW", "MBI",
  "MCARI1", "MCARI2", "MGRVI", "MLSWI27",
  "MNDVI", "MNDWI", "MNLI", "MRBVI", "MSAVI", "MSI",
  "MSR", "MTVI1", "MTVI2", "MuWIR",
  "NDII", "Et",
  "NDMI", "NDPI", "NDPonI", "NDSoI", "NDTI",
  "NDVIMNDWI", "NDWIns", "NDYI", "NGRDI", "NIRv",
  "NLI", "NMDI", "NRFIg", "NRFIr", "NSDS", "NSDSI1",
  "NSDSI2", "NSDSI3", "NWI", "NormG", "NormNIR", "NormR",
  "OCVI", "OSAVI", "OSI", "RCC", "RDVI",
  "RGBVI", "RGRI", "RI", "RI4XS", "SARVI",
  "SAVI", "SAVI2", "SEVI", "SI", "SLAVI", "SR",
  "SR2", "SWM", "TDVI", "TGI",
  "TriVI", "VIG", "WDRVI", "WDVI",
  "WI1", "WI2", "WI2015", "WRI", "bNIRv",
  "kIPVI", "kRVI", "property_size",
  "sNIRvLSWI", "sNIRvNDPI", "sNIRvNDVILSWIP", "sNIRvNDVILSWIS", "sNIRvSWIR",
  "swir1", "swir2", "siteyear"
)

train_siteyears   <- c("USBDA2016","USBDC2016","USOF22017","USHRC2016",
                       "USOF62018","USOF52018","USHRC2015","USHRA2015",
                       "USBDC2015","USOF32017")
val_siteyears     <- c("USOF12017","USHRA2016","USHRA2017")
test_siteyears    <- c("USHRC2017","USBDA2015","USOF42018")   # NEVER used here
cv_pool_siteyears <- c(train_siteyears, val_siteyears)         # 13 site-seasons
stopifnot(length(unique(cv_pool_siteyears)) == 13,
          !any(test_siteyears %in% cv_pool_siteyears),
          all(cv_pool_siteyears %in% joined_df$siteyear))

joined_df <- joined_df[is.finite(joined_df$LUE), ]
joined_df <- joined_df[!is.na(joined_df$LUE), ]#where the LUE value is NA, keeping NAs in other columns
nrow(joined_df)

# ============================================================
step(2, "Candidate predictors")
# ============================================================
all_candidates <- unique(setdiff(
  features_to_combine,
  c("siteyear", "PAR_site", "GPP_site", "fAPAR", drop_features)
))
predictor_names <- intersect(all_candidates, names(joined_df))
predictor_names <- predictor_names[vapply(joined_df[predictor_names], is.numeric, logical(1))]
predictor_names <- predictor_names[vapply(
  joined_df[predictor_names],
  function(x) length(unique(x[is.finite(x)])) > 1, logical(1))]
max_features <- length(predictor_names)
cat("Usable candidate predictors:", max_features, "\n")

# ============================================================
step(3, "Complete-case data: the 13 development site-seasons only")
# ============================================================
cv_sites <- unique(cv_pool_siteyears)

cc_df <- joined_df %>%
  dplyr::filter(siteyear %in% cv_sites) %>%
  dplyr::select(siteyear, LUE, GPP_site, PAR_site, fAPAR,
                dplyr::all_of(predictor_names)) %>%
  dplyr::filter(is.finite(LUE), is.finite(GPP_site),
                is.finite(PAR_site), is.finite(fAPAR)) %>%
  dplyr::filter(dplyr::if_all(dplyr::all_of(predictor_names), is.finite)) %>%
  as.data.frame()

cat("Rows used:", nrow(cc_df), "| site-seasons:", dplyr::n_distinct(cc_df$siteyear), "\n")
stopifnot(dplyr::n_distinct(cc_df$siteyear) == 13,
          !any(cc_df$siteyear %in% test_siteyears))

validation_combinations <- utils::combn(cv_sites, 3, simplify = FALSE)   # C(13,3) = 286
n_folds <- length(validation_combinations)
cat("Folds:", n_folds, "\n")

k_grid <- sort(unique(c(1:30, seq(35, max_features, by = 5), max_features)))
k_grid <- k_grid[k_grid <= max_features]
cat("Feature counts tested per fold:", length(k_grid), "\n")

# ============================================================
step(4, "286-fold CV (parallel, progress bar below)")
# ============================================================
num_cores <- max(parallel::detectCores() - 1, 1)
cl <- parallel::makeCluster(num_cores)
doSNOW::registerDoSNOW(cl)
cat("Using", num_cores, "cores\n")

t0 <- Sys.time()
progress_fn <- function(n) {
  frac    <- n / n_folds
  filled  <- round(frac * 30)
  bar     <- paste0(strrep("=", filled), strrep(" ", 30 - filled))
  elapsed <- as.numeric(difftime(Sys.time(), t0, units = "mins"))
  eta     <- elapsed / n * (n_folds - n)
  cat(sprintf("\r[%s] %3d%% | %d/%d folds | elapsed %.1f min | ETA %.1f min   ",
              bar, round(100 * frac), n, n_folds, elapsed, eta))
  utils::flush.console()
}

fold_out <- foreach::foreach(
  fold = seq_len(n_folds),
  .packages = c("randomForest"),
  .inorder = TRUE,
  .options.snow = list(progress = progress_fn)
) %dopar% {
  val_sites <- validation_combinations[[fold]]
  tr <- cc_df[!(cc_df$siteyear %in% val_sites), ]
  te <- cc_df[cc_df$siteyear %in% val_sites, ]
  x_tr <- as.matrix(tr[, predictor_names, drop = FALSE])
  x_te <- as.matrix(te[, predictor_names, drop = FALSE])
  
  # rank on LUE, training fold only
  set.seed(1000 + fold)
  rk_model <- randomForest::randomForest(x = x_tr, y = tr$LUE,
                                         ntree = ntree_rank, importance = TRUE)
  imp    <- randomForest::importance(rk_model, type = 1)[, 1]   # %IncMSE, named
  ranked <- names(sort(imp, decreasing = TRUE))
  
  conv <- te$PAR_site * te$fAPAR                                # LUE -> GPP
  out  <- vector("list", length(k_grid))
  for (i in seq_along(k_grid)) {
    k    <- k_grid[i]
    vars <- ranked[seq_len(k)]
    set.seed(2000 + fold * 1000 + k)
    fit  <- randomForest::randomForest(x = x_tr[, vars, drop = FALSE], y = tr$LUE,
                                       ntree = ntree_fit)
    lue_pred <- predict(fit, x_te[, vars, drop = FALSE])
    gpp_pred <- lue_pred * conv
    out[[i]] <- data.frame(
      Fold = fold, N_features = k,
      RMSE_GPP = sqrt(mean((te$GPP_site - gpp_pred)^2)),
      MAE_GPP  = mean(abs(te$GPP_site - gpp_pred)),
      Bias_GPP = mean(gpp_pred - te$GPP_site),
      RMSE_LUE = sqrt(mean((te$LUE - lue_pred)^2)),
      MAE_LUE  = mean(abs(te$LUE - lue_pred))
    )
  }
  list(res = do.call(rbind, out), ranked = ranked, imp = imp)
}
cat("\n")
parallel::stopCluster(cl)
foreach::registerDoSEQ()
cat("Run time:", round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1), "min\n")

fold_results <- do.call(rbind, lapply(fold_out, `[[`, "res"))
rank_by_fold <- do.call(rbind, lapply(seq_along(fold_out), function(f) {
  data.frame(Fold = f, rank = seq_along(fold_out[[f]]$ranked),
             feature = fold_out[[f]]$ranked, stringsAsFactors = FALSE)
}))
imp_by_fold <- do.call(rbind, lapply(seq_along(fold_out), function(f) {
  data.frame(Fold = f, feature = names(fold_out[[f]]$imp),
             IncMSE = as.numeric(fold_out[[f]]$imp), stringsAsFactors = FALSE)
}))

# ============================================================
step(5, "Summary and plateau detection")
# ============================================================
fold_results$metric <- fold_results[[paste0(metric_plot, "_GPP")]]

gpp_summary <- fold_results %>%
  dplyr::group_by(N_features) %>%
  dplyr::summarise(
    Mean_metric   = mean(metric),
    SE_metric     = stats::sd(metric) / sqrt(dplyr::n()),
    Mean_RMSE     = mean(RMSE_GPP),
    Mean_MAE      = mean(MAE_GPP),
    Mean_Bias     = mean(Bias_GPP),
    Mean_RMSE_LUE = mean(RMSE_LUE),
    Mean_MAE_LUE  = mean(MAE_LUE),
    .groups = "drop"
  ) %>%
  dplyr::arrange(N_features)

best_row <- gpp_summary %>% dplyr::slice_min(Mean_metric, n = 1, with_ties = FALSE)
thr_1se  <- best_row$Mean_metric + best_row$SE_metric
thr_1pct <- best_row$Mean_metric * 1.01
k_1se    <- min(gpp_summary$N_features[gpp_summary$Mean_metric <= thr_1se])
k_1pct   <- min(gpp_summary$N_features[gpp_summary$Mean_metric <= thr_1pct])
optimal_k <- k_1se

# Same rule with the 13 site-seasons as replicates (paired difference vs the best k).
# The 286 folds overlap heavily, so the SE above is too small.
site_k <- fold_results %>%
  dplyr::mutate(sites = validation_combinations[Fold]) %>%
  tidyr::unnest_longer(sites) %>%
  dplyr::group_by(sites, N_features) %>%
  dplyr::summarise(m_site = mean(metric), .groups = "drop")
best_k_site <- site_k %>%
  dplyr::group_by(N_features) %>% dplyr::summarise(m = mean(m_site), .groups = "drop") %>%
  dplyr::slice_min(m, n = 1, with_ties = FALSE) %>% dplyr::pull(N_features)
d_k <- site_k %>%
  dplyr::left_join(site_k %>% dplyr::filter(N_features == best_k_site) %>%
                     dplyr::select(sites, best = m_site), by = "sites") %>%
  dplyr::mutate(diff = m_site - best) %>%
  dplyr::group_by(N_features) %>%
  dplyr::summarise(mean_diff = mean(diff), se_diff = stats::sd(diff) / sqrt(dplyr::n()),
                   .groups = "drop")
k_paired <- min(d_k$N_features[d_k$mean_diff <= d_k$se_diff])

cat("\nGPP", metric_plot, "- minimum:", round(best_row$Mean_metric, 4), "at k =", best_row$N_features, "\n")
cat("Plateau start, 1-SE rule (286 folds)       :", k_1se, "\n")
cat("Plateau start, within 1%                   :", k_1pct, "\n")
cat("Plateau start, paired SE over 13 site-seasons:", k_paired, " (best k =", best_k_site, ")\n")
at_k <- gpp_summary %>% dplyr::filter(N_features == chosen_k)
if (nrow(at_k) == 1) {
  cat(metric_plot, "at k =", chosen_k, ":", round(at_k$Mean_metric, 4), "(",
      round(100 * (at_k$Mean_metric / best_row$Mean_metric - 1), 2), "% above the best )\n")
}

# ============================================================
step(6, "Error-vs-k figures (MAE saved directly in PaperFigure)")
# ============================================================
y_lab <- if (metric_plot == "MAE") {
  expression("GPP MAE (g C m"^{-2} ~ "day"^{-1} * ")")
} else {
  expression("GPP RMSE (g C m"^{-2} ~ "day"^{-1} * ")")
}
p <- ggplot2::ggplot(gpp_summary, ggplot2::aes(x = N_features, y = Mean_metric)) +
  ggplot2::geom_ribbon(ggplot2::aes(ymin = Mean_metric - SE_metric,
                                    ymax = Mean_metric + SE_metric), alpha = 0.2) +
  ggplot2::geom_hline(yintercept = thr_1se, linetype = "dotted", colour = "grey40") +
  ggplot2::geom_line() + ggplot2::geom_point() +
  ggplot2::geom_vline(xintercept = chosen_k, linetype = "dashed", linewidth = 0.8) +
  ggplot2::geom_vline(xintercept = optimal_k, linetype = "dashed",
                      colour = "#F21A00", linewidth = 0.8) +
  ggplot2::annotate("text", x = max(optimal_k, chosen_k) + 3,
                    y = max(gpp_summary$Mean_metric),
                    label = paste0("Plateau starts at ", optimal_k, " variables"),
                    hjust = 0, vjust = 1, colour = "#F21A00", size = 4.5) +
  ggplot2::scale_x_continuous(breaks = seq(0, max_features, by = 20),
                              limits = c(0, max_features + 2)) +
  ggplot2::labs(x = "Number of Variables", y = y_lab) +
  ggplot2::theme_classic(base_size = 14)
print(p)

# saved in PaperFigure itself, and a copy in the results subfolder
ggplot2::ggsave(file.path(out_dir, paste0("GPP_", metric_plot, "_vs_features.png")),
                p, width = 7, height = 5, dpi = 600)
ggplot2::ggsave(file.path(res_dir, paste0("GPP_", metric_plot, "_vs_features.png")),
                p, width = 7, height = 5, dpi = 600)

# LUE error curve with MAE (g C mol-1 photon), also saved in PaperFigure
lue_mae_summary <- fold_results %>%
  dplyr::group_by(N_features) %>%
  dplyr::summarise(Mean_MAE = mean(MAE_LUE),
                   SE_MAE   = stats::sd(MAE_LUE) / sqrt(dplyr::n()), .groups = "drop") %>%
  dplyr::arrange(N_features)
lue_best  <- lue_mae_summary %>% dplyr::slice_min(Mean_MAE, n = 1, with_ties = FALSE)
lue_thr   <- lue_best$Mean_MAE + lue_best$SE_MAE
lue_opt_k <- min(lue_mae_summary$N_features[lue_mae_summary$Mean_MAE <= lue_thr])

p_lue <- ggplot2::ggplot(lue_mae_summary, ggplot2::aes(x = N_features, y = Mean_MAE)) +
  ggplot2::geom_ribbon(ggplot2::aes(ymin = Mean_MAE - SE_MAE, ymax = Mean_MAE + SE_MAE),
                       alpha = 0.2) +
  ggplot2::geom_hline(yintercept = lue_thr, linetype = "dotted", colour = "grey40") +
  ggplot2::geom_line() + ggplot2::geom_point() +
  ggplot2::geom_vline(xintercept = chosen_k, linetype = "dashed", linewidth = 0.8) +
  ggplot2::geom_vline(xintercept = lue_opt_k, linetype = "dashed",
                      colour = "#F21A00", linewidth = 0.8) +
  ggplot2::annotate("text", x = max(lue_opt_k, chosen_k) + 3,
                    y = max(lue_mae_summary$Mean_MAE),
                    label = paste0("Plateau starts at ", lue_opt_k, " variables"),
                    hjust = 0, vjust = 1, colour = "#F21A00", size = 4.5) +
  ggplot2::scale_x_continuous(breaks = seq(0, max_features, by = 20),
                              limits = c(0, max_features + 2)) +
  ggplot2::labs(x = "Number of Variables",
                y = expression("LUE MAE (g C mol"^{-1} ~ "photon)")) +
  ggplot2::theme_classic(base_size = 14)
print(p_lue)
ggplot2::ggsave(file.path(out_dir, "LUE_MAE_vs_features.png"),
                p_lue, width = 7, height = 5, dpi = 600)

# ============================================================
step(7, "Feature importance across the 286 runs (top 20)")
# ============================================================
importance_summary <- imp_by_fold %>%
  dplyr::left_join(rank_by_fold, by = c("Fold", "feature")) %>%
  dplyr::group_by(feature) %>%
  dplyr::summarise(
    mean_IncMSE    = mean(IncMSE),
    sd_IncMSE      = stats::sd(IncMSE),
    cv_pct         = 100 * sd_IncMSE / mean_IncMSE,
    mean_rank      = mean(rank),
    sd_rank        = stats::sd(rank),
    median_rank    = stats::median(rank),
    q25_rank       = stats::quantile(rank, 0.25),
    q75_rank       = stats::quantile(rank, 0.75),
    pct_top_opt    = round(100 * mean(rank <= optimal_k), 1),
    pct_top_chosen = round(100 * mean(rank <= chosen_k), 1),
    n_folds        = dplyr::n(),
    .groups = "drop"
  ) %>%
  dplyr::arrange(dplyr::desc(mean_IncMSE)) %>%
  dplyr::mutate(order = dplyr::row_number())

top20 <- importance_summary %>% dplyr::slice_head(n = top_n_show)

# reference: one forest on all 13 development site-seasons (no SD)
set.seed(999)
rk_full <- randomForest::randomForest(x = as.matrix(cc_df[, predictor_names, drop = FALSE]),
                                      y = cc_df$LUE, ntree = 500, importance = TRUE)
imp_full <- sort(randomForest::importance(rk_full, type = 1)[, 1], decreasing = TRUE)
ranking_full <- tibble::tibble(rank_full = seq_along(imp_full), feature = names(imp_full),
                               IncMSE_full = as.numeric(imp_full))

# optimal features = top optimal_k by MEAN importance across the folds
optimal_features <- importance_summary %>%
  dplyr::slice_head(n = optimal_k) %>%
  dplyr::left_join(ranking_full, by = "feature")

label_map <- c(rH_site = "RH[site]", VPD_site = "VPD[site]", Tair_site = "T[air]", Et = "E[t]",
               dayl = "Daylength", cumulative_dayl = "Daylcum", cumulative_gdd = "GDD[cum]",
               swir1 = "SWIR[1]", swir2 = "SWIR[2]", MLSWI26 = "MLSWI[26]",
               MLSWI27 = "MLSWI[27]", AWEInsh = "AWEI[nsh]", AWEIsh = "AWEI[sh]")
pretty_labels <- function(x) {
  if (!use_pretty_labels) return(x)
  lab <- ifelse(is.na(label_map[x]), x, label_map[x])
  parse(text = paste0("bold(", lab, ")"))
}

imp_plot <- top20 %>%
  dplyr::mutate(feature = factor(feature, levels = rev(feature)), in_opt = order <= optimal_k)
fig_imp <- ggplot2::ggplot(imp_plot, ggplot2::aes(x = mean_IncMSE, y = feature, fill = in_opt)) +
  ggplot2::geom_col(width = 0.7) +
  ggplot2::geom_errorbar(ggplot2::aes(xmin = mean_IncMSE - sd_IncMSE,
                                      xmax = mean_IncMSE + sd_IncMSE),
                         orientation = "y", width = 0.3) +
  ggplot2::scale_fill_manual(values = c(`TRUE` = "#3B9AB2", `FALSE` = "grey75"), guide = "none") +
  ggplot2::scale_y_discrete(labels = pretty_labels) +
  ggplot2::labs(x = "%IncMSE (mean ± SD)", y = NULL) +
  ggplot2::theme_minimal(base_size = 13) +
  ggplot2::theme(panel.grid.major.y = ggplot2::element_blank())

rank_plot_data <- rank_by_fold %>%
  dplyr::filter(feature %in% top20$feature) %>%
  dplyr::mutate(in_opt = feature %in% optimal_features$feature,
                feature = factor(feature, levels = rev(top20$feature)))
fig_rank <- ggplot2::ggplot(rank_plot_data, ggplot2::aes(x = rank, y = feature, fill = in_opt)) +
  ggplot2::geom_boxplot(outlier.size = 0.5, width = 0.7) +
  ggplot2::scale_fill_manual(values = c(`TRUE` = "#3B9AB2", `FALSE` = "grey75"), guide = "none") +
  ggplot2::labs(x = "Rank (286 folds)", y = NULL) +
  ggplot2::theme_minimal(base_size = 13) +
  ggplot2::theme(panel.grid.major.y = ggplot2::element_blank(),
                 axis.text.y = ggplot2::element_blank(),
                 axis.ticks.y = ggplot2::element_blank())

fig_top20 <- fig_imp + fig_rank + patchwork::plot_layout(widths = c(1.2, 1))
print(fig_top20)
ggplot2::ggsave(file.path(res_dir, "Top20_importance_and_rank.png"),
                fig_top20, width = 11, height = 8, dpi = 300)

# ============================================================
step(8, "Saving results")
# ============================================================
saveRDS(list(settings = list(metric = metric_plot, ntree_rank = ntree_rank, ntree_fit = ntree_fit,
                             n_folds = n_folds, k_grid = k_grid, dropped = drop_features,
                             train = train_siteyears, val = val_siteyears,
                             test_not_used = test_siteyears),
             predictor_names = predictor_names, fold_results = fold_results,
             gpp_summary = gpp_summary, lue_mae_summary = lue_mae_summary,
             best = best_row, k_1se = k_1se, k_1pct = k_1pct,
             k_paired = k_paired, optimal_k = optimal_k, lue_opt_k = lue_opt_k,
             rank_by_fold = rank_by_fold, imp_by_fold = imp_by_fold,
             importance_summary = importance_summary, ranking_full = ranking_full,
             optimal_features = optimal_features),
        file.path(res_dir, "gpp_vs_features_results.rds"))
utils::write.csv(fold_results,        file.path(res_dir, "gpp_each_fold.csv"),               row.names = FALSE)
utils::write.csv(gpp_summary,         file.path(res_dir, "gpp_summary_by_k.csv"),            row.names = FALSE)
utils::write.csv(lue_mae_summary,     file.path(res_dir, "lue_mae_summary_by_k.csv"),        row.names = FALSE)
utils::write.csv(rank_by_fold,        file.path(res_dir, "feature_rank_each_fold.csv"),      row.names = FALSE)
utils::write.csv(imp_by_fold,         file.path(res_dir, "feature_importance_each_fold.csv"), row.names = FALSE)
utils::write.csv(importance_summary,  file.path(res_dir, "feature_importance_mean_sd.csv"),  row.names = FALSE)
utils::write.csv(top20,               file.path(res_dir, "top20_features.csv"),              row.names = FALSE)
utils::write.csv(optimal_features,    file.path(res_dir, "optimal_features_plateau.csv"),    row.names = FALSE)
writeLines(optimal_features$feature, file.path(res_dir, "optimal_features_plateau.txt"))

# ============================================================
step(9, "Final printout")
# ============================================================
cat("\n==================================================\n")
cat("OPTIMAL NUMBER OF FEATURES for GPP (1-SE plateau):", optimal_k, "\n")
cat("(paired site-season rule gives:", k_paired, ")\n")
cat("(LUE MAE plateau starts at:", lue_opt_k, ")\n")
cat("==================================================\n")
cat("\nTOP", top_n_show, "FEATURES across", n_folds, "runs (13 site-seasons, test excluded)\n")
print(top20 %>%
        dplyr::select(order, feature, mean_IncMSE, sd_IncMSE, cv_pct, mean_rank, sd_rank,
                      median_rank, pct_top_opt, pct_top_chosen), n = Inf)
cat("\nOptimal feature list (by mean importance):\n")
print(optimal_features$feature)
cat("\nFigures saved to:", out_dir, "\n")
cat("Other results saved to:", res_dir, "\n")