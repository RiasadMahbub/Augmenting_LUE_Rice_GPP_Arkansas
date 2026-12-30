# ============================================================================
# RULE OUT COMPETING EXPLANATIONS FOR LUE  (what is the main factor?)
# Same CV structure as before: 13 development site-seasons, all C(13,3) = 286
# leave-three-site-seasons-out folds; RF fitted on LUE (training fold only),
# error evaluated on GPP = LUE_pred x PAR_site x fAPAR (MAE, g C m-2 d-1).
# The 3 test site-seasons are used once, at the end (single pooled value, no SE).
#
# Needs in the session (from your main script): rf_data_full (or joined_df),
#   final_features, cv_pool_siteyears, fixed_test_siteyears
# Configurations tested
#   full         : your 8 final features
#   drop_<group> : full minus one group           -> "does removing it hurt?"
#   only_<group> : that group alone               -> "is it enough by itself?"
#   add_<group>  : full plus a competing candidate -> "does anything else help?"
#   drop1_<var>  : leave-one-feature-out
# ============================================================================
library(dplyr); library(tidyr); library(tibble); library(randomForest)
library(foreach); library(doSNOW); library(ggplot2)

out_dir <- "C:/Users/rbmahbub/Documents/RProjects/GapfillingOtherRiceSites/Figure/PaperFigure"
res_dir <- file.path(out_dir, "RuleOut_results")
dir.create(res_dir, showWarnings = FALSE, recursive = TRUE)
ntree_fit <- 200

# ---- data -------------------------------------------------------------------
base_df <- rf_data_full %>%                      # all columns preserved
  dplyr::filter(is.finite(LUE), is.finite(GPP_site), is.finite(PAR_site), is.finite(fAPAR))

# ---- feature groups (edit if you want different bins) ------------------------
groups <- list(
  crop_timing = c("DOP", "DAP"),                 # when planted / crop age
  daylength   = c("dayl"),                       # seasonal light
  atmosphere  = c("VPD_site", "Tair_site"),      # atmospheric demand + temperature
  water_index = c("MLSWI26", "swir1"),             # satellite water index / moisture
  veg_index   = c("RI4XS", "MRBVI"),             # satellite vegetation index
  et          = c("Et")                          # evapotranspiration
)
groups <- lapply(groups, intersect, final_features)
groups <- groups[lengths(groups) > 0]
stopifnot(setequal(unlist(groups), final_features))   # every final feature is in a group

# ---- competing candidates (things NOT in the final model) --------------------
add_candidates <- list(
  rH_site     = "rH_site",                       # top-ranked in the importance figure
  GDD         = "cumulative_gdd",
  best_VIs    = c("IAVI", "VARI"),               # the VIs that win in the GPP_VI model
  VPM_scalars = c("Ts", "Ws")                    # VPM stress scalars (skipped if absent)
)
add_candidates <- lapply(add_candidates, function(v) v[v %in% names(base_df)])
add_candidates <- add_candidates[lengths(add_candidates) > 0]
if (length(add_candidates) < 4) message("Skipped candidates not found in data: ",
                                        paste(setdiff(c("rH_site","GDD","best_VIs","VPM_scalars"), names(add_candidates)), collapse = ", "))

configs <- c(
  list(full = final_features),
  stats::setNames(
    lapply(groups, function(g) setdiff(final_features, g)),
    paste0("drop_", names(groups))
  ),
  stats::setNames(groups, paste0("only_", names(groups))),
  stats::setNames(
    lapply(final_features, function(f) setdiff(final_features, f)),
    paste0("drop1_", final_features)
  )
)

all_vars <- final_features
cc_df <- base_df %>%
  dplyr::filter(siteyear %in% cv_pool_siteyears) %>%
  dplyr::select(siteyear, LUE, GPP_site, PAR_site, fAPAR, dplyr::all_of(all_vars)) %>%
  dplyr::filter(dplyr::if_all(dplyr::all_of(all_vars), is.finite)) %>%
  as.data.frame()
cat("Rows:", nrow(cc_df), "| site-seasons:", dplyr::n_distinct(cc_df$siteyear), "\n")
stopifnot(dplyr::n_distinct(cc_df$siteyear) == 13)

folds   <- utils::combn(unique(cv_pool_siteyears), 3, simplify = FALSE)   # 286
n_folds <- length(folds)

# ---- 286-fold CV (parallel + progress bar) -----------------------------------
cl <- parallel::makeCluster(max(parallel::detectCores() - 1, 1)); doSNOW::registerDoSNOW(cl)
t0 <- Sys.time()
progress_fn <- function(n) {
  el <- as.numeric(difftime(Sys.time(), t0, units = "mins"))
  cat(sprintf("\r[%3d%%] %d/%d folds | elapsed %.1f min | ETA %.1f min   ",
              round(100 * n / n_folds), n, n_folds, el, el / n * (n_folds - n)))
  utils::flush.console()
}
fold_out <- foreach::foreach(f = seq_len(n_folds), .packages = c("randomForest", "dplyr"),
                             .options.snow = list(progress = progress_fn)) %dopar% {
                               va <- cc_df[cc_df$siteyear %in% folds[[f]], ]
                               tr <- cc_df[!cc_df$siteyear %in% folds[[f]], ]
                               conv <- va$PAR_site * va$fAPAR
                               do.call(rbind, lapply(names(configs), function(cfg) {
                                 v <- configs[[cfg]]
                                 set.seed(3000 + f)
                                 fit <- randomForest::randomForest(x = as.matrix(tr[, v, drop = FALSE]), y = tr$LUE, ntree = ntree_fit)
                                 gp  <- predict(fit, as.matrix(va[, v, drop = FALSE])) * conv
                                 # MAE per validation site-season (so we can do honest inference over 13 sites)
                                 data.frame(Fold = f, config = cfg, siteyear = va$siteyear, ae = abs(va$GPP_site - gp),
                                            stringsAsFactors = FALSE) %>%
                                   dplyr::group_by(Fold, config, siteyear) %>%
                                   dplyr::summarise(MAE = mean(ae), n = dplyr::n(), .groups = "drop")
                               }))
                             }
cat("\n"); parallel::stopCluster(cl); foreach::registerDoSEQ()

res <- dplyr::bind_rows(fold_out)

# fold-level MAE (mean over the 3 validation sites, weighted by rows)
fold_mae <- res %>% dplyr::group_by(config, Fold) %>%
  dplyr::summarise(MAE = stats::weighted.mean(MAE, n), .groups = "drop")

# site-season-level inference (13 replicates; the 286 folds overlap, their SE is too small)
site_mae <- res %>% dplyr::group_by(config, siteyear) %>%
  dplyr::summarise(MAE = mean(MAE), .groups = "drop")
site_full <- site_mae %>% dplyr::filter(config == "full") %>% dplyr::select(siteyear, full = MAE)

summary_tab <- site_mae %>%
  dplyr::left_join(site_full, by = "siteyear") %>%
  dplyr::mutate(diff = MAE - full) %>%
  dplyr::group_by(config) %>%
  dplyr::summarise(CV_MAE        = mean(MAE),
                   delta_vs_full = mean(diff),
                   se_delta      = stats::sd(diff) / sqrt(dplyr::n()),
                   pct_vs_full   = 100 * mean(diff) / mean(full),
                   n_sites_worse = sum(diff > 0),
                   .groups = "drop") %>%
  dplyr::mutate(type = sub("_.*", "", config),
                verdict = dplyr::case_when(
                  config == "full" ~ "reference",
                  type %in% c("drop", "drop1") & delta_vs_full >  2 * se_delta ~ "NEEDED (removing hurts)",
                  type %in% c("drop", "drop1")                                  ~ "not needed (removing ~ no change)",
                  type == "add"  & delta_vs_full < -2 * se_delta ~ "ADDS information",
                  type == "add"                                  ~ "adds nothing (ruled out)",
                  type == "only" ~ "alone: see CV_MAE",
                  TRUE ~ "")) %>%
  dplyr::arrange(factor(type, levels = c("full", "drop", "only", "add", "drop1")), dplyr::desc(delta_vs_full))
print(as.data.frame(summary_tab), digits = 3, row.names = FALSE)

# ---- independent test (13 site-seasons -> 3 test site-seasons, ONE pooled value) ----
tr_all <- base_df %>% dplyr::filter(siteyear %in% cv_pool_siteyears) %>%
  dplyr::filter(dplyr::if_all(dplyr::all_of(all_vars), is.finite)) %>% as.data.frame()
te_all <- base_df %>% dplyr::filter(siteyear %in% fixed_test_siteyears) %>%
  dplyr::filter(dplyr::if_all(dplyr::all_of(all_vars), is.finite)) %>% as.data.frame()
test_tab <- dplyr::bind_rows(lapply(names(configs), function(cfg) {
  v <- configs[[cfg]]; set.seed(777)
  fit <- randomForest::randomForest(x = as.matrix(tr_all[, v, drop = FALSE]), y = tr_all$LUE, ntree = 500)
  gp  <- predict(fit, as.matrix(te_all[, v, drop = FALSE])) * te_all$PAR_site * te_all$fAPAR
  tibble::tibble(config = cfg, Test_MAE = mean(abs(te_all$GPP_site - gp)),
                 Test_R2 = stats::cor(te_all$GPP_site, gp)^2,
                 Test_Bias = mean(gp - te_all$GPP_site))
}))
final_tab <- dplyr::left_join(summary_tab, test_tab, by = "config")
print(as.data.frame(final_tab %>% dplyr::select(config, CV_MAE, delta_vs_full, se_delta,
                                                verdict, Test_MAE, Test_R2)), digits = 3, row.names = FALSE)

# ---- figure: drop-group effect (the "main factor" picture) -------------------
fig_df <- summary_tab %>% dplyr::filter(type == "drop") %>%
  dplyr::mutate(group = sub("^drop_", "", config),
                group = factor(group, levels = rev(group)))
p <- ggplot2::ggplot(fig_df, ggplot2::aes(x = delta_vs_full, y = group)) +
  ggplot2::geom_col(fill = "#3B9AB2", width = 0.65) +
  ggplot2::geom_errorbar(ggplot2::aes(xmin = delta_vs_full - se_delta, xmax = delta_vs_full + se_delta),
                         orientation = "y", width = 0.25) +
  ggplot2::geom_vline(xintercept = 0) +
  ggplot2::labs(x = expression("Increase in GPP MAE when the group is removed (g C m"^{-2}*" d"^{-1}*")"),
                y = NULL) +
  ggplot2::theme_minimal(base_size = 13) +
  ggplot2::theme(panel.grid.major.y = ggplot2::element_blank())
print(p)
ggplot2::ggsave(file.path(out_dir, "RuleOut_drop_group_MAE.png"), p, width = 7, height = 4.5, dpi = 600)
summary_tab
# ---- save --------------------------------------------------------------------
utils::write.csv(final_tab, file.path(res_dir, "ruleout_summary.csv"), row.names = FALSE)
utils::write.csv(fold_mae,  file.path(res_dir, "ruleout_each_fold.csv"), row.names = FALSE)
utils::write.csv(site_mae,  file.path(res_dir, "ruleout_each_siteseason.csv"), row.names = FALSE)

tcrit <- qt(0.975, df = 12)
d <- summary_tab %>%
  dplyr::filter(grepl("^drop_", config)) %>%
  dplyr::mutate(group = sub("^drop_", "", config),
                label = grp_lab[group],                       # "Atmosphere\n(VPD_site, Tair_site)"
                lo = delta_vs_full - tcrit * se_delta,
                hi = delta_vs_full + tcrit * se_delta,
                txt = sprintf("%+.2f (%+.1f%%)", delta_vs_full, 100 * delta_vs_full / mean(CV_MAE[config == "full"] , na.rm = TRUE)))

full_mae <- summary_tab$CV_MAE[summary_tab$config == "full"]
d$txt <- sprintf("%+.2f (%+.1f%%)", d$delta_vs_full, 100 * d$delta_vs_full / full_mae)
d$label <- factor(d$label, levels = d$label[order(d$delta_vs_full)])

p <- ggplot2::ggplot(d, ggplot2::aes(delta_vs_full, label)) +
  ggplot2::geom_col(fill = "#3B9AB2", width = 0.65) +
  ggplot2::geom_errorbar(ggplot2::aes(xmin = lo, xmax = hi), orientation = "y", width = 0.25) +
  ggplot2::geom_vline(xintercept = 0) +
  ggplot2::geom_text(ggplot2::aes(x = pmax(hi, delta_vs_full) + 0.02, label = txt),
                     hjust = 0, size = 3.6) +
  ggplot2::scale_x_continuous(expand = ggplot2::expansion(mult = c(0.05, 0.35))) +
  ggplot2::labs(x = expression("Increase in GPP MAE when the group is removed (g C m"^{-2}*" d"^{-1}*")"),
                y = NULL) +
  ggplot2::theme_minimal(base_size = 13) +
  ggplot2::theme(panel.grid.major.y = ggplot2::element_blank())
ggplot2::ggsave(file.path(out_dir, "RuleOut_drop_group_simple.png"), p, width = 8, height = 4.5, dpi = 600)



tcrit    <- qt(0.975, df = 12)
full_mae <- summary_tab$CV_MAE[summary_tab$config == "full"]
d1 <- summary_tab %>%
  dplyr::filter(grepl("^drop1_", config)) %>%
  dplyr::mutate(feature = sub("^drop1_", "", config),
                lo95 = delta_vs_full - tcrit * se_delta, hi95 = delta_vs_full + tcrit * se_delta,
                lo1  = delta_vs_full - se_delta,         hi1  = delta_vs_full + se_delta,
                txt  = sprintf("%+.2f (%+.1f%%)", delta_vs_full, 100 * delta_vs_full / full_mae),
                feature = factor(feature, levels = feature[order(delta_vs_full)]))

p1 <- ggplot2::ggplot(d1, ggplot2::aes(delta_vs_full, feature)) +
  ggplot2::geom_col(ggplot2::aes(fill = lo95 > 0), width = 0.65) +
  ggplot2::geom_linerange(ggplot2::aes(xmin = lo95, xmax = hi95), orientation = "y", colour = "grey40") +
  ggplot2::geom_errorbar(ggplot2::aes(xmin = lo1, xmax = hi1), orientation = "y", width = 0.25, linewidth = 0.9) +
  ggplot2::geom_vline(xintercept = 0) +
  ggplot2::geom_text(ggplot2::aes(x = pmax(hi95, delta_vs_full) + 0.02, label = txt), hjust = 0, size = 3.6) +
  ggplot2::scale_fill_manual(values = c(`TRUE` = "#3B9AB2", `FALSE` = "grey75"),
                             labels = c(`TRUE` = "95% interval excludes 0", `FALSE` = "95% interval includes 0"), name = NULL) +
  ggplot2::scale_x_continuous(expand = ggplot2::expansion(mult = c(0.05, 0.4))) +
  ggplot2::labs(x = expression("Increase in GPP MAE when the feature is removed (g C m"^{-2}*" d"^{-1}*")"), y = NULL) +
  ggplot2::theme_minimal(base_size = 13) +
  ggplot2::theme(panel.grid.major.y = ggplot2::element_blank(), legend.position = "bottom")
ggplot2::ggsave(file.path(out_dir, "RuleOut_drop1_features.png"), p1, width = 8, height = 5.5, dpi = 600)
# ============================================================================
# HOW TO READ IT
#  * drop_<group> with a large, positive delta (> 2 SE)  -> that group is needed.
#  * If drop_crop_timing >> drop_water_index and drop_veg_index (~0) -> timing, not
#    the satellite water index or the VI, carries the LUE signal  (your claim).
#  * If drop_atmosphere is as large as drop_crop_timing, say "crop timing AND
#    atmospheric demand", not "timing, not water".
#  * add_rH_site: rH is #1 in the importance figure but is NOT in final_features.
#    If adding it gives ~no gain, it is redundant with VPD (VPD is a function of
#    T and RH) -> say so in the paper. If it helps, put it in.
#  * add_best_VIs / add_VPM_scalars ~ 0  -> the VIs and VPM water/temperature
#    scalars add nothing once timing + VPD are in = they are ruled out.
#  * only_<group>: how far one group gets by itself (compare to full).
# ============================================================================

# ============================================================================
# THREE INDEPENDENT METHODS -> COMMON DRIVERS OF LUE
#   M1  RF leave-one-feature-out (286 folds): rise in GPP MAE when a feature is removed
#   M2  LMG relative importance (relaimpo; Carvalhais et al. 2014 used LMG):
#       share of LUE variance, averaged over all feature orderings (handles collinearity)
#   M3  Partial Spearman correlation of each feature with LUE, controlling for all the
#       others (Carvalhais et al. 2014 used partial correlations)
# A feature is a COMMON DRIVER if it ranks near the top in all three methods.
# Stability: bootstrap over the 13 development site-seasons (the real replicates).
# The 3 test site-seasons are not used. Needs: rf_data_full, final_features,
# cv_pool_siteyears. install.packages("relaimpo") once if missing.
# ============================================================================
library(dplyr); library(tidyr); library(tibble); library(randomForest)
library(foreach); library(doSNOW); library(ggplot2); library(patchwork)
if (!requireNamespace("relaimpo", quietly = TRUE)) install.packages("relaimpo")

out_dir <- "C:/Users/rbmahbub/Documents/RProjects/GapfillingOtherRiceSites/Figure/PaperFigure"
res_dir <- file.path(out_dir, "RuleOut_results"); dir.create(res_dir, showWarnings = FALSE, recursive = TRUE)
ntree_fit <- 200; B <- 100; top_k <- 3

# ---- Use only the original 8 features ----
feats <- intersect(final_features, names(rf_data_full))

dat <- rf_data_full %>%
  dplyr::filter(siteyear %in% cv_pool_siteyears, is.finite(LUE),
                is.finite(GPP_site), is.finite(PAR_site), is.finite(fAPAR)) %>%
  dplyr::select(siteyear, LUE, GPP_site, PAR_site, fAPAR, dplyr::all_of(feats)) %>%
  dplyr::filter(dplyr::if_all(dplyr::all_of(feats), is.finite)) %>% as.data.frame()

sites <- unique(dat$siteyear)
stopifnot(length(sites) == 13)

cm <- stats::cor(dat[, feats], method = "spearman")
cm[upper.tri(cm, diag = TRUE)] <- NA
print(as.data.frame(as.table(cm)) %>% dplyr::filter(!is.na(Freq), abs(Freq) > 0.8),
      digits = 2)

# ============================ M2 and M3 functions ============================
lmg_fun <- function(d) {
  zd <- as.data.frame(scale(d[, c("LUE", feats)]))
  as.numeric(relaimpo::calc.relimp(stats::lm(LUE ~ ., data = zd), type = "lmg", rela = TRUE)@lmg)
}
pcor_fun <- function(d) {                         # partial Spearman: LUE ~ feature | all other features
  R <- stats::cor(d[, c("LUE", feats)], method = "spearman")
  P <- solve(R)
  as.numeric(-P[1, -1] / sqrt(P[1, 1] * diag(P)[-1]))
}

# ============================ M1: RF leave-one-feature-out ===================
configs <- c(list(full = feats), stats::setNames(lapply(feats, function(f) setdiff(feats, f)), feats))
folds   <- utils::combn(sites, 3, simplify = FALSE); n_folds <- length(folds)

cl <- parallel::makeCluster(max(parallel::detectCores() - 1, 1)); doSNOW::registerDoSNOW(cl)
t0 <- Sys.time()
progress_fn <- function(n) {
  el <- as.numeric(difftime(Sys.time(), t0, units = "mins"))
  cat(sprintf("\r[%3d%%] %d/%d folds | elapsed %.1f min | ETA %.1f min   ",
              round(100 * n / n_folds), n, n_folds, el, el / n * (n_folds - n)))
  utils::flush.console()
}
fold_out <- foreach::foreach(f = seq_len(n_folds), .packages = "randomForest",
                             .options.snow = list(progress = progress_fn)) %dopar% {
                               va <- dat[dat$siteyear %in% folds[[f]], ]; tr <- dat[!dat$siteyear %in% folds[[f]], ]
                               conv <- va$PAR_site * va$fAPAR
                               do.call(rbind, lapply(names(configs), function(cfg) {
                                 v <- configs[[cfg]]; set.seed(3000 + f)
                                 fit <- randomForest::randomForest(x = as.matrix(tr[, v, drop = FALSE]), y = tr$LUE, ntree = ntree_fit)
                                 ae  <- abs(va$GPP_site - predict(fit, as.matrix(va[, v, drop = FALSE])) * conv)
                                 m   <- tapply(ae, va$siteyear, mean)
                                 data.frame(config = cfg, siteyear = names(m), MAE = as.numeric(m), stringsAsFactors = FALSE)
                               }))
                             }
cat("\n"); parallel::stopCluster(cl); foreach::registerDoSEQ()

site_mae <- dplyr::bind_rows(fold_out) %>%
  dplyr::group_by(config, siteyear) %>% dplyr::summarise(MAE = mean(MAE), .groups = "drop")
site_delta <- site_mae %>% dplyr::filter(config != "full") %>%
  dplyr::left_join(site_mae %>% dplyr::filter(config == "full") %>%
                     dplyr::select(siteyear, full = MAE), by = "siteyear") %>%
  dplyr::mutate(delta = MAE - full) %>% dplyr::select(feature = config, siteyear, delta)
m1 <- site_delta %>% dplyr::group_by(feature) %>% dplyr::summarise(value = mean(delta), .groups = "drop")

# ============================ point estimates M2, M3 =========================
m2 <- tibble::tibble(feature = feats, value = lmg_fun(dat))
m3 <- tibble::tibble(feature = feats, value = abs(pcor_fun(dat)), signed = pcor_fun(dat))

imp <- dplyr::bind_rows(m1 %>% dplyr::mutate(method = "M1 RF drop-one (dMAE)"),
                        m2 %>% dplyr::mutate(method = "M2 LMG (share of R2)"),
                        m3 %>% dplyr::select(feature, value) %>% dplyr::mutate(method = "M3 |partial rho|")) %>%
  dplyr::group_by(method) %>%
  dplyr::mutate(rank = rank(-value, ties.method = "min"),
                scaled = pmax(value, 0) / max(pmax(value, 0))) %>% dplyr::ungroup()

# ============================ bootstrap over site-seasons ====================
set.seed(11)
pb <- txtProgressBar(max = B, style = 3)
boot_rank <- vector("list", B)
for (b in seq_len(B)) {
  s  <- sample(sites, replace = TRUE)
  db <- do.call(rbind, lapply(s, function(x) dat[dat$siteyear == x, ]))
  v1 <- sapply(feats, function(f) {
    d_f <- site_delta[site_delta$feature == f, ]
    mean(d_f$delta[match(s, d_f$siteyear)], na.rm = TRUE)
  })
  v2 <- tryCatch(lmg_fun(db),  error = function(e) rep(NA_real_, length(feats)))
  v3 <- tryCatch(abs(pcor_fun(db)), error = function(e) rep(NA_real_, length(feats)))
  boot_rank[[b]] <- tibble::tibble(b = b, feature = feats,
                                   `M1 RF drop-one (dMAE)` = rank(-v1, ties.method = "min"),
                                   `M2 LMG (share of R2)`  = rank(-v2, ties.method = "min"),
                                   `M3 |partial rho|`      = rank(-v3, ties.method = "min"))
  setTxtProgressBar(pb, b)
}
close(pb)
boot <- dplyr::bind_rows(boot_rank) %>%
  tidyr::pivot_longer(-c(b, feature), names_to = "method", values_to = "rank")
boot_sum <- boot %>% dplyr::group_by(method, feature) %>%
  dplyr::summarise(pct_top = round(100 * mean(rank <= top_k, na.rm = TRUE)),
                   rank_lo = stats::quantile(rank, 0.025, na.rm = TRUE),
                   rank_hi = stats::quantile(rank, 0.975, na.rm = TRUE), .groups = "drop")

# ============================ consensus ======================================
wide <- imp %>% dplyr::select(feature, method, rank) %>%
  tidyr::pivot_wider(names_from = method, values_from = rank)
mcols <- setdiff(names(wide), "feature")
consensus <- wide %>%
  dplyr::mutate(mean_rank = rowMeans(dplyr::across(dplyr::all_of(mcols))),
                n_methods_top = rowSums(dplyr::across(dplyr::all_of(mcols), ~ .x <= top_k))) %>%
  dplyr::left_join(boot %>% dplyr::group_by(feature, b) %>%
                     dplyr::summarise(mr = mean(rank), .groups = "drop") %>%
                     dplyr::group_by(feature) %>%
                     dplyr::summarise(mean_rank_lo = stats::quantile(mr, 0.025, na.rm = TRUE),
                                      mean_rank_hi = stats::quantile(mr, 0.975, na.rm = TRUE), .groups = "drop"),
                   by = "feature") %>%
  dplyr::mutate(class = dplyr::case_when(n_methods_top == 3 ~ "COMMON DRIVER (top-3 in all 3 methods)",
                                         n_methods_top == 2 ~ "supported (top-3 in 2 methods)",
                                         n_methods_top == 1 ~ "method-specific",
                                         TRUE ~ "not a driver")) %>%
  dplyr::arrange(mean_rank)
cat("\n================ CONSENSUS (rank 1 = strongest) ================\n")
print(as.data.frame(consensus), digits = 3, row.names = FALSE)
cat("\nCommon drivers:", paste(consensus$feature[consensus$n_methods_top == 3], collapse = ", "), "\n")
cat("\nBootstrap: % of resamples in the top", top_k, "\n")
print(as.data.frame(boot_sum %>% dplyr::select(method, feature, pct_top) %>%
                      tidyr::pivot_wider(names_from = method, values_from = pct_top)), row.names = FALSE)

# ============================ figures ========================================
ord <- rev(consensus$feature)
p_bar <- imp %>% dplyr::mutate(feature = factor(feature, levels = ord)) %>%
  ggplot2::ggplot(ggplot2::aes(x = scaled, y = feature)) +
  ggplot2::geom_col(fill = "#3B9AB2", width = 0.7) +
  ggplot2::facet_wrap(~ method, nrow = 1) +
  ggplot2::labs(x = "Importance (scaled to the strongest feature = 1)", y = NULL) +
  ggplot2::theme_minimal(base_size = 12) + ggplot2::theme(panel.grid.major.y = ggplot2::element_blank())
p_tile <- imp %>% dplyr::mutate(feature = factor(feature, levels = ord)) %>%
  ggplot2::ggplot(ggplot2::aes(x = method, y = feature, fill = rank)) +
  ggplot2::geom_tile(colour = "white") + ggplot2::geom_text(ggplot2::aes(label = rank), size = 3.5) +
  ggplot2::scale_fill_gradient(low = "#3B9AB2", high = "grey92", guide = "none") +
  ggplot2::labs(x = NULL, y = NULL) + ggplot2::theme_minimal(base_size = 12) +
  ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 25, hjust = 1))
fig <- p_bar / p_tile + patchwork::plot_layout(heights = c(1.1, 1))
print(fig)
ggplot2::ggsave(file.path(out_dir, "CommonDrivers_three_methods.png"), fig, width = 10, height = 9, dpi = 600)

utils::write.csv(consensus, file.path(res_dir, "common_drivers_consensus.csv"), row.names = FALSE)
utils::write.csv(imp,       file.path(res_dir, "common_drivers_importance.csv"), row.names = FALSE)
utils::write.csv(boot_sum,  file.path(res_dir, "common_drivers_bootstrap.csv"),  row.names = FALSE)
utils::write.csv(m3,        file.path(res_dir, "partial_rho_signed.csv"),        row.names = FALSE)

# ============================================================================
# HOW TO READ IT / CAVEATS
#  * COMMON DRIVER = top-3 in all three methods. These methods fail in different
#    ways, so agreement is the evidence; disagreement tells you which variable is
#    only a collinearity stand-in.
#  * RF drop-one can under-rate a feature that has a close substitute (e.g. VPD vs
#    rH_site, DOP vs DAP vs GDD): when one is removed the other fills in. LMG and
#    partial rho share it out differently. A feature that is high in M2/M3 but ~0 in
#    M1 is usually "redundant, not unimportant" -> say that in the paper.
#  * LMG and partial rho are LINEAR/monotonic on LUE; LUE peaks at heading, so
#    the linear measures understate the timing variables (DOP, DAP). That is why
#    M1 (nonlinear RF) is in the set.
#  * Only 13 site-seasons: use the bootstrap columns (pct_top, mean_rank_lo/hi) to
#    judge stability, not the point ranks alone.
# ============================================================================

