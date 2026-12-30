library(dplyr)
library(ggplot2)
library(patchwork)
# --- Functions ---
calc_pearson <- function(x, y) cor(x, y, method = "pearson", use = "complete.obs")
calc_kendall <- function(x, y) cor(x, y, method = "kendall", use = "complete.obs")

line_colors <- c("LUE"          = "#0072B2",   # observed: blue
                 "LUEpredicted" = "#D55E00")   # RF-predicted: vermillion
lue_lab <- expression("Light Use Efficiency (gC mol"^{-1}~"photon)")

theme_no_y <- theme(axis.title.y = element_blank(),
                    axis.text.y  = element_blank(),
                    axis.ticks.y = element_blank())

# Interior peak of the LOESS curve (same span as geom_smooth); NA if there is none
find_peak <- function(x, y, span = 0.75, n_grid = 500, edge = 0.05) {
  ok <- is.finite(x) & is.finite(y)
  dat <- data.frame(x = x[ok], y = y[ok])
  fit <- tryCatch(stats::loess(y ~ x, data = dat, span = span), error = function(e) NULL)
  if (is.null(fit)) return(NA_real_)
  g <- data.frame(x = seq(min(dat$x), max(dat$x), length.out = n_grid))
  g$yhat <- as.numeric(stats::predict(fit, newdata = g))
  n <- nrow(g)
  i <- seq(2, n - 1)
  is_peak <- is.finite(g$yhat[i]) & g$yhat[i] > g$yhat[i - 1] & g$yhat[i] >= g$yhat[i + 1]
  inner <- i >= ceiling(edge * n) & i <= floor((1 - edge) * n)   # ignore edge artefacts
  cand <- i[is_peak & inner]
  if (length(cand) == 0) return(NA_real_)
  g$x[cand[which.max(g$yhat[cand])]]
}

plot_dual <- function(xvar, xlab, show_y = FALSE, show_legend = FALSE) {
  required_cols <- c(xvar, "LUE", "LUEpredicted", "DAP")
  missing_cols  <- setdiff(required_cols, names(rf_data))
  if (length(missing_cols) > 0)
    stop(paste("Missing columns:", paste(missing_cols, collapse = ", ")))
  
  plot_data <- rf_data[complete.cases(rf_data[, required_cols]), ]
  
  safe_calc <- function(fun, x, y) {
    tryCatch({
      if (length(x) > 0 && length(y) > 0) round(fun(x, y), 2) else NA
    }, error = function(e) NA)
  }
  tau_lue  <- safe_calc(calc_kendall, plot_data[[xvar]], plot_data$LUE)
  r_lue    <- safe_calc(calc_pearson, plot_data[[xvar]], plot_data$LUE)
  tau_pred <- safe_calc(calc_kendall, plot_data[[xvar]], plot_data$LUEpredicted)
  r_pred   <- safe_calc(calc_pearson, plot_data[[xvar]], plot_data$LUEpredicted)
  
  # Annotation positions: observed (blue) on top, predicted (orange) below
  xpos <- Inf; ypos_lue <- Inf; ypos_pred <- Inf
  hjust_val <- 1.1; vjust_lue <- 1.5; vjust_pred <- 3
  if (xvar %in% c("DAP", "MLSWI26", "Tair_site")) { xpos <- -Inf; hjust_val <- -0.1 }
  if (xvar == "VPD_site") {
    xpos <- 9; ypos_lue <- .95; ypos_pred <- .85
    hjust_val <- 0; vjust_lue <- 0; vjust_pred <- 0
  }
  
  label_lue  <- paste0("tau == ", tau_lue,  " ~ ',' ~ bolditalic(r) == ", r_lue)
  label_pred <- paste0("tau == ", tau_pred, " ~ ',' ~ bolditalic(r) == ", r_pred)
  
  # Black maximum lines: solid = observed, dashed = predicted
  peak_obs  <- find_peak(plot_data[[xvar]], plot_data$LUE)
  peak_pred <- find_peak(plot_data[[xvar]], plot_data$LUEpredicted)
  cat(sprintf("%-10s peak observed = %s | peak predicted = %s\n", xvar,
              format(peak_obs, digits = 4), format(peak_pred, digits = 4)))
  
  p <- ggplot(plot_data, aes(x = .data[[xvar]])) +
    geom_point(aes(y = LUE, color = DAP), shape = 16, size = 2, alpha = 0.7, na.rm = TRUE) +
    geom_point(aes(y = LUEpredicted, color = DAP), shape = 17, size = 2, alpha = 0.35, na.rm = TRUE) +
    scale_color_gradient(
      low = "grey85", high = "grey20",
      name = "Days after planting (DAP)",
      breaks = seq(floor(min(plot_data$DAP, na.rm = TRUE)),
                   ceiling(max(plot_data$DAP, na.rm = TRUE)), by = 20),
      guide = guide_colorbar(
        barwidth = 30, barheight = 2, ticks = TRUE, ticks.linewidth = 1.2,
        title.position = "left", label.theme = element_text(size = 15))
    ) +
    geom_smooth(aes(y = LUE), method = "loess", formula = y ~ x, linewidth = 2,
                color = line_colors["LUE"], fill = line_colors["LUE"],
                linetype = "solid", se = TRUE, alpha = 0.15, na.rm = TRUE) +
    geom_smooth(aes(y = LUEpredicted), method = "loess", formula = y ~ x, linewidth = 2,
                color = line_colors["LUEpredicted"], fill = line_colors["LUEpredicted"],
                linetype = "dashed", se = TRUE, alpha = 0.15, na.rm = TRUE) +
    labs(x = xlab) +
    annotate("text", x = xpos, y = ypos_lue,  label = label_lue,  parse = TRUE,
             color = line_colors["LUE"],          hjust = hjust_val, vjust = vjust_lue,  size = 7) +
    annotate("text", x = xpos, y = ypos_pred, label = label_pred, parse = TRUE,
             color = line_colors["LUEpredicted"], hjust = hjust_val, vjust = vjust_pred, size = 7)
  
  #if (is.finite(peak_obs))
    #p <- p + geom_vline(xintercept = peak_obs,  color = "black", linewidth = 1, linetype = "solid")
  #if (is.finite(peak_pred))
    #p <- p + geom_vline(xintercept = peak_pred, color = "black", linewidth = 1, linetype = "dashed")
  
  if (show_y) p <- p + ylab(lue_lab) else p <- p + theme_no_y
  if (show_legend) p <- p + theme(legend.position = c(0.98, 0.98),
                                  legend.justification = c(1, 1))
  p
}

rf_data$LUEpredicted <- rf_data$LUE_predicted

plot_style <- list(
  theme_classic(),
  theme(
    legend.position = "none",
    axis.line  = element_line(linewidth = 1.5, color = "black"),
    axis.ticks = element_line(linewidth = 1),
    axis.text  = element_text(size = 14, color = "black"),
    axis.title = element_text(size = 16, color = "black"),
    plot.margin = ggplot2::margin(5, 5, 5, 5, unit = "pt")
  )
)

pA <- plot_dual("VPD_site",  "VPD (hPa)", show_y = TRUE, show_legend = TRUE) + plot_style
pB <- plot_dual("DAP",       "Days after Planting")                          + plot_style + labs(y = NULL)
pC <- plot_dual("MLSWI26",   "MLSWI26")                                      + plot_style + labs(y = NULL)
pD <- plot_dual("Tair_site", "Air Temperature (°C)", show_y = TRUE)          + plot_style

LUEbiophysical_4panel <- ((pA | pB) / (pC | pD)) +
  plot_annotation(
    tag_levels = "A",
    theme = theme(plot.tag = element_text(size = 18, face = "bold", hjust = 0, vjust = 1),
                  plot.tag.position = "topright")
  ) +
  plot_layout(guides = "collect") &
  theme(legend.position = "bottom", legend.direction = "horizontal",
        legend.justification = "center", legend.key.width = unit(3.5, "cm"),
        legend.text = element_text(size = 10),
        legend.title = element_text(size = 12, face = "bold"))

LUEbiophysical_4panel
ggsave("LUEbiophysical_4panel.png", LUEbiophysical_4panel,
       path = "C:/Users/rbmahbub/Documents/RProjects/GapfillingOtherRiceSites/Figure/PaperFigure",
       width = 12, height = 10, dpi = 300, units = "in")
# ============================================================
# SITE-YEAR SUMMARY (cumulative daylength in HOURS)
# ============================================================
rf_summary <- joined_df %>%
  dplyr::mutate(dayl_hour = dayl / 3600) %>%            # dayl is in seconds -> hours
  dplyr::group_by(siteyear) %>%
  dplyr::summarise(
    Mean_VPD          = mean(VPD_site, na.rm = TRUE),
    Total_temperature = sum(Tair_site, na.rm = TRUE),
    total_GPP_site    = sum(GPP_site, na.rm = TRUE),
    total_dayl_hour   = sum(dayl_hour, na.rm = TRUE),    # season-total daylength (h)
    total_Es          = sum(Es, na.rm = TRUE),
    DOP               = mean(DOP, na.rm = TRUE),
    Variety           = dplyr::first(Variety),
    .groups = "drop"
  )

# sanity check: a ~150-day season at ~14 h/day is ~2,100 h (seconds would be ~7,500,000)
print(range(rf_summary$total_dayl_hour))
stopifnot(all(rf_summary$total_dayl_hour > 1000 & rf_summary$total_dayl_hour < 3500))

rf_long <- rf_summary %>%
  dplyr::select(siteyear, total_dayl_hour, DOP, Variety, Mean_VPD, total_GPP_site) %>%
  dplyr::rename(GPP_value = total_GPP_site)

# DOP category (tertiles)
rf_long_filtered <- rf_long %>%
  dplyr::mutate(
    DOP_category = dplyr::case_when(
      DOP <= quantile(DOP, 1/3, na.rm = TRUE) ~ "Early",
      DOP <= quantile(DOP, 2/3, na.rm = TRUE) ~ "Mid",
      TRUE ~ "Late"
    ),
    DOP_category = factor(DOP_category, levels = c("Early", "Mid", "Late"))
  )

# ============================================================
# PEARSON CORRELATIONS (with p-values; n = 16 site-seasons)
# ============================================================
cor_report <- function(x, y, lab) {
  ct <- stats::cor.test(x, y, method = "pearson")
  cat(sprintf("%-26s r = %+.3f  (p = %.3f, n = %d)\n", lab, ct$estimate, ct$p.value, length(x)))
  unname(ct$estimate)
}
r_dayl <- cor_report(rf_long_filtered$GPP_value, rf_long_filtered$total_dayl_hour, "GPP vs daylength")
r_vpd  <- cor_report(rf_long_filtered$GPP_value, rf_long_filtered$Mean_VPD,        "GPP vs mean VPD")
r_dop  <- cor_report(rf_long_filtered$GPP_value, rf_long_filtered$DOP,             "GPP vs DOP")

# ============================================================
# FIGURE 3 (single panel): Cumulative GPP vs Cumulative Daylength
# ============================================================
label_dayl <- paste0("Cumulative~GPP[EC]~vs.~Cumulative~Daylength~(italic(r)==", round(r_dayl, 2), ")")
label_vpd  <- paste0("Cumulative~GPP[EC]~vs.~Mean~VPD~(italic(r)==",            round(r_vpd, 2),  ")")
label_dop  <- paste0("Cumulative~GPP[EC]~vs.~DOP~(italic(r)==",                 round(r_dop, 2),  ")")

txt_size <- 6.5
y_lab1 <- 1710     # daylength label
y_lab2 <- 1640     # VPD label
y_lab3 <- 1570     # DOP label

plot_obj <- ggplot(rf_long_filtered, aes(x = total_dayl_hour, y = GPP_value)) +
  geom_point(aes(color = Variety, shape = DOP_category, size = Mean_VPD), alpha = 0.9) +
  geom_smooth(method = "lm", formula = y ~ x, color = "black", se = FALSE, linewidth = 1.1) +
  annotate("text", x = -Inf, y = y_lab1, label = label_dayl,
           parse = TRUE, hjust = -0.03, vjust = 0.5, size = txt_size) +
  annotate("text", x = -Inf, y = y_lab2, label = label_vpd,
           parse = TRUE, hjust = -0.03, vjust = 0.5, size = txt_size) +
  annotate("text", x = -Inf, y = y_lab3, label = label_dop,
           parse = TRUE, hjust = -0.03, vjust = 0.5, size = txt_size) +
  scale_shape_manual(values = c("Early" = 16, "Mid" = 17, "Late" = 15), name = "Planting Group") +
  scale_size_continuous(range = c(2, 12), name = "Mean VPD (hPa)") +
  labs(x = "Cumulative Seasonal Daylength (hours)",
       y = expression("Cumulative Seasonal GPP (g C"~m^{-2}~"season"^{-1}*")"),
       color = "Variety") +
  theme_minimal(base_size = 20) +
  theme(axis.line = element_line(color = "black"),
        axis.ticks = element_line(color = "black"),
        panel.grid.major = element_line(color = "gray85"),
        panel.grid.minor = element_blank(),
        legend.key.width = unit(2, "lines")) +
  guides(color = guide_legend(override.aes = list(size = 6)),
         shape = guide_legend(override.aes = list(size = 6)))
plot_obj

ggsave("C:/Users/rbmahbub/Documents/RProjects/GapfillingOtherRiceSites/Figure/PaperFigure/GPP_vs_Daylength.png",
       plot_obj, width = 12, height = 8, dpi = 300)

# ============================================================
# FIGURE 3 (two panels): GPP vs VPD and GPP vs DOP (unchanged)
# ============================================================
ylab_gpp <- expression("Cumulative Seasonal GPP (g C "~m^{-2}~" season"^{-1}*")")
shape_scale <- scale_shape_manual(values = c("Early" = 16, "Mid" = 17, "Late" = 15),
                                  name = "Planting Group")
p_vpd <- ggplot(rf_long_filtered, aes(Mean_VPD, GPP_value)) +
  geom_point(aes(color = Variety, shape = DOP_category), size = 4, alpha = .9) +
  geom_smooth(method = "lm", formula = y ~ x, color = "black", se = FALSE) +
  annotate("text", x = -Inf, y = Inf, label = paste0("italic(r)==", round(r_vpd, 2)),
           parse = TRUE, hjust = -.1, vjust = 1.5, size = 5) +
  annotate("text", x = Inf, y = Inf, label = "A", fontface = "bold",
           hjust = 1.5, vjust = 1.4, size = 8) +
  shape_scale +
  labs(x = "Mean VPD (hPa)", y = ylab_gpp, color = "Variety")
p_dop <- ggplot(rf_long_filtered, aes(DOP, GPP_value)) +
  geom_point(aes(color = Variety, shape = DOP_category), size = 4, alpha = .9) +
  geom_smooth(method = "lm", formula = y ~ x, color = "black", se = FALSE) +
  annotate("text", x = -Inf, y = Inf, label = paste0("italic(r)==", round(r_dop, 2)),
           parse = TRUE, hjust = -.1, vjust = 1.5, size = 5) +
  annotate("text", x = Inf, y = Inf, label = "B", fontface = "bold",
           hjust = 1.5, vjust = 1.4, size = 8) +
  shape_scale +
  labs(x = "Day of Planting (DOY)", y = ylab_gpp, color = "Variety")
final_plot <- (p_vpd / p_dop) +
  plot_layout(guides = "collect") &
  theme_minimal(base_size = 16) &
  theme(axis.line = element_line(color = "black"),
        axis.ticks = element_line(color = "black"),
        panel.grid.minor = element_blank(),
        axis.title.y = element_text(size = 14))
final_plot
ggsave("C:/Users/rbmahbub/Documents/RProjects/GapfillingOtherRiceSites/Figure/PaperFigure/Figure3_GPP_VPD_DOP.png",
       final_plot, width = 9, height = 10, dpi = 300)


# ---- Settings ---------------------------------------------------------------
sites_show  <- c("USBDA2015", "USHRC2017", "USOF42018")
site_labels <- c(USBDA2015 = "US-BDA 2015", USHRC2017 = "US-HRC 2017", USOF42018 = "US-OF4 2018")
vpm_col     <- "GPPpredictedVPM"
loess_span  <- 0.4

cf <- coef(final_iavi_model)
rf_data$GPP_predicted_VI <- as.numeric(cf[1] + cf[2] * (rf_data$IAVI * rf_data$PAR_site))

stopifnot(all(c("GPP_site", "GPP_predicted", "GPP_predicted_VI",
                vpm_col, "cumulative_gdd") %in% names(rf_data)))

# ---- Data -------------------------------------------------------------------
dat <- rf_data %>%
  dplyr::filter(siteyear %in% sites_show) %>%
  dplyr::transmute(
    siteyear, cumulative_gdd,
    EC    = as.numeric(GPP_site),
    LUERF = as.numeric(GPP_predicted),
    VI    = as.numeric(GPP_predicted_VI),
    VPM   = as.numeric(.data[[vpm_col]]),
    site  = factor(site_labels[siteyear], levels = site_labels[sites_show])
  )

cols     <- c(EC = "#EBCC2A", LUERF = "#3B9AB2", VI = "#F21A00", VPM = "#9986A5")
name_map <- c(LUERF = "GPP[LUERF]", VI = "GPP[VI]", VPM = "GPP[VPM]")
num_str  <- function(x, digits = 2, signed = FALSE) {
  s <- sprintf(if (signed) paste0("%+.", digits, "f") else paste0("%.", digits, "f"), x)
  sub("-", "\u2212", s)
}

# ---- Metrics; tau = Kendall(EC, model GPP) -----------------------------------
metrics <- dat %>%
  tidyr::pivot_longer(c(LUERF, VI, VPM), names_to = "model", values_to = "pred") %>%
  dplyr::filter(!is.na(pred), !is.na(EC)) %>%
  dplyr::group_by(site, model) %>%
  dplyr::summarise(
    R2  = cor(EC, pred)^2,
    MAE = mean(abs(pred - EC)),
    MBE = mean(pred - EC),
    tau = cor(EC, pred, method = "kendall"),
    .groups = "drop"
  ) %>%
  dplyr::mutate(
    ypos  = c(LUERF = 47, VI = 43, VPM = 39)[model],
    label = sprintf('bold(%s*":  ")*bolditalic(R)^bold(2)*bold("  =  %s,   MAE  =  %s,   MBE  =  %s,   ")*bold(tau)*bold("  =  %s")',
                    name_map[model], num_str(R2), num_str(MAE),
                    num_str(MBE, signed = TRUE), num_str(tau))
  )
cat("\nKendall tau (EC vs model GPP):\n")
print(as.data.frame(metrics %>% dplyr::select(site, model, tau)), row.names = FALSE)

plot_long <- dat %>%
  tidyr::pivot_longer(c(EC, LUERF, VI, VPM), names_to = "model", values_to = "value") %>%
  dplyr::mutate(model = factor(model, levels = c("VPM", "VI", "LUERF", "EC"))) %>%
  dplyr::arrange(model)

# ---- LOESS smooth and peak of each series -----------------------------------
smooth_one <- function(df) {
  df <- df[is.finite(df$value) & is.finite(df$cumulative_gdd), ]
  fit <- stats::loess(value ~ cumulative_gdd, data = df, span = loess_span,
                      control = stats::loess.control(surface = "direct"))
  g <- data.frame(cumulative_gdd = seq(min(df$cumulative_gdd), max(df$cumulative_gdd),
                                       length.out = 400))
  g$fit <- as.numeric(stats::predict(fit, newdata = g))
  g
}
smooth_df <- plot_long %>%
  dplyr::group_by(site, model) %>%
  dplyr::group_modify(~ smooth_one(.x)) %>%
  dplyr::ungroup()

peaks <- smooth_df %>%
  dplyr::filter(is.finite(fit)) %>%
  dplyr::group_by(site, model) %>%
  dplyr::slice_max(fit, n = 1, with_ties = FALSE) %>%
  dplyr::ungroup() %>%
  dplyr::transmute(site, model, peak_gdd = cumulative_gdd, peak_gpp = fit)
cat("\nPeak of the smoothed curve (GDD, GPP):\n")
print(as.data.frame(peaks), row.names = FALSE)

panel_tags <- data.frame(
  site  = factor(site_labels[sites_show], levels = site_labels[sites_show]),
  label = c("A", "B", "C")
)

# ---- Plot -------------------------------------------------------------------
p3 <- ggplot(plot_long, aes(cumulative_gdd, value, color = model)) +
  geom_point(size = 2.5, alpha = 0.3, na.rm = TRUE) +
  geom_line(data = smooth_df, aes(y = fit), linewidth = 1.2, na.rm = TRUE) +
  geom_segment(data = peaks,
               aes(x = peak_gdd, xend = peak_gdd, y = 0, yend = peak_gpp,
                   color = model, linetype = model),
               linewidth = 0.9, show.legend = FALSE, inherit.aes = FALSE) +
  scale_linetype_manual(values = c(EC = "solid", LUERF = "dashed",
                                   VI = "dotted", VPM = "dotdash"), guide = "none") +
  geom_text(data = metrics, aes(x = 0, y = ypos, label = label, color = model),
            inherit.aes = FALSE, hjust = 0, vjust = 1,
            size = 4.3, parse = TRUE, show.legend = FALSE) +
  geom_text(data = panel_tags, aes(x = Inf, y = Inf, label = label),
            inherit.aes = FALSE, hjust = 1.4, vjust = 1.4,
            size = 8, fontface = "bold", color = "black", show.legend = FALSE) +
  facet_wrap(~ site, ncol = 1) +
  scale_color_manual(values = cols, breaks = c("EC", "LUERF", "VI", "VPM"),
                     labels = expression(GPP[EC], GPP[LUERF], GPP[VI], GPP[VPM]),
                     name = "Model") +
  scale_x_continuous(breaks = seq(0, 2000, 500)) +
  coord_cartesian(ylim = c(0, 48)) +
  labs(x = "Cumulative Growing Degree Days (°C)",
       y = expression(GPP~(gC~m^{-2}~day^{-1}))) +
  guides(color = guide_legend(override.aes = list(size = 4, alpha = 1))) +
  theme_minimal(base_size = 16) +
  theme(strip.text = element_text(face = "bold", size = 16, hjust = 0),
        panel.grid.minor = element_blank(),
        axis.line  = element_line(color = "black"),
        axis.ticks = element_line(color = "black"),
        legend.position = "bottom",
        legend.title = element_text(face = "bold"),
        plot.margin = ggplot2::margin(10, 15, 10, 10))

p3
ggsave("C:/Users/rbmahbub/Documents/RProjects/GapfillingOtherRiceSites/Figure/PaperFigure/GPP_three_testsites.png",
       p3, width = 9, height = 11, dpi = 300)


