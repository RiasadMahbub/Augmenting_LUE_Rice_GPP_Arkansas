library(dplyr)
library(tidyr)
library(ggplot2)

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

# ---- NEW INDEX: peak-GDD shift vs EC ---------------------------------------

# ---- Peak-GDD shift relative to observed EC -------------------------------

peak_delta <- peaks %>%
  dplyr::filter(as.character(model) != "EC") %>%
  dplyr::mutate(model = as.character(model)) %>%
  dplyr::left_join(
    peaks %>%
      dplyr::filter(as.character(model) == "EC") %>%
      dplyr::select(
        site,
        ec_peak_gdd = peak_gdd
      ),
    by = "site"
  ) %>%
  dplyr::transmute(
    site,
    model,
    dPeak = peak_gdd - ec_peak_gdd
  )

cat("\nPeak timing error vs EC (GDD):\n")
print(as.data.frame(peak_delta), row.names = FALSE)


# ---- Metrics (tau removed; dPeak added) -------------------------------------
metrics <- dat %>%
  tidyr::pivot_longer(c(LUERF, VI, VPM), names_to = "model", values_to = "pred") %>%
  dplyr::filter(!is.na(pred), !is.na(EC)) %>%
  dplyr::group_by(site, model) %>%
  dplyr::summarise(
    R2  = cor(EC, pred)^2,
    MAE = mean(abs(pred - EC)),
    MBE = mean(pred - EC),
    .groups = "drop"
  ) %>%
  dplyr::left_join(peak_delta, by = c("site", "model")) %>%
  dplyr::mutate(
    ypos  = c(LUERF = 47, VI = 43, VPM = 39)[model],
    label = sprintf(
      paste0(
        'bold(%s*":  ")*bolditalic(R)^bold(2)*bold("  =  %s,   MAE  =  %s,   MBE  =  %s,   ")',
        '*bold(Delta)*bold("Peak"[GDD]*"  =  %s")'
      ),
      name_map[model], num_str(R2), num_str(MAE),
      num_str(MBE, signed = TRUE), num_str(dPeak, digits = 0, signed = TRUE)
    )
  )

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

# ============================================================
# PEAK TIMING / MAGNITUDE ERRORS: MODELS VS OBSERVED EC GPP
# ============================================================
peak_timing <- peaks %>%
  dplyr::select(site, model, peak_gdd, peak_gpp) %>%
  tidyr::pivot_wider(names_from = model, values_from = c(peak_gdd, peak_gpp)) %>%
  dplyr::mutate(
    LUERF_peak_timing_error_GDD = peak_gdd_LUERF - peak_gdd_EC,
    VI_peak_timing_error_GDD    = peak_gdd_VI    - peak_gdd_EC,
    VPM_peak_timing_error_GDD   = peak_gdd_VPM   - peak_gdd_EC,
    LUERF_abs_timing_error_GDD  = abs(LUERF_peak_timing_error_GDD),
    VI_abs_timing_error_GDD     = abs(VI_peak_timing_error_GDD),
    VPM_abs_timing_error_GDD    = abs(VPM_peak_timing_error_GDD),
    LUERF_peak_GPP_error = peak_gpp_LUERF - peak_gpp_EC,
    VI_peak_GPP_error    = peak_gpp_VI    - peak_gpp_EC,
    VPM_peak_GPP_error   = peak_gpp_VPM   - peak_gpp_EC
  )

cat("\nPeak timing and peak GPP errors:\n")
print(as.data.frame(peak_timing), row.names = FALSE)

