# Final plot with larger legend symbols
plot_obj <- ggplot(rf_long_filtered, aes(x = total_dayl_hour, y = GPP_value)) +
  geom_point(
    aes(color = Variety, shape = DOP_category, size = Mean_VPD),
    alpha = 0.9
  ) +
  geom_smooth(
    method = "gam",
    formula = y ~ s(x),
    color = "black",
    se = FALSE,
    size = 1.1
  ) +
  geom_text(
    aes(x = 1550, y = max(GPP_value, na.rm = TRUE) * 0.95, label = label_dayl),
    parse = TRUE, hjust = 0, vjust = 1, size = 5, color = "black", inherit.aes = FALSE
  ) +
  geom_text(
    aes(x = 1550, y = max(GPP_value, na.rm = TRUE) * 0.85, label = label_vpd),
    parse = TRUE, hjust = 0, vjust = 1, size = 5, color = "black", inherit.aes = FALSE
  ) +
  geom_text(
    aes(x = 1550, y = max(GPP_value, na.rm = TRUE) * 0.75, label = label_dop),
    parse = TRUE, hjust = 0, vjust = 1, size = 5, color = "black", inherit.aes = FALSE
  ) +
  scale_shape_manual(
    values = c("Early" = 16, "Mid" = 17, "Late" = 15),
    name = "Planting Group"
  ) +
  scale_size_continuous(
    range = c(2, 12),
    name = "Mean VPD"
  ) +
  labs(
    x = "Cumulative Seasonal Daylength (hours)",
    y = expression("Cumulative Seasonal GPP (g C"~m^{-2}~"season"^{-1}*")"),
    color = "Variety"
  ) +
  theme_minimal(base_size = 20) +
  theme(
    axis.line = element_line(color = "black"),
    axis.ticks = element_line(color = "black"),
    panel.grid.major = element_line(color = "gray85"),
    panel.grid.minor = element_blank(),
    legend.key.width = unit(2, "lines")
  ) +
  # Increase legend symbol sizes
  guides(
    color = guide_legend(override.aes = list(size = 6)),    # Variety points
    shape = guide_legend(override.aes = list(size = 6)),    # Planting Group symbols
    size = guide_legend(override.aes = list(size = 6))      # VPD legend
  )

plot_obj


# Folder
data_dir <- "C:/Users/rbmahbub/Documents/RProjects/GapfillingOtherRiceSites/Data"

# Save each dataframe separately
save(joined_df, file = file.path(data_dir, "joined_df.RData"))
save(rf_data,    file = file.path(data_dir, "rf_data.RData"))
data_dir <- "C:/Users/rbmahbub/Documents/RProjects/GapfillingOtherRiceSites/Data"

write.csv(joined_df,
          file.path(data_dir, "joined_df.csv"),
          row.names = FALSE)

write.csv(rf_data,
          file.path(data_dir, "rf_data.csv"),
          row.names = FALSE)




# -------------------------------------------------------
# Figure 3: Cumulative Seasonal Daylength vs GPP
# # -------------------------------------------------------
# Figure 3: Cumulative Seasonal Daylength vs GPP
# -------------------------------------------------------
label_dayl <- paste0("Cumulative~GPP[EC]~vs.~Cumulative~Daylength~(italic(r)==", round(r_dayl, 2), ")")
label_vpd  <- paste0("Cumulative~GPP[EC]~vs.~Mean~VPD~(italic(r)==",            round(r_vpd, 2),  ")")
label_dop  <- paste0("Cumulative~GPP[EC]~vs.~DOP~(italic(r)==",                 round(r_dop, 2),  ")")

y_min   <- min(rf_long_filtered$GPP_value, na.rm = TRUE)
y_max   <- max(rf_long_filtered$GPP_value, na.rm = TRUE)
y_range <- y_max - y_min
y_top   <- y_max + 0.30 * y_range   # more headroom for the label band

txt_size <- 6.5    # font size of the annotations
txt_gap  <- 0.13   # spacing between lines (fraction of y range)

plot_obj <- ggplot(rf_long_filtered, aes(x = total_dayl_hour, y = GPP_value)) +
  geom_point(
    aes(color = Variety, shape = DOP_category, size = Mean_VPD),
    alpha = 0.9
  ) +
  geom_smooth(
    method = "lm", formula = y ~ x,
    color = "black", se = FALSE, linewidth = 1.1
  ) +
  annotate("text", x = -Inf, y = y_top,                           label = label_dayl,
           parse = TRUE, hjust = -0.03, vjust = 1, size = txt_size) +
  annotate("text", x = -Inf, y = y_top - 1 * txt_gap * y_range,   label = label_vpd,
           parse = TRUE, hjust = -0.03, vjust = 1, size = txt_size) +
  annotate("text", x = -Inf, y = y_top - 2 * txt_gap * y_range,   label = label_dop,
           parse = TRUE, hjust = -0.03, vjust = 1, size = txt_size) +
  scale_y_continuous(limits = c(NA, y_top)) +
  scale_shape_manual(
    values = c("Early" = 16, "Mid" = 17, "Late" = 15),
    name = "Planting Group"
  ) +
  scale_size_continuous(range = c(2, 12), name = "Mean VPD (hPa)") +
  labs(
    x = "Cumulative Seasonal Daylength (hours)",
    y = expression("Cumulative Seasonal GPP (g C"~m^{-2}~"season"^{-1}*")"),
    color = "Variety"
  ) +
  theme_minimal(base_size = 20) +
  theme(
    axis.line = element_line(color = "black"),
    axis.ticks = element_line(color = "black"),
    panel.grid.major = element_line(color = "gray85"),
    panel.grid.minor = element_blank(),
    legend.key.width = unit(2, "lines")
  ) +
  guides(
    color = guide_legend(override.aes = list(size = 6)),
    shape = guide_legend(override.aes = list(size = 6))
  )

plot_obj

