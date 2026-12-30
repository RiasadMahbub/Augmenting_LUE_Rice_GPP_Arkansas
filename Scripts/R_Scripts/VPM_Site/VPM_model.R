library(dplyr)

# ---- EVI-based fAPAR calculation ----
calculate_fapar_evi <- function(evi) {
  return(1.25 * (evi - 0.1))  # Standard EVI to fAPAR conversion
}

# ---- VPM scalar functions ----
calculate_Ts <- function(T, Tmin, Tmax, Topt) {
  Ts <- ((T - Tmin) * (T - Tmax)) / (((T - Tmin) * (T - Tmax)) - (T - Topt)^2)
  return(Ts)
}

calculate_GPP <- function(Ts, LUEmax, Ws, PAR, FPAR) {
  GPP <- Ts * Ws * PAR * FPAR * LUEmax * 12.011
  return(GPP)
}

# ---- Constants ----
Tmin <- -1 
Tmax <- 48 
Topt <- 30.02
LUEmax <- 0.060

# rf_data <- rf_data %>%
#   select(-any_of(c("LSWI", "EVI"))) %>%
#   left_join(
#     joined_df %>% select(siteyear, LSWI, EVI),
#     by = "siteyear"
#   )
# ---- Step 1: Compute LSWImax per siteyear ----
LSWImax_df <- rf_data %>%
  group_by(siteyear) %>%
  summarise(LSWImax = max(LSWI, na.rm = TRUE), .groups = "drop")

# ---- Step 2: Join LSWImax into main data ----
rf_data <- rf_data %>%
  left_join(LSWImax_df, by = "siteyear")

# ---- Step 3: Calculate fAPAR from EVI ----
rf_data <- rf_data %>%
  mutate(fAPAR_evi = calculate_fapar_evi(EVI))

# ---- Step 4: Extract required variables ----
T      <- rf_data$Tair_site
PAR    <- rf_data$PAR_site
FPAR   <- rf_data$fAPAR
LSWI   <- rf_data$LSWI
LSWImax <- rf_data$LSWImax

# ---- Step 5: Calculate Ts, Ws, and GPP ----
Ts <- calculate_Ts(T, Tmin, Tmax, Topt)
Ws <- (1 + LSWI) / (1 + LSWImax)
GPPpredictedVPM_EVI <- calculate_GPP(Ts, LUEmax, Ws, PAR, FPAR)

# ---- Step 6: Store in dataframe ----
rf_data$GPPpredictedVPM_EVI <- GPPpredictedVPM_EVI


range(rf_data$GPP_site)
range(rf_data$GPPpredictedVPM)
head(rf_data[order(-rf_data$GPPpredictedVPM_EVI), ], 200)

# First add all calculated variables to the dataframe
rf_data <- rf_data %>%
  mutate(
    Ts = Ts,
    Ws = Ws,
    PAR = PAR,
    FPAR = FPAR
  )

# Now select all relevant columns
rf_data %>%
  select(
    siteyear,
    LSWI, LSWImax,
    EVI, fAPAR_evi,
    Tair_site, 
    PAR_site, 
    Ts, Ws,
    GPP_site,
    GPPpredictedVPM_EVI
  ) %>%
  arrange(desc(GPPpredictedVPM_EVI)) %>%
  head(200)

hist(rf_data$GPPpredictedVPM_EVI)



# ======================================================================
# SECTION 2: VPM GPP Calculation Using Provided fAPAR Values (rf_data$fAPAR)
# ======================================================================

# ---- Step 1: Extract required variables ----
T       <- rf_data$Tair_site
PAR     <- rf_data$PAR_site
FPAR    <- rf_data$fAPAR  # using direct fAPAR from dataset
LSWI    <- rf_data$LSWI
LSWImax <- rf_data$LSWImax

# ---- Step 2: Calculate Ts, Ws, and GPP ----
Ts <- calculate_Ts(T, Tmin, Tmax, Topt)
Ws <- (1 + LSWI) / (1 + LSWImax)
GPPpredictedVPM <- calculate_GPP(Ts, LUEmax, Ws, PAR, FPAR)

# ---- Step 3: Store in dataframe ----
rf_data$GPPpredictedVPM <- GPPpredictedVPM

# ---- Step 4: Add calculated variables for direct fAPAR version ----
rf_data <- rf_data %>%
  mutate(
    Ts = Ts,
    Ws = Ws
  )

# ---- Step 5: View results ----
rf_data %>%
  select(
    siteyear,
    LSWI, LSWImax,
    EVI, fAPAR,
    Tair_site, 
    PAR_site, 
    Ts, Ws,
    GPP_site,
    GPPpredictedVPM,
    GPPpredictedVPM_EVI
  ) %>%
  arrange(desc(GPPpredictedVPM)) %>%
  head(200)
summary(rf_data$GPPpredictedVPM)
summary(rf_data$GPPpredictedVPM_EVI)
hist(rf_data$fAPAR)
hist(rf_data$fAPAR_evi)

hist(rf_data$GPPpredictedVPM)
hist(rf_data$Tair_site)
hist(rf_data$LSWI)
hist(rf_data$fAPAR)
plot(rf_data$GPP_site, rf_data$GPPpredictedVPM)

cat("Starting dataframe: rf_data | Rows:", nrow(rf_data), "| Columns:", ncol(rf_data), "\n")
cat("Final dataframe: rf_data | Rows:", nrow(rf_data), "| Columns:", ncol(rf_data), "\n")


vpm_perf <- function(obs, sim) {
  ok <- complete.cases(obs, sim); obs <- obs[ok]; sim <- sim[ok]
  data.frame(n = length(obs),
             R2  = cor(obs, sim)^2,
             MAE = mean(abs(sim - obs)),
             MBE = mean(sim - obs),
             NSE = 1 - sum((obs - sim)^2) / sum((obs - mean(obs))^2))
}

# 1) performance with the script's constants (all rows of rf_data)
rbind(LAI_based = vpm_perf(rf_data$GPP_site, rf_data$GPPpredictedVPM),
      EVI_based = vpm_perf(rf_data$GPP_site, rf_data$GPPpredictedVPM_EVI))

# 2) recalibrate LUEmax on the 13 train/val site-seasons, evaluate on the 3 test site-seasons
cv_pool <- c(original_train_siteyears, original_val_siteyears)
test_sy <- original_test_siteyears

unit_gpp <- calculate_Ts(rf_data$Tair_site, Tmin, Tmax, Topt) *
  ((1 + rf_data$LSWI) / (1 + rf_data$LSWImax)) *
  rf_data$PAR_site * rf_data$fAPAR * 12.011          # GPP per unit LUEmax

ok  <- rf_data$siteyear %in% cv_pool & complete.cases(unit_gpp, rf_data$GPP_site)
LUEmax_cal <- sum(unit_gpp[ok] * rf_data$GPP_site[ok]) / sum(unit_gpp[ok]^2)
LUEmax_cal                                                      # expect about 0.038

te <- rf_data$siteyear %in% test_sy
rbind(literature_0.060 = vpm_perf(rf_data$GPP_site[te], 0.060      * unit_gpp[te]),
      recalibrated     = vpm_perf(rf_data$GPP_site[te], LUEmax_cal * unit_gpp[te]))


# ============================================================
# SAVE / LOAD DATAFRAMES TO PREVENT LOSING PROGRESS AFTER A CRASH
# # ============================================================
# SAVE DATAFRAMES IF NOT ALREADY SAVED
# LOAD ONLY IF NOT ALREADY IN MEMORY
# ============================================================

saved_dir <- "C:/Users/rbmahbub/Documents/RProjects/GapfillingOtherRiceSites/Data/SavedDataframes"

if (!dir.exists(saved_dir)) {
  dir.create(saved_dir, recursive = TRUE)
}

# ------------------------------------------------------------
# 1. rf_data
# ------------------------------------------------------------

rf_file <- file.path(saved_dir, "rf_data.rds")

if (exists("rf_data", inherits = TRUE)) {
  
  if (!file.exists(rf_file)) {
    saveRDS(rf_data, rf_file)
    message("Saved rf_data for future use.")
  } else {
    message("rf_data already saved. No loading or overwriting.")
  }
  
} else if (file.exists(rf_file)) {
  
  rf_data <- readRDS(rf_file)
  message("Loaded saved rf_data: ", nrow(rf_data), " rows")
  
} else {
  message("rf_data is not in memory or saved. Generate it first.")
}

# ------------------------------------------------------------
# 2. joined_df
# ------------------------------------------------------------

joined_file <- file.path(saved_dir, "joined_df.rds")

if (exists("joined_df", inherits = TRUE)) {
  
  if (!file.exists(joined_file)) {
    saveRDS(joined_df, joined_file)
    message("Saved joined_df for future use.")
  } else {
    message("joined_df already saved. No loading or overwriting.")
  }
  
} else if (file.exists(joined_file)) {
  
  joined_df <- readRDS(joined_file)
  message("Loaded saved joined_df: ", nrow(joined_df), " rows")
  
} else {
  message("joined_df is not in memory or saved. Generate it first.")
}

# ------------------------------------------------------------
# 3. PREPARE rf_data COLUMNS IF AVAILABLE
# ------------------------------------------------------------

if (exists("rf_data", inherits = TRUE)) {
  
  numeric_cols <- c(
    "GPP_site",
    "GPP_predicted",
    "VPD_site",
    "rH_site",
    "Tair_site",
    "GPPpredictedVPM_EVI",
    "GPP_predicted_VI"
  )
  
  for (col in numeric_cols) {
    if (col %in% names(rf_data)) {
      rf_data[[col]] <- as.numeric(as.character(rf_data[[col]]))
    }
  }
  
  # Calculate predicted GPP only if the column is missing
  if (!"GPP_predicted_VI" %in% names(rf_data)) {
    
    if (exists("summary_results_df", inherits = TRUE) &&
        all(c("IAVI", "PAR_site") %in% names(rf_data))) {
      
      intercept <- as.numeric(
        as.character(summary_results_df$Final_Intercept[1])
      )
      
      slope <- as.numeric(
        as.character(summary_results_df$Final_VI_PAR_Slope[1])
      )
      
      rf_data$GPP_predicted_VI <-
        intercept + slope * (rf_data$IAVI * rf_data$PAR_site)
      
      message("Calculated GPP_predicted_VI.")
      
    } else {
      message("Cannot calculate GPP_predicted_VI: required inputs unavailable.")
    }
  }
}

message("Data save/load check complete.")
