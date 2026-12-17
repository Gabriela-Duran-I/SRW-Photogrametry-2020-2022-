# =============================================================================
# Script 01: Body Condition Index (BCI) Calculation
# Code by Fredrik Christiansen (f.christiansen@ecos.au.dk; f.christiansen@live.se)
# Adapted for NZ SRW BCI manuscript by G. Duran
# Description: Takes raw drone photogrammetry measurements, converts pixel
#              widths to metres, calculates body volume using a segmented
#              elliptical model, and computes BCI as the proportional
#              deviation from expected body volume for a given length.
# Input:  data/SRW_photogrammetry_isotopes.csv
#         (raw pixel measurements and scale conversions required;
#          the archived CSV contains pre-calculated outputs from this script)
# Output: Adds Volume.m3, Weight.kg, Standardized.Volume, Expected.Volume,
#         and Body.Condition columns — saved to data/SRW_data_BC.csv
# =============================================================================

library(readxl)
library(dplyr)
library(tidyr)

rm(list = ls())
graphics.off()

# --- Load data ---------------------------------------------------------------
# Set your working directory to the root of this archive before running
df <- read.csv("data/SRW_photogrammetry_isotopes.csv")

# --- Convert pixel widths to metres ------------------------------------------
# Widths in pixels multiplied by Boat_ScaleConversion (boat length in m / pixels)
df <- df %>%
  mutate(
    Width.5.proc.m  = Width.5.proc.pix  * Boat_ScaleConversion,
    Width.10.proc.m = Width.10.proc.pix * Boat_ScaleConversion,
    Width.15.proc.m = Width.15.proc.pix * Boat_ScaleConversion,
    Width.20.proc.m = Width.20.proc.pix * Boat_ScaleConversion,
    Width.25.proc.m = Width.25.proc.pix * Boat_ScaleConversion,
    Width.30.proc.m = Width.30.proc.pix * Boat_ScaleConversion,
    Width.35.proc.m = Width.35.proc.pix * Boat_ScaleConversion,
    Width.40.proc.m = Width.40.proc.pix * Boat_ScaleConversion,
    Width.45.proc.m = Width.45.proc.pix * Boat_ScaleConversion,
    Width.50.proc.m = Width.50.proc.pix * Boat_ScaleConversion,
    Width.55.proc.m = Width.55.proc.pix * Boat_ScaleConversion,
    Width.60.proc.m = Width.60.proc.pix * Boat_ScaleConversion,
    Width.65.proc.m = Width.65.proc.pix * Boat_ScaleConversion,
    Width.70.proc.m = Width.70.proc.pix * Boat_ScaleConversion,
    Width.75.proc.m = Width.75.proc.pix * Boat_ScaleConversion,
    Width.80.proc.m = Width.80.proc.pix * Boat_ScaleConversion,
    Width.85.proc.m = Width.85.proc.pix * Boat_ScaleConversion
  )

# --- Height-width ratios -----------------------------------------------------
# Ratios from Christiansen et al. (2019), at 5% body length intervals (5-85%)
HW.ratios <- c(0.87, 0.94, 0.95, 0.90, 0.85, 0.87, 0.90, 0.96,
               1.01, 1.05, 1.09, 1.14, 1.21, 1.32, 1.48, 1.72, 1.93)

HW.ratios.df <- data.frame(
  Measurement.site = seq(5, 85, 5),
  Ratio = HW.ratios
)

calculate_heights <- function(widths) {
  return(widths * HW.ratios)
}

width_cols  <- grep("Width\\.\\d+\\.proc\\.m$", names(df), value = TRUE)
height_cols <- gsub("Width", "Height", width_cols)

df <- df %>%
  rowwise() %>%
  mutate(heights = list(calculate_heights(c_across(all_of(width_cols))))) %>%
  ungroup()

for (i in seq_along(height_cols)) {
  df[[height_cols[i]]] <- sapply(df$heights, `[`, i)
}
df$heights <- NULL

# --- Interpolate terminal widths and heights ---------------------------------
# 0% and 100% set to 0; 90% and 95% linearly interpolated from 85%
df <- df %>%
  mutate(
    Width.0.proc.m    = 0,
    Height.0.proc.m   = 0,
    Width.100.proc.m  = 0,
    Height.100.proc.m = 0,
    Width.90.proc.m   = Width.85.proc.m  * (2/3),
    Width.95.proc.m   = Width.85.proc.m  * (1/3),
    Height.90.proc.m  = Height.85.proc.m * (2/3),
    Height.95.proc.m  = Height.85.proc.m * (1/3)
  )

# --- Calculate body volume ---------------------------------------------------
# Segmented elliptical model (Christiansen et al. 2019)
# Each segment treated as a truncated elliptical cone integrated along its length
calculate_segment_volume <- function(w1, w2, h1, h2, length_fraction) {
  if (any(is.na(c(w1, w2, h1, h2)))) return(NA)
  f.ellipse <- function(x) {
    (w1 + (w2 - w1) * x) / 2 * (h1 + (h2 - h1) * x) / 2 * pi
  }
  tryCatch({
    integrate(f.ellipse, lower = 0, upper = 1)$value * length_fraction
  }, error = function(e) NA)
}

df <- df %>%
  rowwise() %>%
  mutate(
    Volume.m3 = sum(
      mapply(
        calculate_segment_volume,
        c_across(starts_with("Width")  & ends_with(".proc.m"))[1:20],
        c_across(starts_with("Width")  & ends_with(".proc.m"))[2:21],
        c_across(starts_with("Height") & ends_with(".proc.m"))[1:20],
        c_across(starts_with("Height") & ends_with(".proc.m"))[2:21],
        Total.length.m * 0.05,
        SIMPLIFY = TRUE, USE.NAMES = FALSE
      ),
      na.rm = TRUE
    ),
    Weight.kg = Volume.m3 * 754.6282   # whale tissue density (kg/m3)
  ) %>%
  ungroup()

# Remove reference boat images
df <- df %>% filter(Rep.class != "RIB")

# --- Standardise volume and calculate BCI ------------------------------------
df <- df %>%
  mutate(
    Standardized.Volume = Volume.m3 / Total.length.m,
    Standardized.Weight = Weight.kg / Total.length.m,
    # Expected volume from Australian SRW baseline (Christiansen et al. 2022)
    Expected.Volume = exp(-4.115 + 3.016 * log(Total.length.m)),
    Body.Condition  = (Volume.m3 - Expected.Volume) / Expected.Volume
  )

# --- Save output -------------------------------------------------------------
write.csv(df, "data/SRW_data_BC.csv", row.names = FALSE)
