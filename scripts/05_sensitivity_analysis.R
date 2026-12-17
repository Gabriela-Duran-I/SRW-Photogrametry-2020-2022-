# =============================================================================
# Sensitivity analysis for measurement uncertainties
# Code by Fredrik Christiansen (f.christiansen@ecos.au.dk; f.christiansen@live.se)
# Adapted for NZ SRW BCI manuscript by G. Duran
## Error sources:
#   - Body length error (from scaling)
#   - Picture quality = individual error during measurements
# For each of `boot` iterations: resample length and width measurements with
# error, recompute body volume and BCI, refit the two study models, and store
# the coefficients. Compares the resulting coefficient/p-value distributions
# against the coefficients from the real (unperturbed) data.
# =============================================================================

library(dplyr)

# --- Load and prepare data ----------------------------------------------------

SRW <- read.csv("data/SRW_data_BC.csv")

SRW <- SRW %>%
  mutate(
    Rep.class  = case_when(Rep.class == "Lactating" ~ "Cow", TRUE ~ Rep.class),
    Sex        = as.factor(Sex),
    Year       = as.factor(Year),
    Rep.class  = as.factor(Rep.class),
    Demo.class = as.factor(Demo.class)
  )

SRW$Year       <- relevel(SRW$Year,       ref = "2020")
SRW$Demo.class <- relevel(SRW$Demo.class, ref = "Adult F")

# Widths measured directly (5-85%); 90% and 95% are interpolated downstream
widths_meas <- seq(5, 85, 5)
widths_all  <- seq(5, 95, 5)   # includes interpolated 90/95, for the initial rel columns

# Relative width (width as a proportion of that whale's own length)
for (w in widths_all) {
  col     <- paste0("Width.", w, ".proc.m")
  rel_col <- paste0("Width.", w, ".proc.rel")
  SRW[[rel_col]] <- SRW[[col]] / SRW$Total.length.m
}

# --- Output storage -------------------------------------------------------------

boot <- 1000
set.seed(123)   # reproducible bootstrap (Supplementary Figs S1-S2)

# Model 1: Rep.class (demographic-group model)
store.demo <- data.frame(
  calf_coef = rep(NA, boot), calf_p = rep(NA, boot),
  cow_coef  = rep(NA, boot), cow_p  = rep(NA, boot),
  juv_coef  = rep(NA, boot), juv_p  = rep(NA, boot)
)

# Model 2: Year + Demo.class (final selected model)
store.final <- data.frame(
  year2021_coef = rep(NA, boot), year2021_p = rep(NA, boot),
  year2022_coef = rep(NA, boot), year2022_p = rep(NA, boot),
  adultM_coef   = rep(NA, boot), adultM_p   = rep(NA, boot),
  cow_coef      = rep(NA, boot), cow_p      = rep(NA, boot)
)

# --- Bootstrap loop ---------------------------------------------------------

for (f in 1:boot) {
  
  Data1 <- SRW[!is.na(SRW$Total.length.m), ]
  
  # --- Body length error (from scaling) ----------------------------------
  Data1$Total.length.m.new <- Data1$Total.length.m +
    (sample(c(-1, 1), size = nrow(Data1), replace = TRUE) *
       rnorm(n = nrow(Data1), mean = 0.023331375, sd = 0.224456151))
  
  for (w in widths_all) {
    rel_col <- paste0("Width.", w, ".proc.rel")
    new_col <- paste0("Width.", w, ".proc.m.new")
    Data1[[new_col]] <- Data1[[rel_col]] * Data1$Total.length.m.new
  }
  
  # --- Picture quality errors ---------------------------------------------
  Data1$COV.width <- NA
  Data1$COV.width[Data1$Width.measurability == 1] <- 0.021067
  Data1$COV.width[Data1$Width.measurability == 2] <- 0.0231
  Data1$COV.width[Data1$Width.measurability == 3] <- 0.031213
  
  Data1$COV.length <- NA
  Data1$COV.length[Data1$Length.measurability == 1] <- 0.0030350
  Data1$COV.length[Data1$Length.measurability == 2] <- 0.0037933
  Data1$COV.length[Data1$Length.measurability == 3] <- 0.006783
  
  # New length/width values: random draw with mean = original value,
  # sd = COV * original value
  Data1$Total.length.m.new2 <- rnorm(
    n = nrow(Data1),
    mean = Data1$Total.length.m.new,
    sd   = Data1$Total.length.m.new * Data1$COV.length
  )
  
  for (w in widths_meas) {
    new_col  <- paste0("Width.", w, ".proc.m.new")
    new2_col <- paste0("Width.", w, ".proc.m.new2")
    Data1[[new2_col]] <- rnorm(
      n = nrow(Data1),
      mean = Data1[[new_col]],
      sd   = Data1[[new_col]] * Data1$COV.width
    )
  }
  
  # --- Re-calculate relative body width (5-85%) ----------------------------
  for (w in widths_meas) {
    new2_col <- paste0("Width.", w, ".proc.m.new2")
    rel_col  <- paste0("Width.", w, ".proc.rel")
    Data1[[rel_col]] <- Data1[[new2_col]] / Data1$Total.length.m.new2
  }
  
  # --- Re-calculate body volume (segmented elliptical model) ---------------
  # Average height-width ratios for SRWs (Christiansen et al. 2019)
  HW.ratios <- c(0.87, 0.94, 0.95, 0.90, 0.85, 0.87, 0.90, 0.96,
                 1.01, 1.05, 1.09, 1.14, 1.21, 1.32, 1.48, 1.72, 1.93)
  
  for (i in 1:nrow(Data1)) {
    temp.widths  <- Data1[i, which(colnames(Data1) == "Width.5.proc.m.new2"):
                            which(colnames(Data1) == "Width.85.proc.m.new2")]
    temp.heights <- temp.widths * HW.ratios
    colnames(temp.heights) <- paste0("Height.", widths_meas, ".proc.m.new2")
    if (i == 1) temp.output <- temp.heights else temp.output <- rbind(temp.output, temp.heights)
  }
  Data1 <- cbind(Data1, temp.output)
  
  # Terminal points: 0% and 100% are zero width/height; 90% and 95% are
  # linearly interpolated from 85% down to the fluke notch
  Data1$Width.0.proc.m.new2    <- 0
  Data1$Height.0.proc.m.new2   <- 0
  Data1$Width.100.proc.m.new2  <- 0
  Data1$Height.100.proc.m.new2 <- 0
  Data1$Width.90.proc.m.new2   <- Data1$Width.85.proc.m.new2  - (1 * (Data1$Width.85.proc.m.new2  / 3))
  Data1$Width.95.proc.m.new2   <- Data1$Width.85.proc.m.new2  - (2 * (Data1$Width.85.proc.m.new2  / 3))
  Data1$Height.90.proc.m.new2  <- Data1$Height.85.proc.m.new2 - (1 * (Data1$Height.85.proc.m.new2 / 3))
  Data1$Height.95.proc.m.new2  <- Data1$Height.85.proc.m.new2 - (2 * (Data1$Height.85.proc.m.new2 / 3))
  
  Data2 <- Data1[, c(
    which(colnames(Data1) == "Width.0.proc.m.new2"),
    which(colnames(Data1) == "Width.5.proc.m.new2"):which(colnames(Data1) == "Width.85.proc.m.new2"),
    which(colnames(Data1) == "Width.90.proc.m.new2"),
    which(colnames(Data1) == "Width.95.proc.m.new2"),
    which(colnames(Data1) == "Width.100.proc.m.new2"),
    which(colnames(Data1) == "Height.0.proc.m.new2"),
    which(colnames(Data1) == "Height.5.proc.m.new2"):which(colnames(Data1) == "Height.85.proc.m.new2"),
    which(colnames(Data1) == "Height.90.proc.m.new2"),
    which(colnames(Data1) == "Height.95.proc.m.new2"),
    which(colnames(Data1) == "Height.100.proc.m.new2"),
    which(colnames(Data1) == "Total.length.m.new2")
  )]
  
  Width.col.start  <- which(colnames(Data2) == "Width.0.proc.m.new2")
  Height.col.start <- which(colnames(Data2) == "Height.0.proc.m.new2")
  
  Data2$Volume.m3 <- NA
  Data2$Total.length.m.new2[Data2$Total.length.m.new2 == 0] <- NA
  
  for (i in 1:nrow(Data2)) {
    if (is.na(Data2$Total.length.m.new2[i]) | is.na(Data2$Width.50.proc.m.new2[i])) {
      Data2$Volume.m3[i] <- NA
    } else {
      Store1 <- numeric(length(seq(0, 100, 5)) - 1)
      for (j in seq_along(Store1)) {
        f.ellipse <- function(x) {
          (Data2[i, Width.col.start + (j - 1)] +
             ((Data2[i, Width.col.start + j] - Data2[i, Width.col.start + (j - 1)]) * x)) / 2 *
            (Data2[i, Height.col.start + (j - 1)] +
               ((Data2[i, Height.col.start + j] - Data2[i, Height.col.start + (j - 1)]) * x)) / 2 * pi
        }
        Store1[j] <- integrate(f.ellipse, lower = 0, upper = 1)$value * Data2$Total.length.m.new2[i] * 0.05
      }
      Data2$Volume.m3[i] <- sum(Store1)
    }
  }
  Data1$Volume.m3 <- Data2$Volume.m3
  
  # --- Re-calculate body condition -----------------------------------------
  # Expected volume from the Australian SRW baseline (Christiansen et al. 2022)
  Data1$Body.Condition <- (Data1$Volume.m3 - exp(-4.115 + 3.016 * log(Data1$Total.length.m.new2))) /
    exp(-4.115 + 3.016 * log(Data1$Total.length.m.new2))
  
  # --- Re-fit study models and store coefficients ---------------------------
  
  # Model 1: Rep.class
  lm_bci_demo_temp <- lm(Body.Condition ~ Rep.class, data = Data1)
  coef_table1 <- summary(lm_bci_demo_temp)$coefficients
  
  store.demo$calf_coef[f] <- coef_table1["Rep.classCalf", 1]
  store.demo$calf_p[f]    <- coef_table1["Rep.classCalf", 4]
  store.demo$cow_coef[f]  <- coef_table1["Rep.classCow", 1]
  store.demo$cow_p[f]     <- coef_table1["Rep.classCow", 4]
  store.demo$juv_coef[f]  <- coef_table1["Rep.classJuvenile", 1]
  store.demo$juv_p[f]     <- coef_table1["Rep.classJuvenile", 4]
  
  # Model 2: Year + Demo.class
  sexed_temp <- Data1 %>%
    filter(Demo.class %in% c("Adult F", "Adult M", "Cow"), !is.na(Body.Condition), !is.na(Year)) %>%
    droplevels()
  
  lm_final_temp <- lm(Body.Condition ~ Year + Demo.class, data = sexed_temp)
  coef_table2 <- summary(lm_final_temp)$coefficients
  
  if ("Year2021" %in% rownames(coef_table2)) {
    store.final$year2021_coef[f] <- coef_table2["Year2021", 1]
    store.final$year2021_p[f]    <- coef_table2["Year2021", 4]
  }
  if ("Year2022" %in% rownames(coef_table2)) {
    store.final$year2022_coef[f] <- coef_table2["Year2022", 1]
    store.final$year2022_p[f]    <- coef_table2["Year2022", 4]
  }
  if ("Demo.classAdult M" %in% rownames(coef_table2)) {
    store.final$adultM_coef[f] <- coef_table2["Demo.classAdult M", 1]
    store.final$adultM_p[f]    <- coef_table2["Demo.classAdult M", 4]
  }
  if ("Demo.classCow" %in% rownames(coef_table2)) {
    store.final$cow_coef[f] <- coef_table2["Demo.classCow", 1]
    store.final$cow_p[f]    <- coef_table2["Demo.classCow", 4]
  }
}

# =============================================================================
# Inspect bootstrap output against the real (unperturbed) model fits
# =============================================================================

lm_real_demo <- lm(Body.Condition ~ Rep.class, data = SRW)

sexed_real <- SRW %>%
  filter(Demo.class %in% c("Adult F", "Adult M", "Cow"), !is.na(Body.Condition), !is.na(Year)) %>%
  droplevels()

lm_real_final <- lm(Body.Condition ~ Year + Demo.class, data = sexed_real)

summary(lm_real_demo)
summary(lm_real_final)

coef_real1 <- summary(lm_real_demo)$coefficients
coef_real2 <- summary(lm_real_final)$coefficients

# Reusable styled histogram so every panel looks identical without repeating
# the same styling arguments 8+ times
styled_hist <- function(x, real_val, main, xlab) {
  hist(x,
       main = main, xlab = xlab, ylab = "Frequency",
       col = "grey85", border = "grey30",
       cex.main = 1.3, cex.lab = 1.15, cex.axis = 1,
       las = 1)
  box()
  abline(v = real_val, col = "#B2182B", lwd = 2.5, lty = 2)
}

# --- Figure S_A: demographic-group model (Rep.class) -------------------------

x11()
tiff("FigureS_sensitivity_demographic.tiff", width = 16, height = 20,
     units = "cm", res = 600, compression = "lzw")
par(mfrow = c(3, 2), mar = c(4, 4, 3, 1), oma = c(0, 0, 2, 0))

styled_hist(store.demo$calf_coef, coef_real1["Rep.classCalf", 1], "Calf vs Adult", "Coefficient")
styled_hist(store.demo$calf_p,    coef_real1["Rep.classCalf", 4], "Calf vs Adult p-value", "p-value")

styled_hist(store.demo$cow_coef, coef_real1["Rep.classCow", 1], "Cow vs Adult", "Coefficient")
styled_hist(store.demo$cow_p,    coef_real1["Rep.classCow", 4], "Cow vs Adult p-value", "p-value")

styled_hist(store.demo$juv_coef, coef_real1["Rep.classJuvenile", 1], "Juvenile vs Adult", "Coefficient")
styled_hist(store.demo$juv_p,    coef_real1["Rep.classJuvenile", 4], "Juvenile vs Adult p-value", "p-value")

mtext("Bootstrap sensitivity analysis: demographic-group model", outer = TRUE, cex = 1.1, font = 2)
dev.off()

# --- Figure S_B: final model (Year + Demo.class) ------------------------------
x11()
tiff("FigureS_sensitivity_final.tiff", width = 16, height = 26,
     units = "cm", res = 600, compression = "lzw")
par(mfrow = c(4, 2), mar = c(4, 4, 3, 1), oma = c(0, 0, 2, 0))

styled_hist(store.final$year2021_coef, coef_real2["Year2021", 1], "Year 2021", "Coefficient")
styled_hist(store.final$year2021_p,    coef_real2["Year2021", 4], "Year 2021 p-value", "p-value")

styled_hist(store.final$year2022_coef, coef_real2["Year2022", 1], "Year 2022", "Coefficient")
styled_hist(store.final$year2022_p,    coef_real2["Year2022", 4], "Year 2022 p-value", "p-value")

styled_hist(store.final$adultM_coef, coef_real2["Demo.classAdult M", 1], "Adult M vs Adult F", "Coefficient")
styled_hist(store.final$adultM_p,    coef_real2["Demo.classAdult M", 4], "Adult M p-value", "p-value")

styled_hist(store.final$cow_coef, coef_real2["Demo.classCow", 1], "Cow vs Adult F", "Coefficient")
styled_hist(store.final$cow_p,    coef_real2["Demo.classCow", 4], "Cow p-value", "p-value")

mtext("Bootstrap sensitivity analysis: final BCI model (Year + Reproductive class)", outer = TRUE, cex = 0.9, font = 2)
dev.off()

