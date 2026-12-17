# =============================================================================
# Script 02: Model Selection for BCI (sex-specific)
# Study:  Foraging ecology, reproductive state, and interannual
#         variation as drivers of body condition in a capital-breeding marine mammal
# Author: Duran et al.
# Description: Exhaustive model selection for BCI on the known-sex subset
#              (Adult F / Adult M / Cow, n = 95). Global model contains all
#              four main effects and all 2-way interactions EXCEPT
#              Year:Demo.class (empty 2020 x Adult F cell),
#              and dredge searches all valid subsets, ranked by AIC. 
# =============================================================================

library(tidyverse)
library(MuMIn)
library(mgcv)

rm(list = ls())
graphics.off()

options(na.action = "na.fail")   # required by dredge

# --- Load & prepare data ------------------------------------------------------
SRW <- read.csv("data/SRW_photogrammetry_isotopes.csv")

SRW_prep <- SRW %>%
  rename(Body.Condition = Body.Condition.BCI) %>%
  mutate(
    Sex        = as.factor(Sex),
    Year       = factor(Year, levels = c("2020", "2021", "2022")),
    Demo.class = as.factor(Demo.class),
    Rep.class  = as.factor(case_when(
      Rep.class == "Lactating" ~ "Cow",
      TRUE ~ Rep.class
    ))
  )
# =============================================================================
# REFERENCE MODEL: demographic-group (n = 164), 
# Broadest life-stage comparison; does not require known sex 
# Not part of the AIC search below.

demo_data <- SRW_prep %>% filter(!is.na(Body.Condition), !is.na(Rep.class))
m_demo_reference <- lm(Body.Condition ~ Rep.class, data = demo_data)
cat("Reference demographic-group model (n =", nobs(m_demo_reference), "):\n")
print(summary(m_demo_reference))

# =============================================================================
# MODEL SELECTION DATASET: known-sex adults + cows
sexed_data <- SRW_prep %>%
  filter(
    Demo.class %in% c("Adult F", "Adult M", "Cow"),
    !is.na(Body.Condition),
    !is.na(Year),
    !is.na(Total.length.m),
    !is.na(Julian.day)
  ) %>%
  droplevels()

cat("\nModel selection dataset (known-sex adults + cows): n =", nrow(sexed_data), "\n\n")
print(table(sexed_data$Year, sexed_data$Demo.class))

# --- Empty-cell note ----------------------------------------------------------
# (2020, Adult F) is empty, so Year:Demo.class is not fully estimable on this
# subset. It is excluded from the global model below 
# rather than allowed to alias a coefficient.
cell_counts <- sexed_data %>% count(Year, Demo.class, .drop = FALSE)
cat("\nYear x Demo.class cell counts:\n"); print(cell_counts)

# =============================================================================
# EXHAUSTIVE MODEL SELECTION (lm)
# Global model: 4 main effects + all 2-way interactions EXCEPT Year:Demo.class.
# dredge enforces marginality (an interaction appears only with both its main
# effects), so this yields every valid subset.
global_lm <- lm(
  Body.Condition ~
    Year + Demo.class + Total.length.m + Julian.day +
    Year:Total.length.m + Year:Julian.day +
    Demo.class:Total.length.m + Demo.class:Julian.day +
    Total.length.m:Julian.day,
  data = sexed_data
)

cat("\nGLOBAL MODEL\n")
print(summary(global_lm))

# Sanity check: with Year:Demo.class removed there should be no aliased terms
cat("\nAliased (NA) coefficients in global model:\n")
aliased <- names(which(is.na(coef(global_lm))))
if (length(aliased) > 0) print(aliased) else cat("none\n")

# --- Run exhaustive dredge ----------------------------------------------------
dredge_lm <- dredge(global_lm, rank = "AIC", trace = FALSE)

cat("\nEXHAUSTIVE MODEL SELECTION (ranked by AIC)\n")
print(dredge_lm, abbrev.names = FALSE)

# =============================================================================
# TABLE S1: full candidate set (Formula, df, delta AIC, Adj R2)
all_models <- get.models(dredge_lm, subset = TRUE)

table_S1 <- imap_dfr(all_models, function(m, id) {
  tibble(
    Formula = gsub(" \\+ 1$", "", paste(deparse(formula(m), width.cutoff = 500), collapse = " ")),
    df      = attr(logLik(m), "df"),
    AIC     = AIC(m),
    Adj_R2  = round(summary(m)$adj.r.squared, 3)
  )
}) %>%
  arrange(AIC) %>%
  mutate(Delta_AIC = round(AIC - min(AIC), 2)) %>%
  select(Formula, df, Delta_AIC, Adj_R2)

cat("\nTABLE S1: candidate models (sex-specific, n =", nrow(sexed_data), ")\n")
print(table_S1, n = Inf, width = Inf)
# write.csv(table_S1, "TableS1_model_selection.csv", row.names = FALSE)

# --- Best model ----------------------------------------------
best_lm <- get.models(dredge_lm, subset = 1)[[1]]
cat("\nBEST MODEL\n")
print(formula(best_lm))
print(summary(best_lm))


