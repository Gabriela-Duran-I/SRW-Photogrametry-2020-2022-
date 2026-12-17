# =============================================================================
# Script 03: Descriptive Statistics and Statistical Models
# Study:  Foraging ecology, reproductive state, and interannual 
#         variation as drivers of body condition in a capital-breeding marine mammal
# Author: Duran et al.
# Description: Produces the best supported model and figure associated.
# =============================================================================

library(tidyverse)
library(car)
library(broom)
library(emmeans)
library(ggplot2)

rm(list = ls())
graphics.off()

# --- Load data ---------------------------------------------------------------
SRW <- read.csv("data/SRW_photogrammetry_isotopes.csv")

SRW_BC_filtered <- SRW %>%
  select(Year, Month, Julian.day, Rep.class, Demo.class, Sex, D13C, D15N,
         Total.length.m, Volume.m3, Standardized.Volume, Body.Condition.BCI) %>%
  rename(Body.Condition = Body.Condition.BCI) %>%
  mutate(
    Rep.class = case_when(
      Rep.class == "Lactating" ~ "Cow",
      TRUE ~ Rep.class
    ),
    Sex        = as.factor(Sex),
    Year       = as.factor(Year),
    Rep.class  = as.factor(Rep.class),
    Demo.class = as.factor(Demo.class)
  )

# --- Sample size summary -----------------------------------------------------
summary_table <- SRW_BC_filtered %>%
  group_by(Rep.class, Year, Sex) %>%
  summarise(Count = n(), .groups = "drop")
print(summary_table, n = Inf)

# --- Summary statistics function ---------------------------------------------
summary_stat <- function(x) {
  sprintf("%.2f \u00b1 %.2f\n(%.2f to %.2f)",
          mean(x, na.rm = TRUE), sd(x, na.rm = TRUE),
          min(x, na.rm = TRUE),  max(x, na.rm = TRUE))
}

summary_by_democlass <- SRW_BC_filtered %>%
  group_by(Demo.class) %>%
  summarise(Count = n(), BodyCondition = summary_stat(Body.Condition), .groups = "drop")
print(summary_by_democlass)

summary_by_year <- SRW_BC_filtered %>%
  group_by(Year) %>%
  summarise(Count = n(), BodyCondition = summary_stat(Body.Condition), .groups = "drop")
print(summary_by_year)

summary_by_year_democlass <- SRW_BC_filtered %>%
  group_by(Year, Demo.class) %>%
  summarise(Count = n(), BodyCondition = summary_stat(Body.Condition), .groups = "drop")
print(summary_by_year_democlass, n = Inf, width = Inf)

# --- Normality and variance checks --------------------------------------------
shapiro.test(SRW_BC_filtered$Body.Condition)
leveneTest(Body.Condition ~ Rep.class, data = SRW_BC_filtered)

# =============================================================================
# MODEL 1: Demographic-group model (n = 164)
# =============================================================================
lm_bci_demo <- lm(Body.Condition ~ Rep.class, data = SRW_BC_filtered)
summary(lm_bci_demo)

# =============================================================================
# MODEL 2: Final selected model for reproductive class x interannual variation
# Body.Condition ~ Year + Demo.class (additive, sex-specific), n = 95
# Selected via AIC comparison
# =============================================================================

sexed_data <- SRW_BC_filtered %>%
  filter(
    Demo.class %in% c("Adult F", "Adult M", "Cow"),
    !is.na(Body.Condition), !is.na(Year)
  ) %>%
  droplevels()

cat("Final model dataset: n =", nrow(sexed_data), "\n")
print(table(sexed_data$Year, sexed_data$Demo.class))

lm_final <- lm(Body.Condition ~ Year + Demo.class, data = sexed_data)
summary(lm_final)

# --- Post-hoc: pairwise year contrasts within each class, Tukey-adjusted -----
emm_final <- emmeans(lm_final, pairwise ~ Year | Demo.class)
print(emm_final)

# Also report the class contrast marginalized over year, for the abstract's
# "adult males lower than cows" claim 
emm_class <- emmeans(lm_final, pairwise ~ Demo.class)
print(emm_class)

# =============================================================================
# FIGURE 3: BCI by group, faceted by year + Overall panel
# =============================================================================

# Rep.class/Sex to build the display grouping (Juvenile, Adult M, Adult F, Cow, Calf) faceted by year.
SRW_BC_filtered_clean <- SRW_BC_filtered %>%
  mutate(
    Rep.class.grouped = factor(
      trimws(as.character(Demo.class)),
      levels = c("Juvenile", "Adult NA", "Adult M", "Adult F", "Cow", "Calf")
    )
  )

SRW_BC_faceted <- SRW_BC_filtered_clean %>% mutate(Year_facet = as.character(Year))
SRW_BC_overall <- SRW_BC_filtered_clean %>% mutate(Year_facet = "Overall")

SRW_BC_plot_data <- bind_rows(SRW_BC_faceted, SRW_BC_overall) %>%
  mutate(Year_facet = factor(Year_facet, levels = c("2020", "2021", "2022", "Overall"))) %>%
  filter(!is.na(Rep.class.grouped))

sample_sizes_faceted <- SRW_BC_plot_data %>%
  group_by(Year_facet, Rep.class.grouped) %>%
  summarise(n = n(), .groups = "drop")

y_max <- max(SRW_BC_plot_data$Body.Condition, na.rm = TRUE)

fill_colors <- c("Adult F" = "#F8766D", "Adult M" = "#00BFC4", "Cow" = "#A6497E",
                 "Juvenile" = "#F1D494", "Calf" = "#6699CC", "Adult NA" = "#BEBEBE")
line_colors <- c("Adult F" = "#C44E52", "Adult M" = "#008B8B", "Cow" = "#6B2F57",
                 "Juvenile" = "#C7A95E", "Calf" = "#3E6EA8", "Adult NA" = "#808080")

Figure3_multipanel <- ggplot(
  SRW_BC_plot_data,
  aes(x = Rep.class.grouped, y = Body.Condition,
      fill = Rep.class.grouped, colour = Rep.class.grouped)
) +
  geom_hline(yintercept = 0, linetype = "dashed", colour = "grey40", linewidth = 0.4) +
  geom_boxplot(outlier.shape = NA, linewidth = 0.6) +
  geom_text(
    data = sample_sizes_faceted,
    aes(x = Rep.class.grouped, y = y_max * 1.15,
        label = paste0("n = ", n), colour = Rep.class.grouped),
    size = 3, show.legend = FALSE
  ) +
  facet_wrap(~ Year_facet, ncol = 1, strip.position = "right") +
  scale_fill_manual(values = fill_colors) +
  scale_colour_manual(values = line_colors) +
  scale_y_continuous(limits = c(-0.5, 0.5)) +
  labs(x = "", y = "Body Condition Index") +
  theme_classic(base_size = 13) +
  theme(
    legend.position = "none",
    axis.text.x  = element_text(size = 8),
    axis.text.y  = element_text(size = 8),
    axis.title.x = element_text(size = 10),
    axis.title.y = element_text(size = 10),
    strip.background = element_rect(fill = "white", colour = NA),
    strip.text = element_text(size = 9, face = "bold"),
    panel.border = element_rect(colour = "black", fill = NA, linewidth = 1),
    panel.spacing = unit(0.6, "lines")
  )

Figure3_multipanel

ggsave("Figure3_multipanel.tif", plot = Figure3_multipanel,
       width = 20, height = 18, units = "cm",
       dpi = 600, device = "tiff", compression = "lzw")
