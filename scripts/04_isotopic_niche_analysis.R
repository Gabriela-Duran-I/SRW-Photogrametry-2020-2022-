# =============================================================================
# Script 04: Isotopic Niche Analysis
# Code by Geraldine Busquets-Vass (busquets@cicese.edu.mx),  
# Adapted for NZ SRW BCI manuscript by G. Duran
# Description: Bayesian isotopic niche analysis using nicheROVER. Estimates
#              niche region size (posterior area of the 95% niche region,
#              nicheROVER::niche.size) and directional niche overlap for (1)
#              reproductive class (Adult F, Adult M, Cow), (2) year
#              (2020, 2021, 2022), and (3) BCI quartile (Positive, Negative).
#              Based on code by G. Busquets-Vass. .
# =============================================================================

library(dplyr)
library(ggplot2)
library(tidyr)
library(purrr)
library(nicheROVER)
library(ggforce)
library(ggpubr)

rm(list = ls())
graphics.off()

# --- Load data (main file, as required) ---------------------------------------
stiso_raw <- read.csv("data/SRW_photogrammetry_isotopes.csv")

stiso_raw <- stiso_raw %>%
  filter(
    Demo.class != "Calf",
    !is.na(D13C), !is.na(D15N),
    is.finite(D13C), is.finite(D15N)
  ) %>%
  mutate(
    Isotope.Class = case_when(
      Demo.class == "Cow" ~ "Cow",
      Demo.class == "Adult F" ~ "Adult F",
      Demo.class == "Adult M" ~ "Adult M",
      Demo.class == "Juvenile" & Sex == "F" ~ "Adult F",
      Demo.class == "Juvenile" & Sex == "M" ~ "Adult M",
      Demo.class == "Adult NA" & Sex == "F" ~ "Adult F",
      Demo.class == "Adult NA" & Sex == "M" ~ "Adult M",
      TRUE ~ NA_character_   
    )
  ) %>%
  filter(!is.na(Isotope.Class))

cat("Base filtered dataset: n =", nrow(stiso_raw), "\n")
cat("Isotope.Class breakdown (compare against photo_isotopes2's 21/14/33):\n")
print(table(stiso_raw$Isotope.Class))

nsamples <- 10000

# --- Helper: posterior ellipse coordinates -----------------------------------
make_ellipse <- function(mu, Sigma, level = 0.95, n = 100) {
  if (any(!is.finite(Sigma))) return(NULL)
  eig <- eigen(Sigma)
  if (any(eig$values <= 0)) return(NULL)
  radius <- qchisq(level, df = 2)
  theta  <- seq(0, 2 * pi, length.out = n)
  circle <- cbind(cos(theta), sin(theta))
  ellipse_pts <- t(mu + sqrt(radius) * eig$vectors %*%
                     diag(sqrt(eig$values)) %*% t(circle))
  as.data.frame(ellipse_pts)
}

set.seed(123)
draw_subset <- sample(1:nsamples, 40)

# =============================================================================
# PART 1: Niche by reproductive class (Adult F, Adult M, Cow)
# =============================================================================

stiso <- stiso_raw  

Class.par <- tapply(1:nrow(stiso), stiso$Isotope.Class, function(ii) {
  X <- as.matrix(stiso[ii, c("D13C", "D15N")])
  if (nrow(X) < 3) return(NULL)
  niw.post(nsamples = nsamples, X = X)
})
Class.par <- Class.par[!sapply(Class.par, is.null)]

clrs_class <- c("Adult F" = "#F8766D", "Adult M" = "#00BFC4", "Cow" = "#A6497E")
clrs_class <- clrs_class[names(Class.par)]

Class.size <- sapply(Class.par, function(spec) {
  vals <- apply(spec$Sigma, 3, niche.size, alpha = .95)
  vals[!is.finite(vals)] <- NA
  return(vals)
})

Class.size.long <- as.data.frame(Class.size) %>%
  pivot_longer(everything(), names_to = "Group", values_to = "SEAB") %>%
  filter(!is.na(SEAB))

Class.SEAB.summary <- Class.size.long %>%
  group_by(Group) %>%
  summarise(
    Mean_SEAB = mean(SEAB,     na.rm = TRUE),
    Lower_50  = quantile(SEAB, 0.25,  na.rm = TRUE),
    Upper_50  = quantile(SEAB, 0.75,  na.rm = TRUE),
    Lower_75  = quantile(SEAB, 0.125, na.rm = TRUE),
    Upper_75  = quantile(SEAB, 0.875, na.rm = TRUE),
    Lower_95  = quantile(SEAB, 0.025, na.rm = TRUE),
    Upper_95  = quantile(SEAB, 0.975, na.rm = TRUE)
  )

print(Class.SEAB.summary)
write.csv(Class.SEAB.summary, "Posterior_SEAB_Class_CI.csv", row.names = FALSE)

over.stat.class <- overlap(Class.par, nreps = nsamples, nprob = 1000, alpha = .95)
over.stat.class[!is.finite(over.stat.class)] <- NA

over.mean.class  <- apply(over.stat.class,       c(1,2), mean,     na.rm = TRUE) * 100
over.lower.class <- apply(over.stat.class * 100, c(1,2), quantile, 0.025, na.rm = TRUE)
over.upper.class <- apply(over.stat.class * 100, c(1,2), quantile, 0.975, na.rm = TRUE)

overlap.class.df <- expand.grid(From = rownames(over.mean.class), To = colnames(over.mean.class))
overlap.class.df$Mean_Overlap <- as.vector(over.mean.class)
overlap.class.df$Lower_95CI   <- as.vector(over.lower.class)
overlap.class.df$Upper_95CI   <- as.vector(over.upper.class)

print(overlap.class.df)
write.csv(overlap.class.df, "Posterior_Overlap_Class_CI.csv", row.names = FALSE)

ellipse_class <- purrr::map_dfr(names(Class.par), function(sp) {
  post <- Class.par[[sp]]
  mean_mu    <- colMeans(post$mu)
  mean_Sigma <- apply(post$Sigma, c(1, 2), mean)
  ell <- make_ellipse(mean_mu, mean_Sigma)
  if (is.null(ell)) return(NULL)
  colnames(ell) <- c("x","y"); ell$Sp <- sp; ell
})

raw_class <- stiso %>% rename(x = D13C, y = D15N, Sp = Isotope.Class)

PANEL_A_class <- ggplot() +
  geom_point(data = raw_class, aes(x, y, color = Sp), size = 1, alpha = 0.6) +
  geom_path(data  = ellipse_class,
            aes(x, y, group = Sp, color = Sp),
            linewidth = 1.2) +
  scale_color_manual(values = clrs_class) +
  labs(x = expression(delta^{13}*C~("\u2030")), y = expression(delta^{15}*N~("\u2030"))) +
  theme_classic(base_size = 14) +
  theme(legend.position = "none",
        axis.text.x = element_text(size = 8), axis.text.y = element_text(size = 8),
        axis.title.x = element_text(size = 10), axis.title.y = element_text(size = 10),
        panel.border = element_rect(colour = "black", fill = NA, linewidth = 1))


n_labels_class <- stiso %>% group_by(Isotope.Class) %>% summarise(n = n()) %>%
  rename(Group = Isotope.Class) %>%
  mutate(n_text = paste0("n = ", n), y_pos = max(Class.SEAB.summary$Upper_95) * 1.05)

PANEL_B_class <- ggplot(Class.SEAB.summary, aes(x = Group, y = Mean_SEAB, colour = Group)) +
  scale_color_manual(values = clrs_class) +
  geom_errorbar(aes(ymin = Lower_95, ymax = Upper_95), linewidth = 4, alpha = 0.5,  width = 0) +
  geom_errorbar(aes(ymin = Lower_75, ymax = Upper_75), linewidth = 6, alpha = 0.55, width = 0) +
  geom_errorbar(aes(ymin = Lower_50, ymax = Upper_50), linewidth = 8, width = 0) +
  geom_point(shape = 21, size = 3, fill = "white") +
  geom_text(data = n_labels_class, aes(x = Group, y = y_pos, label = n_text), size = 3.5, vjust = -0.5) +
  scale_y_continuous(limits = c(0, max(Class.SEAB.summary$Upper_95) * 1.15), expand = c(0,0)) +
  labs(x = NULL, y = expression("Niche region size (\u2030"^2*")")) +
  theme_minimal(base_size = 14) +
  theme(legend.position = "none", axis.text.x = element_text(size = 8),
        axis.text.y = element_text(size = 10), axis.title.y = element_text(size = 11),
        panel.border = element_rect(colour = "black", fill = NA, linewidth = 1),
        panel.grid = element_blank())

Figure4 <- ggarrange(PANEL_A_class, PANEL_B_class, nrow = 1, widths = c(3,3), labels = c("A","B"))
tiff("Figure4.tiff", width = 16, height = 10, units = "cm", bg = "white", res = 800, compression = "lzw")
print(Figure4)
dev.off()

# =============================================================================
# PART 2: Niche by year (2020, 2021, 2022)
# =============================================================================

stiso$Year <- factor(stiso$Year)

Year.par <- tapply(1:nrow(stiso), stiso$Year, function(ii) {
  X <- as.matrix(stiso[ii, c("D13C","D15N")])
  if (nrow(X) < 3) return(NULL)
  niw.post(nsamples = nsamples, X = X)
})
Year.par <- Year.par[!sapply(Year.par, is.null)]

clrs_year <- c("2020" = "#336665", "2021" = "#A5CC9E", "2022" = "#cfbf9d")
clrs_year <- clrs_year[names(Year.par)]

Year.size <- sapply(Year.par, function(spec) {
  vals <- apply(spec$Sigma, 3, niche.size, alpha = .95)
  vals[!is.finite(vals)] <- NA; return(vals)
})

Year.size.long <- as.data.frame(Year.size) %>%
  pivot_longer(everything(), names_to = "Group", values_to = "SEAB") %>%
  filter(!is.na(SEAB))

Year.SEAB.summary <- Year.size.long %>%
  group_by(Group) %>%
  summarise(
    Mean_SEAB = mean(SEAB,     na.rm = TRUE),
    Lower_50  = quantile(SEAB, 0.25,  na.rm = TRUE),
    Upper_50  = quantile(SEAB, 0.75,  na.rm = TRUE),
    Lower_75  = quantile(SEAB, 0.125, na.rm = TRUE),
    Upper_75  = quantile(SEAB, 0.875, na.rm = TRUE),
    Lower_95  = quantile(SEAB, 0.025, na.rm = TRUE),
    Upper_95  = quantile(SEAB, 0.975, na.rm = TRUE)
  )

print(Year.SEAB.summary)
write.csv(Year.SEAB.summary, "Posterior_SEAB_Year_CI.csv", row.names = FALSE)

over.stat.year <- overlap(Year.par, nreps = nsamples, nprob = 1000, alpha = .95)
over.stat.year[!is.finite(over.stat.year)] <- NA

over.mean.year  <- apply(over.stat.year,       c(1,2), mean,     na.rm = TRUE) * 100
over.lower.year <- apply(over.stat.year * 100, c(1,2), quantile, 0.025, na.rm = TRUE)
over.upper.year <- apply(over.stat.year * 100, c(1,2), quantile, 0.975, na.rm = TRUE)

overlap.year.df <- expand.grid(From = rownames(over.mean.year), To = colnames(over.mean.year))
overlap.year.df$Mean_Overlap <- as.vector(over.mean.year)
overlap.year.df$Lower_95CI   <- as.vector(over.lower.year)
overlap.year.df$Upper_95CI   <- as.vector(over.upper.year)

print(overlap.year.df)
write.csv(overlap.year.df, "Posterior_Overlap_Year_CI.csv", row.names = FALSE)

ellipse_year <- purrr::map_dfr(names(Year.par), function(yr) {
  post <- Year.par[[yr]]
  mean_mu    <- colMeans(post$mu)
  mean_Sigma <- apply(post$Sigma, c(1, 2), mean)
  ell <- make_ellipse(mean_mu, mean_Sigma)
  if (is.null(ell)) return(NULL)
  colnames(ell) <- c("x","y"); ell$Sp <- yr; ell
})

raw_year <- stiso %>% rename(x = D13C, y = D15N, Sp = Year)

PANEL_A_year <- ggplot() +
  geom_point(data = raw_year, aes(x, y, color = Sp), size = 1, alpha = 0.6) +
  geom_path(data = ellipse_year,
            aes(x, y, group = Sp, color = Sp), linewidth = 1.2) +
  scale_color_manual(values = clrs_year) +
  labs(x = expression(delta^{13}*C~("\u2030")), y = expression(delta^{15}*N~("\u2030"))) +
  theme_classic(base_size = 14) +
  theme(legend.position = "none",
        axis.text.x = element_text(size = 8), axis.text.y = element_text(size = 8),
        axis.title.x = element_text(size = 10), axis.title.y = element_text(size = 10),
        panel.border = element_rect(colour = "black", fill = NA, linewidth = 1))

n_labels_year <- stiso %>% group_by(Year) %>% summarise(n = n()) %>%
  rename(Group = Year) %>%
  mutate(Group = as.character(Group), n_text = paste0("n = ", n),
         y_pos = max(Year.SEAB.summary$Upper_95) * 1.05)

PANEL_B_year <- ggplot(Year.SEAB.summary, aes(x = Group, y = Mean_SEAB, colour = Group)) +
  scale_color_manual(values = clrs_year) +
  geom_errorbar(aes(ymin = Lower_95, ymax = Upper_95), linewidth = 4, alpha = 0.5,  width = 0) +
  geom_errorbar(aes(ymin = Lower_75, ymax = Upper_75), linewidth = 6, alpha = 0.55, width = 0) +
  geom_errorbar(aes(ymin = Lower_50, ymax = Upper_50), linewidth = 8, width = 0) +
  geom_point(shape = 21, size = 3, fill = "white") +
  geom_text(data = n_labels_year, aes(x = Group, y = y_pos, label = n_text), size = 3.5, vjust = -0.5) +
  scale_y_continuous(limits = c(0, max(Year.SEAB.summary$Upper_95) * 1.15), expand = c(0,0)) +
  labs(x = NULL, y = expression("Niche region size (\u2030"^2*")")) +
  theme_minimal(base_size = 14) +
  theme(legend.position = "none", axis.text.x = element_text(size = 8),
        axis.text.y = element_text(size = 10), axis.title.y = element_text(size = 11),
        panel.border = element_rect(colour = "black", fill = NA, linewidth = 1),
        panel.grid = element_blank())

Figure7 <- ggarrange(PANEL_A_year, PANEL_B_year, nrow = 1, widths = c(3,3), labels = c("A","B"))
tiff("Figure7.tiff", width = 16, height = 10, units = "cm", bg = "white", res = 800, compression = "lzw")
print(Figure7)
dev.off()

# =============================================================================
# PART 3: Niche by BCI quartile (Positive vs Negative)
# =============================================================================

n_group <- 17

stiso_bci <- stiso %>%
  filter(!is.na(Body.Condition.BCI)) %>%
  arrange(desc(Body.Condition.BCI)) %>%
  mutate(
    BCI.quartile = case_when(
      row_number() <= n_group ~ "Positive",
      row_number() > (n() - n_group) ~ "Negative",
      TRUE ~ NA_character_
    )
  ) %>%
  filter(!is.na(BCI.quartile))

cat("\nBCI quartile group check (should be 17 Positive / 17 Negative):\n")
print(table(stiso_bci$BCI.quartile))
cat("\nBCI quartile composition by Class:\n")
print(table(stiso_bci$BCI.quartile, stiso_bci$Isotope.Class))

clrs_bci <- c("Positive" = "#B597B8", "Negative" = "#063F60")
clrs_bci <- clrs_bci[unique(stiso_bci$BCI.quartile)]

BCI.par <- tapply(1:nrow(stiso_bci), stiso_bci$BCI.quartile, function(ii) {
  X <- as.matrix(stiso_bci[ii, c("D13C","D15N")])
  if (nrow(X) < 3) return(NULL)
  niw.post(nsamples = nsamples, X = X)
})
BCI.par <- BCI.par[!sapply(BCI.par, is.null)]

BCI.size <- sapply(BCI.par, function(spec) {
  vals <- apply(spec$Sigma, 3, niche.size, alpha = .95)
  vals[!is.finite(vals)] <- NA; return(vals)
})

BCI.size.long <- as.data.frame(BCI.size) %>%
  pivot_longer(everything(), names_to = "Group", values_to = "SEAB") %>%
  filter(!is.na(SEAB))

BCI.SEAB.summary <- BCI.size.long %>%
  group_by(Group) %>%
  summarise(
    Mean_SEAB = mean(SEAB,     na.rm = TRUE),
    Lower_50  = quantile(SEAB, 0.25,  na.rm = TRUE),
    Upper_50  = quantile(SEAB, 0.75,  na.rm = TRUE),
    Lower_75  = quantile(SEAB, 0.125, na.rm = TRUE),
    Upper_75  = quantile(SEAB, 0.875, na.rm = TRUE),
    Lower_95  = quantile(SEAB, 0.025, na.rm = TRUE),
    Upper_95  = quantile(SEAB, 0.975, na.rm = TRUE)
  )

print(BCI.SEAB.summary)
write.csv(BCI.SEAB.summary, "Posterior_SEAB_BCI_CI.csv", row.names = FALSE)

over.stat.bci <- overlap(BCI.par, nreps = nsamples, nprob = 1000, alpha = .95)
over.stat.bci[!is.finite(over.stat.bci)] <- NA

over.mean.bci  <- apply(over.stat.bci,       c(1,2), mean,     na.rm = TRUE) * 100
over.lower.bci <- apply(over.stat.bci * 100, c(1,2), quantile, 0.025, na.rm = TRUE)
over.upper.bci <- apply(over.stat.bci * 100, c(1,2), quantile, 0.975, na.rm = TRUE)

overlap.bci.df <- expand.grid(From = rownames(over.mean.bci), To = colnames(over.mean.bci))
overlap.bci.df$Mean_Overlap <- as.vector(over.mean.bci)
overlap.bci.df$Lower_95CI   <- as.vector(over.lower.bci)
overlap.bci.df$Upper_95CI   <- as.vector(over.upper.bci)

print(overlap.bci.df)
write.csv(overlap.bci.df, "Posterior_Overlap_BCI_CI.csv", row.names = FALSE)


ellipse_bci <- purrr::map_dfr(names(BCI.par), function(g) {
  post <- BCI.par[[g]]
  mean_mu    <- colMeans(post$mu)
  mean_Sigma <- apply(post$Sigma, c(1, 2), mean)
  ell <- make_ellipse(mean_mu, mean_Sigma)
  if (is.null(ell)) return(NULL)
  colnames(ell) <- c("x","y"); ell$Sp <- g; ell
})

raw_bci <- stiso_bci %>% rename(x = D13C, y = D15N, Sp = BCI.quartile)

PANEL_A_bci <- ggplot() +
  geom_point(data = raw_bci, aes(x, y, color = Sp), size = 1, alpha = 0.6) +
  geom_path(data = ellipse_bci,
            aes(x, y, group = Sp, color = Sp), linewidth = 1.2) +
  scale_color_manual(values = clrs_bci) +
  labs(x = expression(delta^{13}*C~("\u2030")), y = expression(delta^{15}*N~("\u2030"))) +
  theme_classic(base_size = 14) +
  theme(legend.position = "none",
        axis.text.x = element_text(size = 8), axis.text.y = element_text(size = 8),
        axis.title.x = element_text(size = 10), axis.title.y = element_text(size = 10),
        panel.border = element_rect(colour = "black", fill = NA, linewidth = 1))

n_labels_bci <- stiso_bci %>% group_by(BCI.quartile) %>% summarise(n = n()) %>%
  rename(Group = BCI.quartile) %>%
  mutate(n_text = paste0("n = ", n), y_pos = max(BCI.SEAB.summary$Upper_95) * 1.05)

PANEL_B_bci <- ggplot(BCI.SEAB.summary, aes(x = Group, y = Mean_SEAB, colour = Group)) +
  scale_color_manual(values = clrs_bci) +
  geom_errorbar(aes(ymin = Lower_95, ymax = Upper_95), linewidth = 4, alpha = 0.5,  width = 0) +
  geom_errorbar(aes(ymin = Lower_75, ymax = Upper_75), linewidth = 6, alpha = 0.55, width = 0) +
  geom_errorbar(aes(ymin = Lower_50, ymax = Upper_50), linewidth = 8, width = 0) +
  geom_point(shape = 21, size = 3, fill = "white") +
  geom_text(data = n_labels_bci, aes(x = Group, y = y_pos, label = n_text), size = 3.5, vjust = -0.5) +
  scale_y_continuous(limits = c(0, max(BCI.SEAB.summary$Upper_95) * 1.15), expand = c(0,0)) +
  labs(x = NULL, y = expression("Niche region size (\u2030"^2*")")) +
  theme_minimal(base_size = 14) +
  theme(legend.position = "none", axis.text.x = element_text(size = 8),
        axis.text.y = element_text(size = 10), axis.title.y = element_text(size = 11),
        panel.border = element_rect(colour = "black", fill = NA, linewidth = 1),
        panel.grid = element_blank())

Figure_BCI <- ggarrange(PANEL_A_bci, PANEL_B_bci, nrow = 1, widths = c(3,3), labels = c("A","B"))
tiff("Figure_BCI.tiff", width = 16, height = 10, units = "cm", bg = "white", res = 800, compression = "lzw")
print(Figure_BCI)
dev.off()

# =============================================================================
# Figure 4 as published: six panels (A-C niche ellipses, D-F niche region size)
# =============================================================================
library(ggpubr)
title_theme <- theme(plot.title = element_text(hjust = 0.5, face = "bold", size = 12))
fig4 <- ggarrange(PANEL_A_class + ggtitle("Demography") + title_theme,
                  PANEL_A_bci   + ggtitle("BCI group")  + title_theme + labs(y = NULL),
                  PANEL_A_year  + ggtitle("Year")       + title_theme + labs(y = NULL),
                  PANEL_B_class,
                  PANEL_B_bci   + labs(y = NULL),
                  PANEL_B_year  + labs(y = NULL),
                  ncol = 3, nrow = 2, labels = c("A", "B", "C", "D", "E", "F"))
tiff("Figure4_isotopic_niche.tiff", width = 27, height = 18, units = "cm", bg = "white", res = 600, compression = "lzw", type = "cairo")
print(fig4); dev.off()
