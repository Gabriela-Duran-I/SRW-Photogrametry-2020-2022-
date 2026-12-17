# =============================================================================
# Script 06: Supplementary Text S1 and Figure S6 - complementary temporal analysis of BCI
# GAM of BCI with year x class and a Julian-day factor smooth by class (REML), followed by
# one-way ANOVA of year within each class with Tukey tests. Adults of known and unknown sex
# are pooled and compared against cows; calves and juveniles are excluded (n = 107).
#
# Outputs: TextS1_stats.txt, FigureS6.png/.tiff
# =============================================================================
suppressMessages({ library(dplyr); library(mgcv); library(ggplot2) })

DATA    <- "data/SRW_photogrammetry_isotopes.csv"
OUT_DIR <- ""   # outputs are written to the working directory (archive root)

dat <- read.csv(DATA, stringsAsFactors = FALSE) %>%
  filter(Demo.class %in% c("Adult F", "Adult M", "Adult NA", "Cow"),
         !is.na(Body.Condition.BCI), !is.na(Julian.day)) %>%
  mutate(Body.Condition = Body.Condition.BCI,
         Year  = factor(Year, levels = c("2020", "2021", "2022")),
         Class = factor(ifelse(Demo.class == "Cow", "Cow", "Adult"), levels = c("Adult", "Cow")))
stopifnot(nrow(dat) == 107)

sink(paste0(OUT_DIR, "TextS1_stats.txt"))
cat("Text S1 temporal analysis, n =", nrow(dat), "\n"); print(table(dat$Year, dat$Class))

# GAM: year x class, Julian-day factor smooth by class (REML)
gam_model <- suppressWarnings(gam(Body.Condition ~ Year * Class + s(Julian.day, by = Class, bs = "fs"),
                                  data = dat, method = "REML"))
print(summary(gam_model))
set.seed(1); pdf(NULL); gam.check(gam_model); invisible(dev.off())

# Post hoc: one-way ANOVA of year within each class, Tukey tests
for (cl in levels(dat$Class)) {
  a <- aov(Body.Condition ~ Year, data = filter(dat, Class == cl))
  cat("\n=====", cl, "=====\n"); print(summary(a)); print(TukeyHSD(a)$Year)
  print(round(tapply(dat$Body.Condition[dat$Class == cl], dat$Year[dat$Class == cl], mean), 3))
}
sink()

# --- Figure S6: boxplots by year with class mean lines -----------------------
sample_sizes <- dat %>% count(Year)
mean_data    <- dat %>% group_by(Year, Class) %>% summarise(mean_BCI = mean(Body.Condition), .groups = "drop")
y_pos <- 0.37

year_fill_colors      <- c("2020" = "#336665", "2021" = "#A5CC9E", "2022" = "#d0c1a0")
year_fill_colors_dark <- c("2020" = "#274D53", "2021" = "#8CB27E", "2022" = "#bfab7e")
class_colors          <- c("Cow" = "#6B2F57", "Adult" = "#C44E52")

p <- ggplot(dat, aes(x = Year, y = Body.Condition, fill = Year, colour = Year)) +
  geom_boxplot(outlier.shape = NA, linewidth = 0.7) +
  geom_text(data = sample_sizes, aes(x = Year, y = y_pos, label = paste0("n = ", n), colour = Year),
            size = 3.5, show.legend = FALSE, inherit.aes = FALSE) +
  geom_line(data = mean_data, aes(x = Year, y = mean_BCI, group = Class, colour = Class),
            linewidth = 1, inherit.aes = FALSE) +
  geom_point(data = mean_data, aes(x = Year, y = mean_BCI, colour = Class), size = 2, inherit.aes = FALSE) +
  scale_fill_manual(values = year_fill_colors, guide = "none") +
  scale_colour_manual(values = c(year_fill_colors_dark, class_colors), breaks = c("Cow", "Adult"),
                      name = "Demographic class") +
  labs(x = "Year", y = "Body Condition Index") +
  theme_classic(base_size = 14) +
  theme(legend.position = "inside", legend.position.inside = c(0.97, 0.05),
        legend.justification = c("right", "bottom"), legend.background = element_blank(),
        legend.text = element_text(size = 8), legend.title = element_text(size = 9),
        axis.text = element_text(size = 8), axis.title = element_text(size = 10),
        panel.border = element_rect(colour = "black", fill = NA, linewidth = 1)) +
  scale_y_continuous(limits = c(-0.5, 0.5))

ggsave(paste0(OUT_DIR, "FigureS6.png"),  p, width = 19.5, height = 11.7, units = "cm", dpi = 300)
ggsave(paste0(OUT_DIR, "FigureS6.tiff"), p, width = 19.5, height = 11.7, units = "cm", dpi = 600,
       device = "tiff", compression = "lzw")
cat("done\n")
