# Plots of the main BirdNET results, from the saved brms fits (no refitting).
# Each panel shows the model-predicted acoustic (or social) response across the range of one
# predictor, holding the others at their average, with a 95% interval.
suppressMessages({library(brms); library(ggplot2); library(viridisLite)})

fits <- "./data/processed/fits"
figs <- "./output/figures"
dir.create(figs, recursive = TRUE, showWarnings = FALSE)
theme_set(theme_bw(base_size = 12))

dat <- read.csv("./data/processed/dyad_by_time_birdnet_aligned.csv")
dat_m1 <- dat[complete.cases(dat[, c("ac", "acse", "aclag", "acselag", "prox", "ago", "aff")]), ]
dat_m2 <- dat[complete.cases(dat[, c("ac", "aclag", "acselag", "proxlag", "agolag", "afflag",
                                     "agonistic", "affiliative")]), ]

m1 <- readRDS(file.path(fits, "brms_v06_m1_birdnet.rds"))
m2 <- readRDS(file.path(fits, "brms_v06_m2_birdnet.rds"))

# 1. Same period: affiliative interactions and acoustic change (Model 1, credible)
ce1 <- conditional_effects(m1, effects = "aff", re_formula = NA)[[1]]
p1 <- ggplot(ce1, aes(x = aff, y = estimate__)) +
  geom_ribbon(aes(ymin = lower__, ymax = upper__), fill = mako(10)[4], alpha = 0.25) +
  geom_line(colour = mako(10)[4], linewidth = 1) +
  geom_hline(yintercept = 0, linetype = "dashed", colour = "grey40") +
  geom_point(data = dat_m1, aes(x = aff, y = ac), inherit.aes = FALSE, colour = "grey30", alpha = 0.35, size = 1.2) +
  labs(x = "Affiliative interactions in the period (standardised)",
       y = "Acoustic change (standardised)",
       title = "Same period: affiliative interactions and convergence",
       subtitle = "Negative values = dyads became more similar")
ggsave(file.path(figs, "main_affiliative_same_period.png"), p1, width = 7, height = 5, dpi = 300)

# 2. Next block: agonistic interactions and acoustic change (Model 2, credible)
ce2 <- conditional_effects(m2, effects = "agolag", resp = "ac", re_formula = NA)[[1]]
p2 <- ggplot(ce2, aes(x = agolag, y = estimate__)) +
  geom_ribbon(aes(ymin = lower__, ymax = upper__), fill = mako(10)[4], alpha = 0.25) +
  geom_line(colour = mako(10)[4], linewidth = 1) +
  geom_hline(yintercept = 0, linetype = "dashed", colour = "grey40") +
  geom_point(data = dat_m2, aes(x = agolag, y = ac), inherit.aes = FALSE, colour = "grey30", alpha = 0.35, size = 1.2) +
  labs(x = "Agonistic interactions, previous block (standardised)",
       y = "Acoustic change (standardised)",
       title = "Next block: agonistic interactions and convergence",
       subtitle = "Negative values = dyads became more similar")
ggsave(file.path(figs, "main_agonistic_next_block.png"), p2, width = 7, height = 5, dpi = 300)

# 3. Next block: acoustic similarity and affiliative interactions (Model 2, borderline)
ce3 <- conditional_effects(m2, effects = "aclag", resp = "affiliative", re_formula = NA)[[1]]
p3 <- ggplot(ce3, aes(x = aclag, y = estimate__)) +
  geom_ribbon(aes(ymin = lower__, ymax = upper__), fill = "grey50", alpha = 0.25) +
  geom_line(colour = "grey30", linewidth = 1) +
  geom_point(data = dat_m2, aes(x = aclag, y = affiliative), inherit.aes = FALSE, colour = mako(10)[4], alpha = 0.35, size = 1.2) +
  labs(x = "Acoustic dissimilarity in the previous block (standardised)",
       y = "Affiliative interactions in the next block (count)",
       title = "Next block: acoustic dissimilarity and affiliative interactions",
       subtitle = "Suggestive: probability of direction 0.951, 95% CI includes zero")
ggsave(file.path(figs, "main_acoustic_next_affiliative.png"), p3, width = 7, height = 5, dpi = 300)

cat("saved\n")
