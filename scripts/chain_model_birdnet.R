# Co-occurrence test: does agonism in block t go with convergence AND affiliation together in t+1?
# Joint Gaussian model of two responses in block t+1, both predicted by agonistic interactions in t:
#   ac  (acoustic distance, with bootstrap SE)     ~ aclag + agolag + treatment + random effects
#       (controlling for the previous distance, so agolag acts on the change in acoustic distance)
#   aff (log affiliative interactions, standardised) ~ agolag + afflag + treatment + random effects
# The residual correlation (rescor) between ac and aff is the co-occurrence of convergence and
# affiliation in t+1 after accounting for agonism and the other predictors.
suppressMessages(library(brms))

set.seed(123)
z <- function(x) (x - mean(x, na.rm = TRUE)) / sd(x, na.rm = TRUE)

dat <- read.csv("./data/processed/dyad_by_time_birdnet_aligned.csv")
dat$aff_log <- z(log1p(dat$affiliative))
dat <- dat[complete.cases(dat[, c("ac", "acse", "aclag", "agolag", "afflag", "aff_log", "treatment", "group",
                                  "indiv.1", "indiv.2")]), ]
cat("rows:", nrow(dat), " dyads:", length(unique(paste(dat$indiv.1, dat$indiv.2))), "\n")

re <- "(1 | group) + (1 | mm(indiv.1, indiv.2))"
f_ac  <- bf(as.formula(paste("ac | se(acse, sigma = TRUE) ~ aclag + agolag + treatment +", re)), family = gaussian())
f_aff <- bf(as.formula(paste("aff_log ~ agolag + afflag + treatment +", re)), family = gaussian())


fit <- brm(
  f_ac + f_aff + set_rescor(TRUE),
  data = dat,
  chains = 4, cores = 4, iter = 4000, warmup = 2000,
  control = list(adapt_delta = 0.99, max_treedepth = 15),
  file = "./data/processed/fits/brms_chain_birdnet",
  file_refit = "on_change",
  seed = 123
)

d <- as_draws_df(fit)
summ <- function(x) c(median = median(x), lo = unname(quantile(x, .025)),
                      hi = unname(quantile(x, .975)), pd = mean(sign(x) == sign(median(x))))
res <- rbind(
  "agonism(t) -> convergence(t+1)" = summ(d$b_ac_agolag),
  "agonism(t) -> affiliation(t+1)" = summ(d$b_afflog_agolag),
  "convergence-affiliation residual correlation(t+1)" = summ(d$rescor__ac__afflog)
)
print(round(res, 3))
write.csv(data.frame(term = rownames(res), res, row.names = NULL),
          "./data/processed/chain_effects_birdnet.csv", row.names = FALSE)
