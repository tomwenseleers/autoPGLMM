# Calibrated 95% CIs under strong phylogenetic confounding between climate
# covariates and mammalian life-history traits
sim <- sim_pglmm(
  N = 140L, S = 3L, mode = "phylo", family = "gaussian",
  h2 = 0.65, g_rank = 2L, Q = 2L, phylo_confound = 0.70, seed = 55L
)
colnames(sim$Y) <- c("body_mass", "gestation", "longevity")
colnames(sim$X) <- c("temperature", "seasonality")

fit <- pglmm(sim$Y, sim$K, X = sim$X, multitrait = TRUE, ncores = 1L)

# 1. Exact marginal REML Fisher 95% CIs for fixed effects
ci_obs <- confint(fit, parm = "fixed", type = "observed", level = 0.95)
head(ci_obs, 6)

# 2. Projected Huber-White sandwich 95% CIs for fixed effects
ci_sand <- confint(fit, parm = "fixed", type = "sandwich", level = 0.95)
data.frame(
  trait = ci_obs$trait,
  term = ci_obs$term,
  est = round(ci_obs$estimate, 3),
  se_obs = round(ci_obs$se, 3),
  se_sand = round(ci_sand$se, 3)
)[1:6, ]

# 3. Empirical coverage against ground truth and heritability / Pagel's signal CIs
bt <- as.numeric(sim$truth$B)
cat(sprintf("Observed 95%% CI coverage on true B: %.1f%%\n",
            100 * mean(ci_obs$lower <= bt & bt <= ci_obs$upper)))
confint(fit, parm = "heritability", level = 0.95)
