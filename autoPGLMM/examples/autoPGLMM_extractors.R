# Comparative biology formula-fitted PGLMM demonstrating standard stats S3 methods
set.seed(19L)
sim <- sim_pglmm(N = 90L, S = 1L, mode = "phylo", h2 = 0.65, Q = 1L, seed = 19L)
df <- data.frame(
  brain_size = as.numeric(sim$Y[, 1L]),
  habitat    = factor(rep(c("forest", "savanna"), length.out = 90L)),
  body_mass  = as.numeric(sim$X[, 1L])
)
df$brain_size <- df$brain_size + 0.75 * (df$habitat == "forest")

fit <- pglmm(brain_size ~ habitat + body_mass, data = df, K = sim$K,
             family = "gaussian", ncores = 1L)

# Fixed-effect estimates, observed & sandwich vcov, model metadata
coef(fit)
round(vcov(fit, type = "observed"), 4)
round(vcov(fit, type = "sandwich"), 4)
c(nobs = nobs(fit), logLik = as.numeric(logLik(fit)))
formula(fit)
attr(terms(fit), "term.labels")
head(model.frame(fit), 4)

# In-sample BLUP fitted values vs. marginal predictions for new species
head(fitted(fit, include_ranef = TRUE), 5)
new_sp <- data.frame(habitat = factor(c("forest", "savanna"), levels = levels(df$habitat)),
                     body_mass = c(0.5, -0.5))
predict(fit, newdata = new_sp, type = "response")

# Posterior predictive replicates for residual / dispersion checks
sims <- simulate(fit, nsim = 5L, seed = 1L)
head(sims, 4)

# Optional tidy / glance ecosystem methods when 'generics' is installed
if (requireNamespace("generics", quietly = TRUE)) {
  generics::tidy(fit, conf.int = TRUE)
  generics::glance(fit)
}
