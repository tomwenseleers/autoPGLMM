# 1. Multi-trait evolutionary PGLMM across 140 species with phylogenetically
#    confounded climate covariates (mean annual temperature & precipitation)
sim <- sim_pglmm(
  N = 140L, S = 4L, mode = "phylo", family = "gaussian",
  h2 = 0.65, g_rank = 2L, Q = 2L, phylo_confound = 0.65, seed = 101L
)
colnames(sim$Y) <- c("log_mass", "brain_vol", "metabolic_rate", "longevity")
colnames(sim$X) <- c("temperature", "precipitation")

fit <- pglmm(
  Y = sim$Y, K = sim$K, X = sim$X,
  family = "gaussian", multitrait = TRUE, g_rank = "auto",
  tol = 1e-4, ncores = 1L
)
summary(fit)
round(fit$rG, 2)

# 2. Mixed non-Gaussian phylogenetic GLMM (clutch counts + migratory status)
#    with native missing-value (NA) handling via Laplace-REML
sim_ng <- sim_pglmm(
  N = 100L, S = 2L, mode = "phylo", family = c("poisson", "binomial"),
  h2 = 0.60, Q = 1L, phylo_confound = 0.5, seed = 202L
)
colnames(sim_ng$Y) <- c("clutch_size", "migratory")
colnames(sim_ng$X) <- "latitude"
sim_ng$Y[c(5L, 18L), 1L] <- NA_real_

fit_ng <- pglmm(
  Y = sim_ng$Y, K = sim_ng$K, X = sim_ng$X,
  family = c("poisson", "binomial"), multitrait = TRUE, ncores = 1L
)
confint(fit_ng, parm = "fixed")

# 3. Formula interface passing an ape::phylo tree directly
if (requireNamespace("ape", quietly = TRUE)) {
  set.seed(303L)
  tree <- ape::rcoal(80L)
  C_phy <- ape::vcv(tree, corr = TRUE)
  L_phy <- t(chol(C_phy + diag(1e-6, 80L)))
  df_sp <- data.frame(
    diet = factor(rep(c("herbivore", "omnivore"), length.out = 80L)),
    log_mass = as.numeric(scale(L_phy %*% rnorm(80L)))
  )
  df_sp$log_brain <- 0.5 + 0.45 * (df_sp$diet == "omnivore") +
    0.72 * df_sp$log_mass + as.numeric(L_phy %*% rnorm(80L, sd = 0.6)) +
    rnorm(80L, sd = 0.4)
  fit_fml <- pglmm(log_brain ~ diet + log_mass, data = df_sp, phylo = tree, ncores = 1L)
  coef(fit_fml)
}
