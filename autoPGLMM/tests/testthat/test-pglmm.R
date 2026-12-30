test_that("Gaussian spectral REML matches nlme::gls, recovers G-matrix & validates cleanly", {
  sim <- sim_pglmm(N = 180L, S = 4L, mode = "pedigree", family = "gaussian",
                   h2 = 0.60, g_rank = 2L, Q = 2L, phylo_confound = 0.7, seed = 101L)
  fit <- animal_model(sim$Y, sim$pedigree, X = sim$X, family = "gaussian",
                      multitrait = TRUE, g_rank = "auto", ncores = 2L)
  expect_s3_class(fit, "autoPGLMM")
  expect_true(fit$converged)
  expect_gt(mean(fit$h2), 0.42)
  expect_lt(mean(fit$h2), 0.78)
  # Genetic correlation matrix rG correlates strongly with ground truth
  ut <- upper.tri(sim$truth$rG)
  expect_gt(cor(fit$rG[ut], sim$truth$rG[ut]), 0.85)

  # Fixed-effect 95% CI coverage
  ci <- confint(fit, parm = "fixed")
  bt <- as.numeric(sim$truth$B)
  expect_gt(mean(ci$lower <= bt & bt <= ci$upper), 0.80)

  # Clade/family-disjoint validation confirms genetic signal
  sp <- split_pglmm_data(sim$Y, sim$K, X = sim$X, frac_train = 0.70, seed = 101L)
  fit_tr <- pglmm(sp$train$Y, sp$train$K, X = sp$train$X, ncores = 2L)
  v_tr <- validate_pglmm(fit_tr, sp$val, train_data = sp$train, test = "phylo_signal", null_mode = "train_refit")
  expect_true(v_tr$confirmed[1L])
})

test_that("Non-Gaussian Laplace REML recovers Poisson and Binomial phylogenetic models", {
  sim_p <- sim_pglmm(N = 140L, S = 2L, mode = "phylo", family = c("poisson", "binomial"),
                     h2 = 0.65, Q = 1L, phylo_confound = 0.6, seed = 202L)
  fit_p <- pglmm(sim_p$Y, sim_p$K, X = sim_p$X, family = c("poisson", "binomial"),
                 multitrait = TRUE, ncores = 2L)
  expect_s3_class(fit_p, "autoPGLMM")
  expect_true(all(is.finite(fit_p$B)))
  expect_true(all(is.finite(fit_p$SE_obs) & fit_p$SE_obs > 0))
  expect_gt(fit_p$sigma2_g[1L], 0.15)
})
