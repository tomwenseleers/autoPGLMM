test_that("autoPGLMM formula interface, vcov, simulate, emmeans, and marginaleffects work", {
  set.seed(11)
  n <- 50L
  Z <- matrix(rnorm(n * 8L), n, 8L)
  K <- stats::cov2cor(tcrossprod(Z) + diag(2, n))
  L <- t(chol(K))
  df <- data.frame(
    trt = factor(rep(c("A", "B"), length.out = n)),
    x1 = rnorm(n)
  )
  df$y <- 1.0 + 0.9 * (df$trt == "B") + 0.8 * df$x1 + as.numeric(L %*% rnorm(n, sd = 0.6)) + rnorm(n, sd = 0.4)
  fit <- pglmm(y ~ trt + x1, data = df, K = K, family = "gaussian", ncores = 1L)

  expect_equal(length(coef(fit)), 3L)
  expect_equal(dim(vcov(fit)), c(3L, 3L))
  expect_equal(dim(simulate(fit, nsim = 5L, seed = 1L)), c(n, 5L))
  expect_true(is.finite(as.numeric(logLik(fit))))

  if (requireNamespace("emmeans", quietly = TRUE)) {
    em <- as.data.frame(emmeans::emmeans(fit, ~ trt))
    expect_equal(nrow(em), 2L)
    expect_true(all(is.finite(em$SE)))
  }
  if (requireNamespace("marginaleffects", quietly = TRUE)) {
    sl <- as.data.frame(marginaleffects::avg_slopes(fit, variables = "x1"))
    expect_equal(sl$estimate, unname(coef(fit)["x1"]), tolerance = 1e-4)
    cmp <- as.data.frame(marginaleffects::avg_comparisons(fit, variables = "trt"))
    expect_equal(nrow(cmp), 1L)
  }
})
