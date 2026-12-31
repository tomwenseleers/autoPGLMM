# Visual diagnostics for a 5-trait quantitative-genetic animal model
sim <- sim_pglmm(
  N = 140L, S = 5L, mode = "pedigree", family = "gaussian",
  h2 = 0.60, g_rank = 2L, Q = 2L, phylo_confound = 0.5, seed = 91L
)
colnames(sim$Y) <- c("body_mass", "growth_rate", "fleece_wt", "horn_len", "longevity")
colnames(sim$X) <- c("forage", "density")

fit <- animal_model(
  sim$Y, sim$pedigree, X = sim$X,
  multitrait = TRUE, g_rank = "auto", ncores = 1L
)

if (requireNamespace("ggplot2", quietly = TRUE)) {
  # 1. Heritability / phylogenetic signal bar plot with 95% REML CIs
  p1 <- plot(fit, type = "heritability")
  print(p1)

  # 2. Additive genetic correlation matrix (r_G) heatmap
  p2 <- plot(fit, type = "g_matrix")
  print(p2)

  # 3. Fixed-effect forest plot with 95% marginal REML CIs
  p3 <- plot(fit, type = "fixed")
  print(p3)
}
