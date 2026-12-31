# 1. Multi-generation pedigree animal-model benchmark with rank-2 G-matrix
sim_ped <- sim_pglmm(
  N = 120L, S = 4L, mode = "pedigree", family = "gaussian",
  h2 = 0.55, g_rank = 2L, Q = 2L, phylo_confound = 0.6, seed = 11L
)
head(sim_ped$pedigree)
round(sim_ped$truth$rG, 2)

# Verify phylogenetic/genetic confounding between covariate X1 and breeding values U1
cat(sprintf("Confounding cor(X1, U1): %.2f\n", cor(sim_ped$X[, 1], sim_ped$truth$U[, 1])))

# 2. Phylogenetic comparative benchmark with mixed Poisson & Binomial traits
sim_phy <- sim_pglmm(
  N = 90L, S = 2L, mode = "phylo", family = c("poisson", "binomial"),
  h2 = 0.65, Q = 1L, seed = 22L
)
summary(sim_phy$Y)

# 3. Null phylogenetic signal benchmark (sigma2_g = 0) for calibration checks
sim_null <- sim_pglmm(
  N = 90L, S = 1L, mode = "phylo", zero_signal = TRUE, seed = 33L
)
fit_null <- pglmm(sim_null$Y, sim_null$K, X = sim_null$X, ncores = 1L)
heritability(fit_null)
