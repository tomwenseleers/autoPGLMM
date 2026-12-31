# Avian life-history phylogenetic GLMM across 140 bird species
sim <- sim_pglmm(
  N = 140L, S = 4L, mode = "phylo", family = "gaussian",
  h2 = 0.62, g_rank = 2L, Q = 2L, phylo_confound = 0.6, seed = 64L
)
colnames(sim$Y) <- c("log_mass", "wing_len", "tarsus_len", "clutch_log")
colnames(sim$X) <- c("latitude", "elevation")

fit <- pglmm(
  sim$Y, sim$K, X = sim$X,
  multitrait = TRUE, g_rank = "auto", tol = 1e-4, ncores = 1L
)

# Compact overview via print() and heritability table via summary()
print(fit)
summary(fit)
