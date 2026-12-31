# Multi-trait morphological evolution across 5 correlated skeletal traits
# generated from a rank-2 additive genetic G-matrix
sim <- sim_pglmm(
  N = 150L, S = 5L, mode = "pedigree", family = "gaussian",
  h2 = 0.60, g_rank = 2L, Q = 1L, phylo_confound = 0.5, seed = 88L
)
colnames(sim$Y) <- c("skull_len", "jaw_depth", "femur_len", "humerus_len", "body_mass")
colnames(sim$X) <- "habitat_index"

fit <- animal_model(
  sim$Y, sim$pedigree, X = sim$X,
  multitrait = TRUE, g_rank = "auto", ncores = 1L
)

# Narrow-sense heritabilities (h^2) and phylogenetic signal alias
heritability(fit)
phylo_signal(fit)$h2

# Full vs. Gavish-Donoho low-rank denoised additive genetic G-matrix
G_full <- g_matrix(fit, lowrank = FALSE)
G_lr   <- g_matrix(fit, lowrank = TRUE)
round(cov2cor(G_lr), 2)

# Leading genetic line of least resistance (Schluter's g_max)
eig_G <- eigen(G_lr, symmetric = TRUE)
g_max <- setNames(round(eig_G$vectors[, 1], 3), colnames(G_lr))
g_max
