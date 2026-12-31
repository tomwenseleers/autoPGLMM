# Quickstart: Multi-trait quantitative-genetic animal model on a 5-generation pedigree
sim <- sim_pglmm(
  N = 120L, S = 4L, mode = "pedigree", family = "gaussian",
  h2 = 0.60, g_rank = 2L, Q = 2L, phylo_confound = 0.5, seed = 42L
)
colnames(sim$Y) <- c("body_mass", "growth_rate", "fleece_wt", "clutch_log")
colnames(sim$X) <- c("forage_index", "altitude")

fit <- animal_model(
  Y = sim$Y, pedigree = sim$pedigree, X = sim$X,
  family = "gaussian", multitrait = TRUE, g_rank = "auto", ncores = 1L
)
fit

# Narrow-sense heritabilities, additive genetic G-matrix, and 95% fixed-effect CIs
heritability(fit)
round(cov2cor(g_matrix(fit)), 2)
head(confint(fit, parm = "fixed"), 6)
