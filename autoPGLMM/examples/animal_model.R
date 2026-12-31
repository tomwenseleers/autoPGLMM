# Quantitative-genetic animal model for a 5-generation breeding programme
# evaluating 4 correlated production & fitness traits
sim <- sim_pglmm(
  N = 180L, S = 4L, mode = "pedigree", family = "gaussian",
  h2 = 0.60, g_rank = 2L, Q = 2L, phylo_confound = 0.5, seed = 101L
)
colnames(sim$Y) <- c("weaning_wt", "fleece_wt", "parasite_res", "litter_size")
colnames(sim$X) <- c("pasture_quality", "stocking_density")

fit <- animal_model(
  Y = sim$Y, pedigree = sim$pedigree, X = sim$X,
  family = "gaussian", multitrait = TRUE, g_rank = "auto",
  tol = 1e-4, ncores = 1L
)
summary(fit)

# Compare estimated additive genetic correlations (rG) with ground truth
ut <- upper.tri(sim$truth$rG)
cat(sprintf("Genetic correlation recovery (Pearson r): %.3f\n",
            cor(fit$rG[ut], sim$truth$rG[ut])))

# Rank top-5 candidate sires/dams by estimated breeding value (EBV) for weaning weight
ebv_wt <- sort(fit$U[, "weaning_wt"], decreasing = TRUE)
head(round(ebv_wt, 3), 5)
