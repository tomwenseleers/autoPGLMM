# Partition 120 species into clade-disjoint training and validation clades
# to prevent phylogenetic kinship leakage during out-of-sample evaluation
sim <- sim_pglmm(
  N = 120L, S = 2L, mode = "phylo", h2 = 0.65, Q = 2L, seed = 44L
)

sp <- split_pglmm_data(
  Y = sim$Y, K = sim$K, X = sim$X,
  frac_train = 0.65, n_blocks = 2L, seed = 44L
)

# Confirm strictly disjoint species indices
cat("Train species:", length(sp$train_idx),
    "| Validation species:", length(sp$val_idx),
    "| Overlap:", length(intersect(sp$train_idx, sp$val_idx)), "\n")

# Compare within-clade vs. cross-split phylogenetic relatedness
K_tr  <- sim$K[sp$train_idx, sp$train_idx]
K_va  <- sim$K[sp$val_idx, sp$val_idx]
K_out <- sim$K[sp$train_idx, sp$val_idx]
cat(sprintf("Mean relatedness: within-train = %.3f | within-val = %.3f | train-to-val = %.3f\n",
            mean(K_tr[upper.tri(K_tr)]), mean(K_va[upper.tri(K_va)]), mean(K_out)))
