# Family-disjoint out-of-sample validation of genetic signal and fixed effects
# 1. True signal scenario: 4 heritable traits (h^2 = 0.75) with ecological covariates
sim_sig <- sim_pglmm(
  N = 200L, S = 4L, mode = "pedigree", family = "gaussian",
  h2 = 0.75, g_rank = 2L, Q = 2L, phylo_confound = 0.4, seed = 42L
)
sp <- split_pglmm_data(sim_sig$Y, sim_sig$K, X = sim_sig$X,
                       frac_train = 0.60, n_blocks = 10L, seed = 42L)
fit_tr <- pglmm(sp$train$Y, sp$train$K, X = sp$train$X,
                multitrait = FALSE, ncores = 1L)

# Paired predictive validation (train_refit) and exact Universal Inference (refit)
val_sig_paired <- validate_pglmm(
  fit_tr, val_data = sp$val, train_data = sp$train,
  test = "phylo_signal", null_mode = "train_refit", ncores = 1L
)
val_sig_ui <- validate_pglmm(
  fit_tr, val_data = sp$val,
  test = "phylo_signal", null_mode = "refit", ncores = 1L
)
val_fix_ui <- validate_pglmm(
  fit_tr, val_data = sp$val,
  test = "fixed", null_mode = "refit", ncores = 1L
)
rbind(val_sig_paired, val_sig_ui, val_fix_ui)

# 2. Null genetic signal control (zero_signal = TRUE -> confirmed = FALSE)
sim_null <- sim_pglmm(
  N = 200L, S = 4L, mode = "pedigree", family = "gaussian",
  zero_signal = TRUE, Q = 1L, seed = 106L
)
sp0 <- split_pglmm_data(sim_null$Y, sim_null$K, X = sim_null$X,
                        frac_train = 0.60, n_blocks = 10L, seed = 106L)
fit0 <- pglmm(sp0$train$Y, sp0$train$K, X = sp0$train$X,
              multitrait = FALSE, ncores = 1L)
validate_pglmm(fit0, val_data = sp0$val, test = "phylo_signal",
               null_mode = "refit", ncores = 1L)
