# =============================================================================
# autoPGLMM v0.2.0 — Adversarial Phylogenetic & Animal-Model Simulation Benchmarks
#   1. Gaussian, Poisson & Binomial PGLMM / Animal Models under strong
#      phylogenetic/pedigree confounding (phylo_confound = 0.7):
#      95% CI coverage vs naive GLM, heritability h2 & G-matrix correlation rG
#   2. 100-replicate null phylogenetic-signal & fixed-effect validation
# =============================================================================
suppressPackageStartupMessages({
  library(autoPGLMM)
  library(ggplot2)
  library(patchwork)
})

out_dir <- "C:/Users/bherr/Documents/Github/autoPGLMM/benchmarks"
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
ncores <- min(4L, parallel::detectCores(logical = FALSE))
cat(sprintf("=== autoPGLMM Simulation Benchmarks (ncores = %d) ===\n", ncores))

# ---- 1. 20-Rep Gaussian Multi-Trait Pedigree Animal Model + Confounding ----
n_reps <- 20L
g_cov_obs <- numeric(n_reps); g_cov_sand <- numeric(n_reps); g_cov_naive <- numeric(n_reps)
g_h2_est <- numeric(n_reps); g_h2_cov <- numeric(n_reps); g_rG_cor <- numeric(n_reps)
g_time <- numeric(n_reps)

for (rep in seq_len(n_reps)) {
  sim <- sim_pglmm(N = 220L, S = 5L, mode = "pedigree", family = "gaussian",
                   h2 = 0.60, g_rank = 2L, Q = 2L, phylo_confound = 0.7, seed = 1000L + rep)
  t0 <- proc.time()[["elapsed"]]
  fit <- animal_model(sim$Y, sim$pedigree, X = sim$X, family = "gaussian",
                      multitrait = TRUE, g_rank = "auto", ncores = ncores)
  g_time[rep] <- proc.time()[["elapsed"]] - t0

  ci_o <- confint(fit, "fixed", type = "observed")
  ci_s <- confint(fit, "fixed", type = "sandwich")
  bt <- as.numeric(sim$truth$B)
  # Evaluate non-intercept fixed slopes (most affected by pedigree confounding!)
  non_int <- ci_o$term != "(Intercept)"
  g_cov_obs[rep]  <- mean(ci_o$lower[non_int] <= bt[non_int] & bt[non_int] <= ci_o$upper[non_int])
  g_cov_sand[rep] <- mean(ci_s$lower[non_int] <= bt[non_int] & bt[non_int] <= ci_s$upper[non_int])

  # Naive OLS ignoring pedigree
  X_des <- cbind(1.0, sim$X)
  cov_nv <- c()
  for (s in seq_len(5L)) {
    lm_s <- lm(sim$Y[, s] ~ sim$X)
    ci_lm <- confint(lm_s)[-1L, , drop = FALSE]
    bs <- sim$truth$B[-1L, s]
    cov_nv <- c(cov_nv, ci_lm[, 1L] <= bs & bs <= ci_lm[, 2L])
  }
  g_cov_naive[rep] <- mean(cov_nv)

  h_df <- heritability(fit)
  g_h2_est[rep] <- mean(h_df$h2)
  g_h2_cov[rep] <- mean(h_df$lower <= 0.60 & 0.60 <= h_df$upper, na.rm = TRUE)
  ut <- upper.tri(sim$truth$rG)
  g_rG_cor[rep] <- cor(fit$rG[ut], sim$truth$rG[ut])
}

# ---- 2. 15-Rep Non-Gaussian (Poisson & Binomial) Phylogenetic GLMM + Confounding ----
p_cov_obs <- numeric(15L); p_cov_naive <- numeric(15L); p_sig_g <- numeric(15L)
b_cov_obs <- numeric(15L); b_cov_naive <- numeric(15L); b_sig_g <- numeric(15L)
ng_time <- numeric(15L)
for (rep in seq_len(15L)) {
  sim_ng <- sim_pglmm(N = 160L, S = 2L, mode = "phylo", family = c("poisson", "binomial"),
                      h2 = 0.60, Q = 2L, phylo_confound = 0.65, seed = 2000L + rep)
  t0 <- proc.time()[["elapsed"]]
  fit_ng <- pglmm(sim_ng$Y, sim_ng$K, X = sim_ng$X, family = c("poisson", "binomial"),
                  multitrait = FALSE, ncores = ncores)
  ng_time[rep] <- proc.time()[["elapsed"]] - t0
  ci_ng <- confint(fit_ng, "fixed", type = "observed")
  # Poisson trait 1
  sub1 <- ci_ng[ci_ng$trait == "Trait1" & ci_ng$term != "(Intercept)", ]
  bt1 <- sim_ng$truth$B[-1L, 1L]
  p_cov_obs[rep] <- mean(sub1$lower <= bt1 & bt1 <= sub1$upper)
  p_sig_g[rep] <- fit_ng$sigma2_g[1L]
  glm1 <- suppressWarnings(glm(sim_ng$Y[, 1L] ~ sim_ng$X, family = poisson()))
  s1 <- summary(glm1)$coefficients[-1L, , drop = FALSE]
  p_cov_naive[rep] <- mean(s1[, 1L] - 1.96 * s1[, 2L] <= bt1 & bt1 <= s1[, 1L] + 1.96 * s1[, 2L])

  # Binomial trait 2 (true scale in sim_pglmm has factor 1.3 on eta)
  sub2 <- ci_ng[ci_ng$trait == "Trait2" & ci_ng$term != "(Intercept)", ]
  bt2 <- 1.3 * sim_ng$truth$B[-1L, 2L]
  b_cov_obs[rep] <- mean(sub2$lower <= bt2 & bt2 <= sub2$upper)
  b_sig_g[rep] <- fit_ng$sigma2_g[2L]
  glm2 <- suppressWarnings(glm(sim_ng$Y[, 2L] ~ sim_ng$X, family = binomial()))
  s2 <- summary(glm2)$coefficients[-1L, , drop = FALSE]
  b_cov_naive[rep] <- mean(s2[, 1L] - 1.96 * s2[, 2L] <= bt2 & bt2 <= s2[, 1L] + 1.96 * s2[, 2L])
}

# ---- 3. 100-Rep Null Clade-Disjoint Validation (zero_signal & zero_fixed) + 20-Rep Power ----
fp_ui_sig <- logical(100L); fp_tr_sig <- logical(100L)
for (rep in seq_len(100L)) {
  s0 <- sim_pglmm(N = 160L, S = 2L, mode = "pedigree", family = "gaussian",
                  zero_signal = TRUE, Q = 1L, seed = 3000L + rep)
  sp <- split_pglmm_data(s0$Y, s0$K, X = s0$X, frac_train = 0.65, n_blocks = 12L, seed = 3000L + rep)
  f0 <- pglmm(sp$train$Y, sp$train$K, X = sp$train$X, multitrait = FALSE, ncores = ncores)
  fp_ui_sig[rep] <- validate_pglmm(f0, sp$val, test = "phylo_signal", null_mode = "refit", ncores = ncores)$confirmed[1L]
  fp_tr_sig[rep] <- validate_pglmm(f0, sp$val, train_data = sp$train, test = "phylo_signal", null_mode = "train_refit", ncores = ncores)$confirmed[1L]
}
pwr_ui <- logical(20L); pwr_tr <- logical(20L)
for (rep in seq_len(20L)) {
  s1 <- sim_pglmm(N = 200L, S = 3L, mode = "pedigree", family = "gaussian",
                  h2 = 0.65, Q = 1L, seed = 4000L + rep)
  sp <- split_pglmm_data(s1$Y, s1$K, X = s1$X, frac_train = 0.65, n_blocks = 12L, seed = 4000L + rep)
  f1 <- pglmm(sp$train$Y, sp$train$K, X = sp$train$X, multitrait = FALSE, ncores = ncores)
  pwr_ui[rep] <- validate_pglmm(f1, sp$val, test = "phylo_signal", null_mode = "refit", ncores = ncores)$confirmed[1L]
  pwr_tr[rep] <- validate_pglmm(f1, sp$val, train_data = sp$train, test = "phylo_signal", null_mode = "train_refit", ncores = ncores)$confirmed[1L]
}

cat(sprintf("Gaussian 5-trait Animal Model (20 reps, %.3fs): fixed cov obs=%.1f%% sand=%.1f%% (naive %.1f%%) | h2=%.3f (cov=%.1f%%) | rG cor=%.3f\n",
            mean(g_time), 100*mean(g_cov_obs), 100*mean(g_cov_sand), 100*mean(g_cov_naive),
            mean(g_h2_est), 100*mean(g_h2_cov), mean(g_rG_cor)))
cat(sprintf("Non-Gaussian PGLMM (15 reps, %.2fs): Poisson cov=%.1f%% (naive %.1f%%) | Binomial cov=%.1f%% (naive %.1f%%)\n",
            mean(ng_time), 100*mean(p_cov_obs), 100*mean(p_cov_naive),
            100*mean(b_cov_obs), 100*mean(b_cov_naive)))
cat(sprintf("100-rep null phylo/genetic signal: val_refit=%d/100 (%.1f%%), train_refit=%d/100 (%.1f%%) | Power: UI=%.0f%%, train_refit=%.0f%%\n",
            sum(fp_ui_sig), 100*mean(fp_ui_sig), sum(fp_tr_sig), 100*mean(fp_tr_sig),
            100*mean(pwr_ui), 100*mean(pwr_tr)))

res <- list(
  gauss = list(cov_obs = mean(g_cov_obs), cov_sand = mean(g_cov_sand), cov_naive = mean(g_cov_naive),
               h2_est = mean(g_h2_est), h2_cov = mean(g_h2_cov), rG_cor = mean(g_rG_cor), time = mean(g_time)),
  pois  = list(cov_obs = mean(p_cov_obs), cov_naive = mean(p_cov_naive), sig_g = mean(p_sig_g)),
  binom = list(cov_obs = mean(b_cov_obs), cov_naive = mean(b_cov_naive), sig_g = mean(b_sig_g), time = mean(ng_time)),
  val   = list(fp_ui = mean(fp_ui_sig), fp_tr = mean(fp_tr_sig), pwr_ui = mean(pwr_ui), pwr_tr = mean(pwr_tr))
)
saveRDS(res, file.path(out_dir, "sim_pglmm_results.rds"))

# ---- Publication 4-Panel Figure 1 ----
pal_teal <- "#00798c"; pal_navy <- "#0f2537"; pal_coral <- "#c84b31"; pal_gold <- "#d9822b"
df_a <- rbind(
  data.frame(Family = c("Gaussian\nAnimal Model", "Poisson\nPGLMM", "Binomial\nPGLMM"),
             Method = "autoPGLMM (REML / Laplace)",
             Cov = 100 * c(mean(g_cov_obs), mean(p_cov_obs), mean(b_cov_obs))),
  data.frame(Family = c("Gaussian\nAnimal Model", "Poisson\nPGLMM", "Binomial\nPGLMM"),
             Method = "Naive GLM (Ignores K)",
             Cov = 100 * c(mean(g_cov_naive), mean(p_cov_naive), mean(b_cov_naive)))
)
df_a$Family <- factor(df_a$Family, levels = c("Gaussian\nAnimal Model", "Poisson\nPGLMM", "Binomial\nPGLMM"))
pA <- ggplot(df_a, aes(Family, Cov, fill = Method)) +
  geom_col(position = position_dodge(0.72), width = 0.65) +
  geom_hline(yintercept = 95, linetype = "dashed", color = pal_navy, linewidth = 0.6) +
  geom_text(aes(label = sprintf("%.1f%%", Cov)), position = position_dodge(0.72),
            vjust = -0.35, size = 3.0, fontface = "bold", color = pal_navy) +
  scale_fill_manual(values = c(pal_teal, pal_coral)) +
  coord_cartesian(ylim = c(0, 108)) +
  labs(title = "A. 95% Fixed-Effect Coverage Under Confounding",
       x = NULL, y = "Empirical 95% coverage (%)", fill = NULL) +
  theme_minimal(base_size = 10) +
  theme(legend.position = "bottom", plot.title = element_text(face = "bold", size = 10.5))

df_b <- data.frame(
  Metric = factor(c("Mean h^2\n(true = 0.60)", "h^2 95% CI\nCoverage", "Multi-Trait r_G\nCorrelation"),
                  levels = c("Mean h^2\n(true = 0.60)", "h^2 95% CI\nCoverage", "Multi-Trait r_G\nCorrelation")),
  Val = c(mean(g_h2_est), mean(g_h2_cov), mean(g_rG_cor)),
  Lab = c(sprintf("%.3f", mean(g_h2_est)), sprintf("%.1f%%", 100*mean(g_h2_cov)), sprintf("r = %.3f", mean(g_rG_cor)))
)
pB <- ggplot(df_b, aes(Metric, Val)) +
  geom_col(fill = pal_teal, width = 0.55) +
  geom_text(aes(label = Lab), vjust = -0.35, size = 3.3, fontface = "bold", color = pal_navy) +
  coord_cartesian(ylim = c(0, 1.12)) +
  labs(title = "B. Heritability & Multi-Trait G-Matrix Recovery",
       subtitle = sprintf("5-trait pedigree animal model (20 reps, %.3fs mean fit)", mean(g_time)),
       x = NULL, y = "Score / proportion") +
  theme_minimal(base_size = 10) +
  theme(plot.title = element_text(face = "bold", size = 10.5))

df_c <- data.frame(
  Test = factor(c("Null Signal\n(val_refit UI)", "Null Signal\n(train_refit)",
                  "h2=0.65 Signal\n(val_refit UI)", "h2=0.65 Signal\n(train_refit)"),
                levels = c("Null Signal\n(val_refit UI)", "Null Signal\n(train_refit)",
                           "h2=0.65 Signal\n(val_refit UI)", "h2=0.65 Signal\n(train_refit)")),
  Rate = 100 * c(mean(fp_ui_sig), mean(fp_tr_sig), mean(pwr_ui), mean(pwr_tr)),
  Kind = c("Null FWER (<=5%)", "Null FWER (<=5%)", "Signal Power", "Signal Power")
)
pC <- ggplot(df_c, aes(Test, Rate, fill = Kind)) +
  geom_col(width = 0.58) +
  geom_hline(yintercept = 5, linetype = "dashed", color = pal_coral, linewidth = 0.6) +
  geom_text(aes(label = sprintf("%.0f%%", Rate)), vjust = -0.35, size = 3.2, fontface = "bold", color = pal_navy) +
  scale_fill_manual(values = c("Null FWER (<=5%)" = pal_coral, "Signal Power" = pal_teal)) +
  coord_cartesian(ylim = c(0, 114)) +
  labs(title = "C. Family-Disjoint Signal Validation (100 Null Reps)",
       x = NULL, y = "Confirmation rate (%)", fill = NULL) +
  theme_minimal(base_size = 10) +
  theme(legend.position = "bottom", plot.title = element_text(face = "bold", size = 10.5))

fig1 <- (pA | pB | pC) + plot_annotation(
  title = "autoPGLMM v0.2.0: Adversarial Phylogenetic & Animal-Model Simulation Benchmarks",
  subtitle = "Strong phylogenetic/pedigree confounding | Exact O(N) spectral REML & Laplace-REML | Multi-trait G-matrix recovery",
  theme = theme(plot.title = element_text(face = "bold", size = 13, color = pal_navy),
                plot.subtitle = element_text(size = 9.5, color = "#4a5568"))
)
ggsave(file.path(out_dir, "fig1_pglmm_simulation.png"), fig1, width = 13.0, height = 4.8, dpi = 240, bg = "white")
ggsave(file.path(out_dir, "fig1_pglmm_simulation.pdf"), fig1, width = 13.0, height = 4.8, bg = "white")
cat("Saved fig1_pglmm_simulation.png/.pdf cleanly.\n")
