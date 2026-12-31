#' Simulate Multi-Trait Phylogenetic or Pedigree Animal-Model GLMM Datasets
#'
#' Generates realistic synthetic single- or multi-trait datasets under either a
#' coalescent/phylogenetic correlation matrix or a multi-generation random-mating
#' pedigree (\code{pedigree_to_A()}), with configurable heritability / phylogenetic
#' signal, low-rank additive genetic covariance matrix \eqn{\mathbf{G}}, fixed-effect
#' phylogenetic confounding, and mixed Gaussian/Binomial/Poisson responses.
#'
#' @param N Number of species or pedigreed individuals (default \code{200L}).
#' @param S Number of traits (default \code{6L}).
#' @param mode \code{"pedigree"} (multi-generation animal model, default) or
#'   \code{"phylo"} (phylogenetic ultrametric tree).
#' @param family Character vector of length 1 or \eqn{S} (\code{"gaussian"},
#'   \code{"binomial"}, \code{"poisson"}).
#' @param h2 True latent heritability / phylogenetic signal (default \code{0.55}).
#' @param g_rank True low rank of the additive genetic covariance matrix \eqn{\mathbf{G}}
#'   (default \code{2L}).
#' @param Q Number of fixed covariates (default \code{2L}).
#' @param phylo_confound Strength of correlation between covariates \code{X} and
#'   phylogeny/pedigree structure (0 = unconfounded, 0.7 = strong phylogenetic signal in X!).
#' @param zero_fixed Logical; if \code{TRUE}, sets fixed slopes \eqn{B = 0}.
#' @param zero_signal Logical; if \code{TRUE}, sets \eqn{\sigma_g^2 = 0} (null signal test).
#' @param seed Random seed.
#'
#' @return A list with \code{Y}, \code{K}, \code{X}, \code{pedigree}, \code{family},
#'   and \code{truth} (\code{B}, \code{G}, \code{rG}, \code{h2}, \code{U}).
#' @example examples/sim_pglmm.R
#' @export
sim_pglmm <- function(N = 200L, S = 6L,
                      mode = c("pedigree", "phylo"),
                      family = "gaussian",
                      h2 = 0.55,
                      g_rank = 2L,
                      Q = 2L,
                      phylo_confound = 0.6,
                      zero_fixed = FALSE,
                      zero_signal = FALSE,
                      seed = 42L) {
  set.seed(seed)
  mode <- match.arg(mode)
  if (length(family) == 1L) family <- rep(family, S)

  ped <- NULL
  if (mode == "pedigree") {
    # Multi-generation pedigree (founders -> 4 generations)
    n_gen <- 5L
    gen_sz <- rep(floor(N / n_gen), n_gen)
    gen_sz[n_gen] <- N - sum(gen_sz[-n_gen])
    sire <- integer(N); dam <- integer(N)
    cur <- gen_sz[1L]
    for (g in 2:n_gen) {
      prev_start <- max(1L, cur - gen_sz[g - 1L] + 1L)
      prev_ids <- seq(prev_start, cur)
      half <- max(1L, floor(length(prev_ids) / 2L))
      sires_pool <- prev_ids[seq_len(half)]
      dams_pool  <- prev_ids[(half + 1L):length(prev_ids)]
      if (length(dams_pool) == 0L) dams_pool <- sires_pool
      for (k in seq_len(gen_sz[g])) {
        cur <- cur + 1L
        sire[cur] <- sample(sires_pool, 1L)
        dam[cur]  <- sample(dams_pool, 1L)
      }
    }
    ped <- data.frame(id = paste0("Ind", seq_len(N)),
                      sire = ifelse(sire == 0L, NA_character_, paste0("Ind", sire)),
                      dam  = ifelse(dam == 0L,  NA_character_, paste0("Ind", dam)),
                      stringsAsFactors = FALSE)
    K <- pedigree_to_A(ped)
  } else {
    if (requireNamespace("ape", quietly = TRUE)) {
      tr <- ape::rcoal(N)
      K <- ape::vcv(tr, corr = TRUE)
      rownames(K) <- colnames(K) <- paste0("Sp", seq_len(N))
    } else {
      # Fallback ultrametric tree correlation from hierarchical clustering
      pts <- matrix(stats::rnorm(N * 3L), N, 3L)
      dm <- as.matrix(stats::dist(pts))
      K <- exp(-dm / stats::median(dm))
      dimnames(K) <- list(paste0("Sp", seq_len(N)), paste0("Sp", seq_len(N)))
    }
  }

  # Construct structured G-matrix (rank g_rank + diagonal) and residual R-matrix
  L_k <- chol(K + diag(1e-6, N))
  r_use <- min(max(1L, as.integer(g_rank)), S)
  sig_g_tot <- if (zero_signal) 0.0 else h2
  sig_e_tot <- if (zero_signal) 1.0 else (1.0 - h2)
  if (S >= 2L && sig_g_tot > 0) {
    Load <- matrix(stats::rnorm(S * r_use, 0, 1), S, r_use)
    Load <- Load / sqrt(rowSums(Load^2))
    G_cor <- 0.78 * tcrossprod(Load) + 0.22 * diag(S)
    G_true <- sig_g_tot * G_cor
  } else {
    G_true <- diag(sig_g_tot, S)
  }
  R_true <- diag(sig_e_tot, S)
  rG_true <- if (sig_g_tot > 0) G_true / sqrt(tcrossprod(diag(G_true))) else diag(S)

  # Draw correlated breeding/phylogenetic values U ~ MN(0, K, G_true)
  U_true <- if (sig_g_tot > 0) {
    L_g <- chol(G_true + diag(1e-8, S))
    t(L_k) %*% matrix(stats::rnorm(N * S), N, S) %*% L_g
  } else matrix(0.0, N, S)
  E_true <- matrix(stats::rnorm(N * S, 0, sqrt(sig_e_tot)), N, S)

  # Fixed covariates X (optionally phylogenetically/genetically structured!)
  if (Q > 0L) {
    X_raw <- matrix(stats::rnorm(N * Q), N, Q)
    if (phylo_confound > 0) {
      X_ph <- t(L_k) %*% matrix(stats::rnorm(N * Q), N, Q)
      X <- phylo_confound * scale(X_ph) + sqrt(1 - phylo_confound^2) * scale(X_raw)
    } else X <- scale(X_raw)
    X <- scale(X)
    attributes(X) <- list(dim = c(N, Q), dimnames = list(rownames(K), paste0("X", seq_len(Q))))
  } else {
    X <- NULL
  }

  B_true <- matrix(0.0, 1L + Q, S)
  B_true[1L, ] <- ifelse(family == "poisson", 1.2, ifelse(family == "binomial", 0.0, 0.5))
  if (Q > 0L && !zero_fixed) {
    B_true[2:(1L + Q), ] <- matrix(stats::rnorm(Q * S, 0, 0.55), Q, S)
  }

  X_des <- if (Q > 0L) cbind(1.0, X) else matrix(1.0, N, 1L)
  eta <- X_des %*% B_true + U_true + E_true
  Y <- matrix(0.0, N, S, dimnames = list(rownames(K), paste0("Trait", seq_len(S))))
  for (s in seq_len(S)) {
    if (family[s] == "gaussian") {
      Y[, s] <- eta[, s]
    } else if (family[s] == "binomial") {
      # Scale latent variance slightly higher for informative binary traits
      Y[, s] <- stats::rbinom(N, 1L, stats::plogis(pmin(10, pmax(-10, 1.3 * eta[, s]))))
    } else if (family[s] == "poisson") {
      Y[, s] <- stats::rpois(N, exp(pmin(7, pmax(-7, eta[, s]))))
    }
  }

  dimnames(B_true) <- list(c("(Intercept)", if (Q > 0L) colnames(X) else NULL), colnames(Y))
  dimnames(G_true) <- dimnames(rG_true) <- list(colnames(Y), colnames(Y))

  list(
    Y = Y, K = K, X = X, pedigree = ped, family = family,
    truth = list(B = B_true, G = G_true, rG = rG_true, h2 = rep(sig_g_tot, S),
                 U = U_true, g_rank = r_use)
  )
}
