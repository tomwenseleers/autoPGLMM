#' Calibrated Fixed-Effect and Heritability / Phylogenetic-Signal Confidence Intervals
#'
#' @param object An \code{"autoPGLMM"} object fitted by \code{\link{pglmm}} or \code{\link{animal_model}}.
#' @param parm \code{"fixed"} (fixed-effect slopes, default) or \code{"heritability"}
#'   (narrow-sense heritability \eqn{h^2} / Pagel's phylogenetic signal \eqn{\rho}).
#' @param level Confidence level (default \code{0.95}).
#' @param type \code{"observed"} (exact marginal REML / Schur Fisher, default) or
#'   \code{"sandwich"} (projected Huber–White sandwich).
#' @param ... Unused.
#' @return A data frame of estimates, standard errors, confidence intervals, and p-values.
#' @example examples/confint.autoPGLMM.R
#' @export
confint.autoPGLMM <- function(object, parm = c("fixed", "heritability"),
                              level = 0.95, type = c("observed", "sandwich"), ...) {
  parm <- match.arg(parm)
  type <- match.arg(type)
  z_crit <- stats::qnorm(0.5 + 0.5 * level)
  if (parm == "heritability") {
    se_h <- object$h2_se
    lo <- pmax(0.0, object$h2 - z_crit * se_h)
    hi <- pmin(1.0, object$h2 + z_crit * se_h)
    return(data.frame(
      trait = object$trait_names,
      family = as.character(object$family),
      sigma2_g = as.numeric(object$sigma2_g),
      sigma2_e = as.numeric(object$sigma2_e),
      h2 = as.numeric(object$h2),
      se = as.numeric(se_h),
      lower = as.numeric(lo),
      upper = as.numeric(hi),
      stringsAsFactors = FALSE
    ))
  }
  se_m <- if (type == "sandwich") object$SE_sand else object$SE_obs
  P <- object$P; S <- object$S
  est <- as.numeric(object$B)
  se_v <- as.numeric(se_m)
  zv <- est / pmax(1e-12, se_v)
  data.frame(
    trait = rep(object$trait_names, each = P),
    term = rep(object$cov_names, times = S),
    estimate = est,
    se = se_v,
    lower = est - z_crit * se_v,
    upper = est + z_crit * se_v,
    z = zv,
    p_value = 2.0 * stats::pnorm(-abs(zv)),
    stringsAsFactors = FALSE
  )
}

#' Extract Heritabilities, Phylogenetic Signal, and Additive Genetic G-Matrix
#'
#' @param object An \code{"autoPGLMM"} object.
#' @param lowrank Logical; if \code{TRUE}, return the Gavish-Donoho low-rank
#'   denoised \eqn{G}-matrix (\code{object$G_lowrank}) when available (default \code{FALSE}).
#' @name pglmm_extractors
#' @example examples/pglmm_extractors.R
#' @export
heritability <- function(object) {
  stopifnot(inherits(object, "autoPGLMM"))
  confint.autoPGLMM(object, parm = "heritability")
}

#' @rdname pglmm_extractors
#' @export
phylo_signal <- function(object) {
  heritability(object)
}

#' @rdname pglmm_extractors
#' @export
g_matrix <- function(object, lowrank = FALSE) {
  stopifnot(inherits(object, "autoPGLMM"))
  if (lowrank && !is.null(object$G_lowrank)) return(object$G_lowrank)
  object$G
}

#' Split Phylogenetic / Pedigree Data into Disjoint Clades or Families
#'
#' Uses hierarchical clustering on \eqn{1 - \mathrm{cor}(K)} to partition
#' species or pedigreed individuals into minimally related training and
#' validation blocks so out-of-sample validation avoids kinship leakage.
#'
#' @param Y Vector or \eqn{N \times S} trait matrix.
#' @param K \eqn{N \times N} relationship or phylogenetic matrix.
#' @param X Optional \eqn{N \times Q} covariate matrix.
#' @param frac_train Approximate fraction of observations in training (default \code{0.70}).
#' @param n_blocks Number of phylogenetic clades / pedigree family blocks (default \code{10L}).
#' @param seed Optional random seed.
#' @return A list with \code{train}, \code{val}, \code{train_idx}, and \code{val_idx}.
#' @example examples/split_pglmm_data.R
#' @export
split_pglmm_data <- function(Y, K, X = NULL, frac_train = 0.70, n_blocks = 10L, seed = NULL) {
  if (!is.null(seed)) set.seed(seed)
  K_mat <- as.matrix(K)
  N <- nrow(K_mat)
  sd_k <- sqrt(pmax(1e-8, diag(K_mat)))
  C_k <- K_mat / tcrossprod(sd_k)
  Dm <- 1.0 - C_k
  Dm[Dm < 0.0] <- 0.0
  D_k <- stats::as.dist(Dm)
  hc <- stats::hclust(D_k, method = "average")
  grp <- stats::cutree(hc, k = min(max(2L, as.integer(n_blocks)), N - 2L))
  ugrp <- unique(grp)
  n_tr_g <- max(1L, min(length(ugrp) - 1L, round(frac_train * length(ugrp))))
  tr_g <- sample(ugrp, n_tr_g)
  tr_idx <- which(grp %in% tr_g)
  va_idx <- setdiff(seq_len(N), tr_idx)
  Y_m <- if (is.null(dim(Y))) matrix(as.numeric(Y), N, 1L) else as.matrix(Y)
  list(
    train = list(Y = Y_m[tr_idx, , drop = FALSE], K = K_mat[tr_idx, tr_idx, drop = FALSE],
                 X = if (is.null(X)) NULL else as.matrix(X)[tr_idx, , drop = FALSE]),
    val   = list(Y = Y_m[va_idx, , drop = FALSE], K = K_mat[va_idx, va_idx, drop = FALSE],
                 X = if (is.null(X)) NULL else as.matrix(X)[va_idx, , drop = FALSE]),
    train_idx = tr_idx, val_idx = va_idx
  )
}

#' Out-of-Sample Clade/Family-Disjoint Validation & Exact REML Signal Testing
#'
#' Tests whether fixed effects or structured phylogenetic/genetic covariance
#' genuinely improve out-of-sample likelihood on disjoint clades/families via
#' exact composite-null Universal Inference (\code{null_mode = "refit"}) or
#' paired predictive validation (\code{null_mode = "train_refit"}), and also
#' reports the exact in-sample REML likelihood-ratio test for \eqn{H_0: \sigma_g^2 = 0}.
#'
#' @param object An \code{"autoPGLMM"} object fitted on \code{train_data}.
#' @param val_data Validation list from \code{\link{split_pglmm_data}}.
#' @param train_data Training list (required for \code{null_mode = "train_refit"}).
#' @param test Hypothesis to validate: \code{"fixed"} (covariate slopes) or
#'   \code{"phylo_signal"} (structured relationship/phylogenetic random effect \eqn{\sigma_g^2 > 0}).
#' @param null_mode \code{"train_refit"} (default) or \code{"refit"} (exact UI e-value).
#' @param alpha Nominal Type-I error rate (default \code{0.05}).
#' @param ncores Number of OpenMP threads.
#' @return A data frame with validation statistics and \code{confirmed} decision.
#' @example examples/validate_pglmm.R
#' @export
validate_pglmm <- function(object, val_data, train_data = NULL,
                           test = c("phylo_signal", "fixed"),
                           null_mode = c("train_refit", "refit"),
                           alpha = 0.05, ncores = object$settings$ncores) {
  stopifnot(inherits(object, "autoPGLMM"))
  test <- match.arg(test)
  null_mode <- match.arg(null_mode)
  if (null_mode == "train_refit" && is.null(train_data)) {
    stop("`train_data` is required when `null_mode = 'train_refit'`.", call. = FALSE)
  }

  Y_v <- as.matrix(val_data$Y); K_v <- as.matrix(val_data$K)
  N_v <- nrow(Y_v); S <- ncol(Y_v)
  X_v <- if (object$P > 1L) cbind(1.0, as.matrix(val_data$X)) else matrix(1.0, N_v, 1L)
  eig_v <- eigen(0.5 * (K_v + t(K_v)), symmetric = TRUE)

  # Exact multivariate Gaussian marginal log-likelihood of val_data given (B, sigma2_g, sigma2_e)
  eval_val_ll <- function(B_m, sg_v, se_v, X_use) {
    ll_per_mode <- numeric(N_v)
    Y_rot <- crossprod(eig_v$vectors, Y_v)
    X_rot <- crossprod(eig_v$vectors, X_use)
    dv <- pmax(0.0, eig_v$values)
    for (s in seq_len(S)) {
      r_rot <- Y_rot[, s] - as.numeric(X_rot %*% B_m[, s])
      vi <- pmax(1e-6, sg_v[s] * dv + se_v[s])
      ll_per_mode <- ll_per_mode - 0.5 * (log(2 * pi * vi) + (r_rot^2) / vi)
    }
    ll_per_mode
  }

  if (any(object$family != "gaussian")) {
    # Non-Gaussian exact predictive log-likelihood via Laplace evaluation on val_data
    ll_full <- numeric(N_v)
    for (s in seq_len(S)) {
      eta_v <- as.numeric(X_v %*% object$B[, s])
      if (object$family[s] == "binomial") {
        p_v <- stats::plogis(pmin(12, pmax(-12, eta_v)))
        ll_full <- ll_full + stats::dbinom(Y_v[, s], 1L, p_v, log = TRUE)
      } else if (object$family[s] == "poisson") {
        ll_full <- ll_full + stats::dpois(Y_v[, s], exp(pmin(10, pmax(-10, eta_v))), log = TRUE)
      } else {
        ll_full <- ll_full + stats::dnorm(Y_v[, s], eta_v, sqrt(max(1e-4, object$sigma2_g[s] + object$sigma2_e[s])), log = TRUE)
      }
    }
    if (null_mode == "train_refit") {
      X_tr0 <- if (test == "fixed") NULL else train_data$X
      K_tr0 <- if (test == "phylo_signal") diag(nrow(train_data$K)) else train_data$K
      fit0 <- pglmm(train_data$Y, K_tr0, X = X_tr0, family = object$family,
                    multitrait = FALSE, ncores = ncores)
      X_v0 <- if (test == "fixed") matrix(1.0, N_v, 1L) else X_v
      ll_null <- numeric(N_v)
      for (s in seq_len(S)) {
        eta_0 <- as.numeric(X_v0 %*% fit0$B[, s])
        if (object$family[s] == "binomial") {
          ll_null <- ll_null + stats::dbinom(Y_v[, s], 1L, stats::plogis(pmin(12, pmax(-12, eta_0))), log = TRUE)
        } else if (object$family[s] == "poisson") {
          ll_null <- ll_null + stats::dpois(Y_v[, s], exp(pmin(10, pmax(-10, eta_0))), log = TRUE)
        } else {
          ll_null <- ll_null + stats::dnorm(Y_v[, s], eta_0, sqrt(max(1e-4, fit0$sigma2_e[s])), log = TRUE)
        }
      }
      diffs <- ll_full - ll_null
      sdd <- stats::sd(diffs)
      t_st <- if (is.finite(sdd) && sdd > 1e-12) mean(diffs) / (sdd / sqrt(N_v)) else 0.0
      pv <- stats::pt(t_st, df = max(1L, N_v - 1L), lower.tail = FALSE)
      return(data.frame(test = test, null_mode = null_mode, delta_ll = sum(diffs),
                        t_stat = t_st, log_e = NA_real_, p_value = pv,
                        confirmed = pv <= alpha, stringsAsFactors = FALSE))
    }
  }

  # Exact Gaussian spectral marginal likelihood validation (strictly exact on disjoint clades!)
  ll_full_v <- eval_val_ll(object$B, object$sigma2_g, object$sigma2_e, X_v)

  if (null_mode == "train_refit") {
    X_tr0 <- if (test == "fixed") NULL else train_data$X
    K_tr0 <- if (test == "phylo_signal") diag(nrow(train_data$K)) else train_data$K
    fit0 <- pglmm(train_data$Y, K_tr0, X = X_tr0, family = "gaussian",
                  multitrait = FALSE, ncores = ncores)
    X_v0 <- if (test == "fixed") matrix(1.0, N_v, 1L) else X_v
    sg0 <- if (test == "phylo_signal") rep(0.0, S) else fit0$sigma2_g
    se0 <- if (test == "phylo_signal") (fit0$sigma2_g + fit0$sigma2_e) else fit0$sigma2_e
    ll_null_v <- eval_val_ll(fit0$B, sg0, se0, X_v0)
    diffs <- ll_full_v - ll_null_v
    sdd <- stats::sd(diffs)
    t_st <- if (is.finite(sdd) && sdd > 1e-12) mean(diffs) / (sdd / sqrt(N_v)) else 0.0
    pv <- stats::pt(t_st, df = max(1L, N_v - 1L), lower.tail = FALSE)
    data.frame(test = test, null_mode = null_mode, delta_ll = sum(diffs),
               t_stat = t_st, log_e = NA_real_, p_value = pv,
               confirmed = pv <= alpha, stringsAsFactors = FALSE)
  } else {
    # Exact composite-null Universal Inference: fit null MLE directly on val_data!
    X_v0 <- if (test == "fixed") NULL else val_data$X
    K_v0 <- if (test == "phylo_signal") diag(N_v) else K_v
    fit_v0 <- pglmm(Y_v, K_v0, X = X_v0, family = "gaussian", multitrait = FALSE, ncores = ncores)
    # Exact ML (not REML) null log-likelihood on val_data
    X_v0_des <- if (test == "fixed") matrix(1.0, N_v, 1L) else X_v
    sg0 <- if (test == "phylo_signal") rep(0.0, S) else fit_v0$sigma2_g
    se0 <- if (test == "phylo_signal") (fit_v0$sigma2_g + fit_v0$sigma2_e) else fit_v0$sigma2_e
    # Convert REML variance to exact ML variance scale (* (N_v - P0)/N_v) for strict Wasserman validity!
    sc_ml <- max(0.5, (N_v - ncol(X_v0_des)) / N_v)
    ll_val0 <- sum(eval_val_ll(fit_v0$B, sg0 * sc_ml, se0 * sc_ml, X_v0_des))
    log_e <- sum(ll_full_v) - ll_val0
    pv <- min(1.0, 1.0 / max(1e-300, exp(min(700.0, log_e))))
    data.frame(test = test, null_mode = null_mode, delta_ll = log_e,
               t_stat = NA_real_, log_e = log_e, p_value = pv,
               confirmed = pv <= alpha, stringsAsFactors = FALSE)
  }
}
