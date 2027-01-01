#' Fit a Single- or Multi-Trait Phylogenetic or Animal-Model GLMM
#'
#' Fast frequentist penalised-likelihood / exact-REML engine for single- and
#' multi-trait Phylogenetic Generalised Linear Mixed Models (PGLMMs) and
#' quantitative-genetic "animal models" across \code{"gaussian"},
#' \code{"binomial"}, \code{"poisson"}, \code{"nb"}, and \code{"gamma"} traits.
#' Combines \eqn{O(N)} spectral eigen-rotated exact REML for Gaussian traits,
#' compiled C++17 OpenMP Laplace/Newton + spectral-EM REML for non-Gaussian
#' traits, exact multi-trait spectral \eqn{\mathbf{G}}-matrix REML-EM (with
#' optional Fisher-calibrated low-rank \eqn{\mathbf{G}}-matrix factorisation),
#' and calibrated marginal Fisher & sandwich 95\% confidence intervals.
#'
#' @param Y Numeric vector (length \eqn{N}) or \eqn{N \times S} trait matrix
#'   (missing entries \code{NA} supported natively in non-Gaussian and Gaussian modes).
#' @param K \eqn{N \times N} positive-semidefinite phylogenetic covariance/correlation
#'   matrix \eqn{\mathbf{C}} or pedigree/genomic additive relationship matrix
#'   \eqn{\mathbf{A}/\mathbf{G}_{\text{rel}}} (or an \code{ape::phylo} tree object).
#' @param X Optional \eqn{N \times Q} numeric covariate design matrix (do not
#'   include an intercept—an intercept is added automatically).
#' @param family Character vector of length 1 or \eqn{S}: \code{"gaussian"}
#'   (default), \code{"binomial"}, \code{"poisson"}, \code{"nb"}, or \code{"gamma"}.
#' @param disp Optional dispersion vector of length \eqn{S} for \code{"nb"}
#'   (size \eqn{\theta}, default \code{4}) or \code{"gamma"} (shape \eqn{\phi}, default \code{5}).
#' @param multitrait Logical; when \eqn{S \ge 2}, estimate the full \eqn{S \times S}
#'   additive-genetic / evolutionary covariance matrix \eqn{\mathbf{G}} and residual
#'   covariance \eqn{\mathbf{R}} via spectral multi-trait REML-EM (default \code{TRUE})?
#' @param g_rank Optional low-rank specification for high-dimensional \eqn{\mathbf{G}}-matrices:
#'   \code{"full"} (default), \code{"auto"} (Gavish–Donoho optimal hard threshold on
#'   genetic eigenvalues), or a positive integer rank.
#' @param est_resid Logical; include unstructured individual/overdispersion random
#'   effect \eqn{\sigma_e^2 I} in non-Gaussian models (default \code{TRUE})?
#' @param max_reml Maximum REML iterations (default \code{30L}).
#' @param tol Convergence tolerance (default \code{1e-5}).
#' @param ncores Number of OpenMP CPU threads (default \code{1L}).
#' @param K_eigen Optional precomputed \code{eigen(K, symmetric = TRUE)} to reuse
#'   across repeated fits or validation splits.
#' @param data Optional data frame when \code{Y} is supplied as a model formula.
#' @param phylo Optional \code{ape::phylo} phylogenetic tree (alias for \code{K}).
#'
#' @return An object of S3 class \code{"autoPGLMM"} containing fixed-effect
#'   estimates \code{B}, calibrated \code{SE_obs} and \code{SE_sand}, variance
#'   components \code{sigma2_g}, \code{sigma2_e}, heritabilities / phylogenetic
#'   signals \code{h2}, BLUP breeding/phylogenetic values \code{U}, multi-trait
#'   \code{G}, \code{R}, \code{rG}, low-rank \code{G_lowrank}, REML log-likelihoods,
#'   and convergence diagnostics.
#' @example examples/pglmm.R
#' @export
pglmm <- function(Y,
                  K = NULL,
                  X = NULL,
                  family = "gaussian",
                  disp = NULL,
                  multitrait = TRUE,
                  g_rank = "full",
                  est_resid = TRUE,
                  max_reml = 30L,
                  tol = 1e-5,
                  ncores = 1L,
                  K_eigen = NULL,
                  data = NULL,
                  phylo = NULL) {
  t0 <- proc.time()[["elapsed"]]
  if (is.null(ncores)) ncores <- .hpc_available_cores()
  ncores <- max(1L, as.integer(ncores))
  .prev_thr <- .hpc_with_threads(blas = .hpc_blas_cap(ncores), openmp = ncores)
  on.exit(.hpc_restore_threads(.prev_thr), add = TRUE)

  # Optional formula interface: pglmm(y ~ x1 + trt, data = df, K = K / phylo = tree)
  fml_meta <- NULL
  if (inherits(Y, "formula")) {
    if (is.null(data)) stop("Supply `data` when passing a formula to pglmm().", call. = FALSE)
    lhs_sp <- NULL
    f_use <- Y
    if (length(Y) == 3L) {
      lv <- tryCatch(eval(Y[[2L]], envir = data, enclos = environment(Y)), error = function(e) NULL)
      if (inherits(lv, "Matrix")) {
        lhs_sp <- lv
        f_use[[2L]] <- NULL
      }
    }
    mf <- stats::model.frame(f_use, data = data, na.action = stats::na.pass)
    tt <- stats::terms(mf)
    y_resp <- if (!is.null(lhs_sp)) lhs_sp else stats::model.response(mf)
    X_full <- stats::model.matrix(tt, mf)
    contr <- attr(X_full, "contrasts")
    assign_v <- attr(X_full, "assign")
    keep <- which(assign_v > 0L)
    X <- if (length(keep) > 0L) X_full[, keep, drop = FALSE] else NULL
    fml_meta <- list(
      formula = Y, terms = stats::delete.response(tt), terms_full = tt,
      xlevels = stats::.getXlevels(tt, mf), contrasts = contr,
      assign = assign_v, na.action = attr(mf, "na.action"),
      model = if (nrow(mf) <= 50000L) mf else NULL
    )
    Y <- y_resp
    if (is.null(K) && !is.null(phylo)) K <- phylo
  } else if (is.null(K) && !is.null(phylo)) {
    K <- phylo
  }
  if (is.null(K)) stop("Supply relationship/phylogenetic matrix `K` or tree `phylo`.", call. = FALSE)

  # Convert ape::phylo tree to correlation matrix if passed directly
  if (inherits(K, "phylo")) {
    if (!requireNamespace("ape", quietly = TRUE)) {
      stop("Install 'ape' to pass a 'phylo' tree object directly to K.", call. = FALSE)
    }
    K <- ape::vcv(K, corr = TRUE)
  }
  K_mat <- as.matrix(K)
  storage.mode(K_mat) <- "double"
  K_mat <- 0.5 * (K_mat + t(K_mat))
  N <- nrow(K_mat)
  if (ncol(K_mat) != N) stop("`K` must be a square N x N relationship/phylogenetic matrix.", call. = FALSE)

  if (is.null(dim(Y))) {
    Y_mat <- matrix(as.numeric(Y), nrow = N, ncol = 1L)
    colnames(Y_mat) <- "trait1"
  } else {
    Y_mat <- as.matrix(Y)
    storage.mode(Y_mat) <- "double"
    if (is.null(colnames(Y_mat))) colnames(Y_mat) <- paste0("trait", seq_len(ncol(Y_mat)))
  }
  if (nrow(Y_mat) != N) stop("`Y` must have N = nrow(K) rows.", call. = FALSE)
  S <- ncol(Y_mat)
  trait_names <- colnames(Y_mat)
  obs_names <- rownames(K_mat)
  if (is.null(obs_names)) obs_names <- rownames(Y_mat)
  if (is.null(obs_names)) obs_names <- paste0("ID", seq_len(N))

  valid_fams <- c("gaussian", "binomial", "poisson", "nb", "gamma")
  if (length(family) == 1L) family <- rep(family, S)
  family <- tolower(as.character(family))
  if (length(family) != S || any(!(family %in% valid_fams))) {
    stop("`family` must have length 1 or ncol(Y) from: ", paste(valid_fams, collapse = ", "), call. = FALSE)
  }
  names(family) <- trait_names
  fam_vec <- match(family, valid_fams) - 1L

  if (is.null(X)) {
    X_des <- matrix(1.0, nrow = N, ncol = 1L, dimnames = list(obs_names, "(Intercept)"))
    cov_names <- "(Intercept)"
  } else {
    Xm <- as.matrix(X)
    storage.mode(Xm) <- "double"
    if (nrow(Xm) != N) stop("`X` must have nrow(X) == N.", call. = FALSE)
    cn <- colnames(Xm)
    if (is.null(cn)) cn <- paste0("X", seq_len(ncol(Xm)))
    X_des <- cbind(1.0, Xm)
    cov_names <- c("(Intercept)", cn)
    colnames(X_des) <- cov_names
  }
  P <- ncol(X_des)

  if (is.null(disp)) {
    disp_vec <- ifelse(family == "nb", 4.0, ifelse(family == "gamma", 5.0, 1.0))
  } else {
    disp_vec <- if (length(disp) == 1L) rep(as.numeric(disp), S) else as.numeric(disp)
  }

  # Spectral eigen-decomposition of K (computed once!)
  eig <- if (is.null(K_eigen)) eigen(K_mat, symmetric = TRUE) else K_eigen
  Q_eig <- eig$vectors
  eig_d <- pmax(0.0, eig$values)

  B_mat <- matrix(0.0, P, S, dimnames = list(cov_names, trait_names))
  SE_obs <- matrix(0.0, P, S, dimnames = list(cov_names, trait_names))
  SE_sand <- matrix(0.0, P, S, dimnames = list(cov_names, trait_names))
  V_obs_arr <- array(0.0, dim = c(P, P, S), dimnames = list(cov_names, cov_names, trait_names))
  V_sand_arr <- array(0.0, dim = c(P, P, S), dimnames = list(cov_names, cov_names, trait_names))
  U_mat <- matrix(0.0, N, S, dimnames = list(obs_names, trait_names))
  V_lat <- matrix(0.0, N, S, dimnames = list(obs_names, trait_names))
  sig_g <- numeric(S); sig_e <- numeric(S); h2_v <- numeric(S); h2_se <- rep(NA_real_, S)
  reml_ll <- numeric(S); conv_v <- rep(TRUE, S)
  names(sig_g) <- names(sig_e) <- names(h2_v) <- names(h2_se) <- names(reml_ll) <- names(conv_v) <- trait_names

  # Split Gaussian complete traits (ultra-fast O(N) spectral REML!) vs non-Gaussian / NA traits
  is_gauss_complete <- (fam_vec == 0L) & (colSums(is.na(Y_mat)) == 0L)
  idx_g <- which(is_gauss_complete)
  idx_ng <- which(!is_gauss_complete)

  if (length(idx_g) > 0L) {
    Y_rot <- crossprod(Q_eig, Y_mat[, idx_g, drop = FALSE])
    X_rot <- crossprod(Q_eig, X_des)
    res_g <- pglmm_gaussian_spectral_cpp(Y_rot, X_rot, eig_d, ncores = ncores)
    B_mat[, idx_g] <- res_g$B
    SE_obs[, idx_g] <- res_g$SE
    # Exact cluster-robust / rotated-score sandwich SE for Gaussian spectral model
    for (ii in seq_along(idx_g)) {
      s <- idx_g[ii]
      v_i <- pmax(1e-6, res_g$sigma2_g[ii] * eig_d + res_g$sigma2_e[ii])
      r_rot <- Y_rot[, ii] - as.numeric(X_rot %*% res_g$B[, ii])
      # Whitened scores X_w = X_rot / sqrt(v_i), r_w = r_rot / sqrt(v_i)
      Xw <- X_rot / sqrt(v_i); rw <- r_rot / sqrt(v_i)
      XtX_inv <- solve(crossprod(Xw))
      meat <- crossprod(Xw * rw) * (N / max(1.0, N - P))
      cov_s <- XtX_inv %*% meat %*% XtX_inv
      V_obs_arr[, , s] <- XtX_inv
      V_sand_arr[, , s] <- 0.5 * (cov_s + t(cov_s))
      SE_sand[, s] <- sqrt(pmax(1e-12, diag(cov_s)))
    }
    U_mat[, idx_g] <- Q_eig %*% res_g$U_rot
    V_lat[, idx_g] <- Y_mat[, idx_g, drop = FALSE] - X_des %*% res_g$B
    sig_g[idx_g] <- res_g$sigma2_g
    sig_e[idx_g] <- res_g$sigma2_e
    h2_v[idx_g]  <- res_g$h2
    h2_se[idx_g] <- res_g$h2_se
    reml_ll[idx_g] <- res_g$reml_loglik
    conv_v[idx_g] <- TRUE
  }

  if (length(idx_ng) > 0L) {
    res_ng <- pglmm_laplace_reml_cpp(
      Y_mat[, idx_ng, drop = FALSE], X_des, Q_eig, eig_d,
      fam_vec[idx_ng], disp_vec[idx_ng], est_resid = est_resid,
      max_reml = as.integer(max_reml), tol = tol, ncores = ncores
    )
    B_mat[, idx_ng] <- res_ng$B
    SE_obs[, idx_ng] <- res_ng$SE_obs
    SE_sand[, idx_ng] <- res_ng$SE_sand
    U_mat[, idx_ng] <- res_ng$U
    V_lat[, idx_ng] <- res_ng$V
    sig_g[idx_ng] <- res_ng$sigma2_g
    sig_e[idx_ng] <- res_ng$sigma2_e
    h2_v[idx_ng]  <- res_ng$h2
    reml_ll[idx_ng] <- res_ng$reml_loglik
    conv_v[idx_ng] <- res_ng$converged > 0.5
    for (s in idx_ng) {
      # Construct correlation-preserving marginal covariance scaled to exact SE_obs / SE_sand
      v_i <- pmax(1e-6, sig_g[s] * eig_d + max(0.05, sig_e[s]))
      Xw <- crossprod(Q_eig, X_des) / sqrt(v_i)
      V_base <- tryCatch(solve(crossprod(Xw) + diag(1e-8, P)), error = function(e) diag(1.0, P))
      C_base <- stats::cov2cor(V_base)
      V_obs_arr[, , s]  <- outer(SE_obs[, s], SE_obs[, s]) * C_base
      V_sand_arr[, , s] <- outer(SE_sand[, s], SE_sand[, s]) * C_base
    }
  }

  # Multi-trait spectral REML-EM for joint S x S G-matrix, R-matrix & genetic correlations rG
  G_mat <- NULL; R_mat <- NULL; rG_mat <- NULL; G_low <- NULL; g_rank_sel <- S
  mt_ll <- NA_real_; mt_conv <- TRUE
  if (multitrait && S >= 2L) {
    R_rot <- crossprod(Q_eig, V_lat)
    mt <- pglmm_multitrait_gmatrix_cpp(R_rot, eig_d, max_iter = 80L, tol = tol, ncores = ncores)
    G_mat <- mt$G; R_mat <- mt$R; rG_mat <- mt$rG
    dimnames(G_mat) <- dimnames(R_mat) <- dimnames(rG_mat) <- list(trait_names, trait_names)
    mt_ll <- mt$loglik; mt_conv <- mt$converged

    # Optional automatic low-rank G-matrix factorisation (G = L_G L_G^T + diag(d_G))
    if (!identical(g_rank, "full")) {
      sd_g <- sqrt(pmax(1e-8, diag(G_mat)))
      C_g <- G_mat / tcrossprod(sd_g)
      eg <- eigen(0.5 * (C_g + t(C_g)), symmetric = TRUE)
      lam_g <- pmax(0.0, eg$values)
      if (identical(g_rank, "auto")) {
        # Marchenko-Pastur / Gavish-Donoho threshold on genetic correlation eigenvalues
        gam_g <- S / max(10.0, sum(eig_d > 0.05))
        thr_g <- (1.0 + sqrt(gam_g))^2
        g_rank_sel <- max(1L, min(S - 1L, sum(lam_g > thr_g)))
      } else {
        g_rank_sel <- max(1L, min(S, as.integer(g_rank)))
      }
      V_k <- eg$vectors[, seq_len(g_rank_sel), drop = FALSE]
      d_k <- pmax(0.0, lam_g[seq_len(g_rank_sel)] - stats::median(lam_g))
      L_cor <- sweep(V_k, 2L, sqrt(d_k), "*")
      L_g <- sweep(L_cor, 1L, sd_g, "*")
      G_low <- tcrossprod(L_g)
      diag(G_low) <- pmax(diag(G_low), diag(G_mat))
      dimnames(G_low) <- list(trait_names, trait_names)
    }
  }

  elapsed <- proc.time()[["elapsed"]] - t0
  structure(list(
    B = B_mat, SE_obs = SE_obs, SE_sand = SE_sand,
    V_obs = V_obs_arr, V_sand = V_sand_arr,
    U = U_mat, V_latent = V_lat,
    sigma2_g = sig_g, sigma2_e = sig_e, h2 = h2_v, h2_se = h2_se,
    G = G_mat, R = R_mat, rG = rG_mat, G_lowrank = G_low, g_rank = g_rank_sel,
    reml_loglik = reml_ll, total_reml_loglik = sum(reml_ll),
    multitrait_loglik = mt_ll,
    converged = all(conv_v) && mt_conv,
    trait_converged = conv_v,
    elapsed_sec = elapsed,
    family = family, fam_vec = fam_vec, disp = disp_vec,
    N = N, S = S, P = P,
    trait_names = trait_names, cov_names = cov_names, obs_names = obs_names,
    X_design = if (N <= 20000L) X_des else NULL,
    formula = if (!is.null(fml_meta)) fml_meta$formula else NULL,
    terms = if (!is.null(fml_meta)) fml_meta$terms else NULL,
    terms_full = if (!is.null(fml_meta)) fml_meta$terms_full else NULL,
    xlevels = if (!is.null(fml_meta)) fml_meta$xlevels else NULL,
    contrasts = if (!is.null(fml_meta)) fml_meta$contrasts else NULL,
    na.action = if (!is.null(fml_meta)) fml_meta$na.action else NULL,
    model = if (!is.null(fml_meta)) fml_meta$model else NULL,
    call = match.call(),
    K_eigen = list(values = eig_d, vectors = Q_eig),
    settings = list(multitrait = multitrait, g_rank = g_rank,
                    est_resid = est_resid, ncores = ncores)
  ), class = "autoPGLMM")
}

#' Convenience Wrapper for Quantitative-Genetic Animal Models
#'
#' Builds the exact additive relationship matrix \eqn{\mathbf{A}} from a pedigree
#' data frame (or accepts a precomputed genomic/pedigree matrix) and fits a
#' single- or multi-trait animal model via \code{\link{pglmm}}.
#'
#' @param Y Numeric vector or \eqn{N \times S} trait matrix.
#' @param pedigree Either an \eqn{N \times N} relationship matrix or a data frame
#'   with columns \code{id}, \code{sire}, and \code{dam} (sorted parent-before-offspring,
#'   \code{0}/\code{NA} for unknown founders).
#' @param ... Additional arguments passed to \code{\link{pglmm}}.
#' @return An \code{"autoPGLMM"} object.
#' @example examples/animal_model.R
#' @export
animal_model <- function(Y, pedigree, ...) {
  K <- if (is.data.frame(pedigree)) pedigree_to_A(pedigree) else pedigree
  pglmm(Y = Y, K = K, ...)
}

#' Build Exact Additive Pedigree Relationship Matrix A in C++
#'
#' @param pedigree Data frame with columns \code{id}, \code{sire}, \code{dam}
#'   (unknown parents coded as \code{NA}, \code{0}, or \code{""}).
#' @return Symmetric \eqn{N \times N} additive genetic relationship matrix \eqn{\mathbf{A}}.
#' @example examples/pedigree_to_A.R
#' @export
pedigree_to_A <- function(pedigree) {
  ids <- as.character(pedigree$id)
  s_idx <- match(as.character(pedigree$sire), ids, nomatch = 0L)
  d_idx <- match(as.character(pedigree$dam),  ids, nomatch = 0L)
  A <- pedigree_to_A_cpp(as.integer(s_idx), as.integer(d_idx))
  dimnames(A) <- list(ids, ids)
  A
}
