# =============================================================================
# ecosystem.R — Standard stats S3 Methods + emmeans, marginaleffects, DHARMa,
#               and broom Interoperability for autoPGLMM
# =============================================================================

#' @importFrom stats coef confint fitted formula logLik model.frame nobs
#'   predict simulate terms vcov
NULL

.onLoad <- function(libname, pkgname) {
  options(marginaleffects_model_classes = unique(c(
    getOption("marginaleffects_model_classes"), "autoPGLMM"
  )))
}

.pglmm_resolve_trait <- function(object, trait = 1L) {
  if (is.character(trait)) {
    idx <- match(trait[1L], object$trait_names)
    if (is.na(idx)) stop("Unknown trait '", trait[1L], "'.", call. = FALSE)
    return(idx)
  }
  as.integer(trait[1L])
}

.pglmm_family_obj <- function(fam_name) {
  switch(tolower(as.character(fam_name[1L])),
    gaussian = stats::gaussian(),
    binomial = stats::binomial(),
    poisson = stats::poisson(),
    nb = stats::poisson("log"),
    gamma = stats::Gamma("log"),
    stats::gaussian()
  )
}

#' Standard Extractor & Prediction Methods for autoPGLMM
#'
#' @param object,x,formula A fitted \code{"autoPGLMM"} object.
#' @param trait Integer index or character name of the trait (default \code{1L}).
#' @param type For \code{vcov()}: \code{"observed"} (default) or \code{"sandwich"}.
#'   For \code{predict()}: \code{"response"} or \code{"link"}.
#' @param newdata Optional new data frame or covariate matrix for \code{predict()}.
#' @param include_ranef Logical; add phylogenetic/breeding values \code{U} on
#'   training predictions (default \code{FALSE}, returning marginal fixed predictions).
#' @param nsim Number of response vectors to simulate in \code{simulate()}.
#' @param seed Optional RNG seed for \code{simulate()}.
#' @param ... Further arguments.
#' @name autoPGLMM_extractors
#' @example examples/autoPGLMM_extractors.R
#' @export
coef.autoPGLMM <- function(object, trait = NULL, ...) {
  if (is.null(trait)) {
    if (object$S == 1L) return(stats::setNames(as.numeric(object$B[, 1L]), object$cov_names))
    return(object$B)
  }
  idx <- .pglmm_resolve_trait(object, trait)
  stats::setNames(as.numeric(object$B[, idx]), object$cov_names)
}

#' @rdname autoPGLMM_extractors
#' @export
vcov.autoPGLMM <- function(object, trait = 1L, type = c("observed", "sandwich"), ...) {
  type <- match.arg(type)
  idx <- .pglmm_resolve_trait(object, trait)
  V <- if (type == "sandwich") object$V_sand[, , idx] else object$V_obs[, , idx]
  V <- as.matrix(V)
  dimnames(V) <- list(object$cov_names, object$cov_names)
  V
}

#' @rdname autoPGLMM_extractors
#' @export
fitted.autoPGLMM <- function(object, trait = 1L, include_ranef = TRUE, ...) {
  idx <- .pglmm_resolve_trait(object, trait)
  eta <- if (!is.null(object$X_design)) as.numeric(object$X_design %*% object$B[, idx]) else rep(object$B[1L, idx], object$N)
  if (isTRUE(include_ranef)) eta <- eta + as.numeric(object$U[, idx])
  .pglmm_family_obj(object$family[min(idx, length(object$family))])$linkinv(eta)
}

#' @rdname autoPGLMM_extractors
#' @export
predict.autoPGLMM <- function(object, newdata = NULL, trait = 1L,
                              type = c("response", "link"),
                              include_ranef = FALSE, ...) {
  type <- match.arg(type)
  idx <- .pglmm_resolve_trait(object, trait)
  b <- stats::setNames(as.numeric(object$B[, idx]), object$cov_names)
  if (is.null(newdata)) {
    eta <- if (!is.null(object$X_design)) as.numeric(object$X_design %*% b) else rep(b[1L], object$N)
    if (isTRUE(include_ranef)) eta <- eta + as.numeric(object$U[, idx])
  } else {
    if (!is.null(object$terms) && is.data.frame(newdata)) {
      mf <- stats::model.frame(object$terms, data = newdata, na.action = stats::na.pass, xlev = object$xlevels)
      Xm <- stats::model.matrix(object$terms, mf, contrasts.arg = object$contrasts)
    } else {
      Xm <- as.matrix(newdata)
      if (ncol(Xm) == length(b) - 1L && identical(names(b)[1L], "(Intercept)")) Xm <- cbind(`(Intercept)` = 1.0, Xm)
    }
    eta <- as.numeric(Xm %*% b)
  }
  if (type == "link") return(eta)
  .pglmm_family_obj(object$family[min(idx, length(object$family))])$linkinv(eta)
}

#' @rdname autoPGLMM_extractors
#' @export
nobs.autoPGLMM <- function(object, ...) as.integer(object$N)

#' @rdname autoPGLMM_extractors
#' @export
logLik.autoPGLMM <- function(object, ...) {
  structure(as.numeric(object$total_reml_loglik), nobs = as.integer(object$N),
            df = as.integer(object$P * object$S + 2L * object$S), class = "logLik")
}

#' @rdname autoPGLMM_extractors
#' @export
formula.autoPGLMM <- function(x, ...) {
  if (!is.null(x$formula)) return(x$formula)
  covs <- setdiff(x$cov_names, "(Intercept)")
  rhs <- if (length(covs)) paste(covs, collapse = " + ") else "1"
  stats::as.formula(paste(x$trait_names[1L], "~", rhs))
}

#' @rdname autoPGLMM_extractors
#' @export
terms.autoPGLMM <- function(x, ...) {
  if (!is.null(x$terms_full)) return(x$terms_full)
  stats::terms(formula.autoPGLMM(x))
}

#' @rdname autoPGLMM_extractors
#' @export
model.frame.autoPGLMM <- function(formula, ...) {
  if (!is.null(formula$model)) return(formula$model)
  if (!is.null(formula$X_design)) {
    covs <- setdiff(colnames(formula$X_design), "(Intercept)")
    return(as.data.frame(formula$X_design[, covs, drop = FALSE]))
  }
  stop("Model frame not stored.", call. = FALSE)
}

#' @rdname autoPGLMM_extractors
#' @export
simulate.autoPGLMM <- function(object, nsim = 1, seed = NULL, trait = 1L, ...) {
  if (!is.null(seed)) set.seed(seed)
  idx <- .pglmm_resolve_trait(object, trait)
  mu <- fitted.autoPGLMM(object, trait = idx, include_ranef = TRUE)
  fam <- tolower(object$family[min(idx, length(object$family))])
  n <- length(mu)
  draw_one <- function() {
    if (fam == "gaussian") stats::rnorm(n, mu, sqrt(max(1e-8, object$sigma2_e[idx])))
    else if (fam == "binomial") stats::rbinom(n, 1L, pmin(1 - 1e-12, pmax(1e-12, mu)))
    else if (fam == "poisson") stats::rpois(n, pmax(1e-12, mu))
    else if (fam == "nb") stats::rnbinom(n, mu = pmax(1e-12, mu), size = object$disp[idx])
    else if (fam == "gamma") stats::rgamma(n, shape = object$disp[idx], scale = pmax(1e-12, mu) / object$disp[idx])
    else stats::rnorm(n, mu, sqrt(max(1e-8, object$sigma2_e[idx])))
  }
  out <- as.data.frame(replicate(as.integer(nsim), draw_one(), simplify = FALSE))
  names(out) <- paste0("sim_", seq_len(as.integer(nsim)))
  out
}

#' @rawNamespace S3method(emmeans::recover_data, autoPGLMM)
recover_data.autoPGLMM <- function(object, ...) {
  if (is.null(object$terms)) {
    stop("emmeans requires a formula-fitted pglmm() model: pglmm(y ~ x + trt, data = df, K = K).", call. = FALSE)
  }
  fcall <- object$call
  fcall$formula <- object$formula
  trms <- stats::delete.response(terms.autoPGLMM(object))
  emmeans::recover_data(fcall, trms, object$na.action, frame = object$model, ...)
}

#' @rawNamespace S3method(emmeans::emm_basis, autoPGLMM)
emm_basis.autoPGLMM <- function(object, trms, xlev, grid,
                                trait = 1L, vcov. = NULL, ...) {
  idx <- .pglmm_resolve_trait(object, trait)
  mf <- stats::model.frame(trms, grid, na.action = stats::na.pass, xlev = xlev)
  X <- stats::model.matrix(trms, mf, contrasts.arg = object$contrasts)
  bhat <- coef.autoPGLMM(object, trait = idx)
  V <- if (is.null(vcov.)) vcov.autoPGLMM(object, trait = idx, type = "observed")
       else if (is.function(vcov.)) vcov.(object) else as.matrix(vcov.)
  nbasis <- matrix(NA_real_, 1L, 1L)
  df_v <- if (tolower(object$family[min(idx, length(object$family))]) == "gaussian") max(1L, object$N - object$P) else Inf
  misc <- emmeans::.std.link.labels(.pglmm_family_obj(object$family[min(idx, length(object$family))]), list())
  list(X = X, bhat = bhat, nbasis = nbasis, V = V,
       dffun = function(k, dfargs) dfargs$df, dfargs = list(df = df_v), misc = misc)
}

#' @rawNamespace S3method(marginaleffects::get_coef, autoPGLMM)
get_coef.autoPGLMM <- function(model, trait = 1L, ...) coef.autoPGLMM(model, trait = trait)

#' @rawNamespace S3method(marginaleffects::set_coef, autoPGLMM)
set_coef.autoPGLMM <- function(model, coefs, trait = 1L, ...) {
  out <- model
  idx <- .pglmm_resolve_trait(out, trait)
  cm <- intersect(rownames(out$B), names(coefs))
  out$B[cm, idx] <- coefs[cm]
  out
}

#' @rawNamespace S3method(marginaleffects::get_vcov, autoPGLMM)
get_vcov.autoPGLMM <- function(model, vcov = NULL, trait = 1L, ...) {
  if (is.character(vcov) && vcov %in% c("observed", "sandwich")) {
    return(vcov.autoPGLMM(model, trait = trait, type = vcov))
  }
  if (is.matrix(vcov)) return(vcov)
  vcov.autoPGLMM(model, trait = trait, type = "observed")
}

#' @rawNamespace S3method(marginaleffects::get_predict, autoPGLMM)
get_predict.autoPGLMM <- function(model, newdata, type = "response", trait = 1L, ...) {
  if (is.null(type) || identical(type, "invlink(link)")) type <- "response"
  pv <- predict.autoPGLMM(model, newdata = newdata, trait = trait, type = type, include_ranef = FALSE)
  data.frame(rowid = seq_len(nrow(newdata)), estimate = as.numeric(pv), stringsAsFactors = FALSE)
}

#' @rawNamespace S3method(insight::get_data, autoPGLMM)
get_data.autoPGLMM <- function(x, ...) {
  if (!is.null(x$model)) return(x$model)
  NULL
}

.pglmm_effects_sources <- function(mod, trait = 1L, vcov_type = "observed") {
  idx <- .pglmm_resolve_trait(mod, trait)
  fam_name <- tolower(as.character(mod$family[min(idx, length(mod$family))]))
  fam_eff <- switch(fam_name,
    gaussian = stats::gaussian(),
    binomial = stats::binomial(),
    poisson = stats::poisson(),
    nb = stats::quasipoisson("log"),
    gamma = stats::Gamma("log"),
    stats::gaussian()
  )
  f_fix <- formula.autoPGLMM(mod)
  df_eff <- model.frame.autoPGLMM(mod)
  df_eff$.pglmm_eff_y <- if (fam_eff$family == "binomial") rep(c(0, 1), length.out = nrow(df_eff)) else if (fam_eff$family == "quasibinomial") rep(0.5, nrow(df_eff)) else rep(1.0, nrow(df_eff))
  f_eff <- stats::update(f_fix, .pglmm_eff_y ~ .)
  cl <- call("glm", formula = f_eff, data = df_eff, family = fam_eff)
  if (!is.null(mod$contrasts)) cl$contrasts <- mod$contrasts
  list(
    formula = f_eff,
    call = cl,
    family = fam_eff,
    coefficients = coef.autoPGLMM(mod, trait = idx),
    vcov = as.matrix(vcov.autoPGLMM(mod, trait = idx, type = vcov_type))
  )
}

#' @rawNamespace S3method(effects::effSources, autoPGLMM)
effSources.autoPGLMM <- function(mod) {
  .pglmm_effects_sources(mod)
}

#' @rawNamespace S3method(effects::Effect, autoPGLMM)
Effect.autoPGLMM <- function(focal.predictors, mod, trait = 1L, vcov_type = "observed", ...) {
  src <- .pglmm_effects_sources(mod, trait = trait, vcov_type = vcov_type)
  effects::Effect.default(focal.predictors, mod, ..., sources = src)
}

#' @rawNamespace S3method(generics::tidy, autoPGLMM)
tidy.autoPGLMM <- function(x, conf.int = FALSE, conf.level = 0.95, type = "observed", ...) {
  ci <- confint.autoPGLMM(x, parm = "fixed", level = conf.level, type = type)
  out <- data.frame(trait = ci$trait, term = ci$term, estimate = ci$estimate,
                    std.error = ci$se, statistic = ci$z, p.value = ci$p_value,
                    stringsAsFactors = FALSE)
  if (isTRUE(conf.int)) { out$conf.low <- ci$lower; out$conf.high <- ci$upper }
  out
}

#' @rawNamespace S3method(generics::glance, autoPGLMM)
glance.autoPGLMM <- function(x, ...) {
  ll <- logLik.autoPGLMM(x)
  data.frame(nobs = x$N, traits = x$S, mean_h2 = mean(x$h2),
             logLik = as.numeric(ll), converged = x$converged, stringsAsFactors = FALSE)
}
