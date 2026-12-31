#' @keywords internal
#' @example examples/autoPGLMM-package.R
"_PACKAGE"

#' @useDynLib autoPGLMM, .registration = TRUE
#' @importFrom Rcpp sourceCpp
NULL

#' Print and Summary Methods for autoPGLMM Fits
#'
#' @param x,object An \code{"autoPGLMM"} object.
#' @param ... Unused.
#' @name autoPGLMM_methods
#' @example examples/autoPGLMM_methods.R
#' @export
print.autoPGLMM <- function(x, ...) {
  cat("autoPGLMM fit (phylogenetic / animal-model GLMM)\n")
  cat(sprintf("  Observations: %d | Traits: %d | Fixed terms: %d | Converged: %s (%.3fs)\n",
              x$N, x$S, x$P, x$converged, x$elapsed_sec))
  cat(sprintf("  Total REML log-likelihood: %.2f | Mean h2/signal: %.3f (range %.3f..%.3f)\n",
              x$total_reml_loglik, mean(x$h2), min(x$h2), max(x$h2)))
  if (!is.null(x$G)) {
    cat(sprintf("  Multi-trait G-matrix: %dx%d (rank=%s -> %d) | mean |rG|=%.3f\n",
                x$S, x$S, as.character(x$settings$g_rank), x$g_rank,
                mean(abs(x$rG[upper.tri(x$rG)]))))
  }
  invisible(x)
}

#' @rdname autoPGLMM_methods
#' @export
summary.autoPGLMM <- function(object, ...) {
  print.autoPGLMM(object, ...)
  cat("\nHeritability / phylogenetic signal summary:\n")
  h_df <- heritability(object)
  print(h_df[seq_len(min(10L, nrow(h_df))), , drop = FALSE], row.names = FALSE)
  invisible(object)
}

#' Plot Heritabilities, Genetic Correlation G-Matrix, or Fixed-Effect Forest Plot
#'
#' @param x An \code{"autoPGLMM"} object.
#' @param type \code{"heritability"} (default), \code{"g_matrix"} (genetic /
#'   evolutionary correlation heatmap), or \code{"fixed"} (95\% CI forest plot).
#' @param ... Unused.
#' @return A \code{ggplot} object.
#' @example examples/plot.autoPGLMM.R
#' @export
plot.autoPGLMM <- function(x, type = c("heritability", "g_matrix", "fixed"), ...) {
  if (!requireNamespace("ggplot2", quietly = TRUE)) {
    stop("Install 'ggplot2' to plot autoPGLMM objects.", call. = FALSE)
  }
  Trait <- Trait1 <- Trait2 <- h2 <- lower <- upper <- rG <- Label <- estimate <- NULL
  type <- match.arg(type)
  if (type == "heritability") {
    df <- heritability(x)
    df$Trait <- factor(df$trait, levels = df$trait[order(df$h2)])
    p <- ggplot2::ggplot(df, ggplot2::aes(x = h2, y = Trait)) +
      ggplot2::geom_col(fill = "#00798c", width = 0.65) +
      ggplot2::coord_cartesian(xlim = c(0, 1)) +
      ggplot2::labs(title = "Estimated Heritability / Phylogenetic Signal",
                    x = expression(hat(h)^2 ~ "or Pagel's" ~ hat(rho)), y = NULL) +
      ggplot2::theme_minimal(base_size = 10)
    if (any(is.finite(df$se))) {
      p <- p + ggplot2::geom_errorbar(ggplot2::aes(xmin = lower, xmax = upper),
                                      width = 0.25, orientation = "y", color = "#0f2537")
    }
    return(p)
  } else if (type == "g_matrix") {
    if (is.null(x$rG)) stop("Multi-trait G-matrix requires >= 2 traits with multitrait = TRUE.", call. = FALSE)
    nm <- colnames(x$rG)
    df <- data.frame(
      Trait1 = factor(rep(nm, times = length(nm)), levels = nm),
      Trait2 = factor(rep(nm, each = length(nm)), levels = rev(nm)),
      rG = as.numeric(x$rG)
    )
    return(
      ggplot2::ggplot(df, ggplot2::aes(x = Trait1, y = Trait2, fill = rG)) +
        ggplot2::geom_tile(color = "white", linewidth = 0.3) +
        ggplot2::scale_fill_gradient2(low = "#c84b31", mid = "#fcfdfe", high = "#00798c",
                                      midpoint = 0, limits = c(-1, 1), name = "r_G") +
        ggplot2::labs(title = "Additive Genetic / Evolutionary Correlation Matrix (G)",
                      x = NULL, y = NULL) +
        ggplot2::theme_minimal(base_size = 9.5) +
        ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 45, hjust = 1),
                       panel.grid = ggplot2::element_blank())
    )
  } else {
    ci <- confint.autoPGLMM(x, parm = "fixed")
    ci <- ci[ci$term != "(Intercept)", , drop = FALSE]
    if (nrow(ci) == 0L) stop("No non-intercept fixed effects to plot.", call. = FALSE)
    ci$Label <- paste(ci$trait, ":", ci$term)
    ci <- ci[seq_len(min(25L, nrow(ci))), , drop = FALSE]
    ci$Label <- factor(ci$Label, levels = rev(ci$Label))
    return(
      ggplot2::ggplot(ci, ggplot2::aes(x = estimate, y = Label)) +
        ggplot2::geom_vline(xintercept = 0, linetype = "dashed", color = "#4a5568") +
        ggplot2::geom_errorbar(ggplot2::aes(xmin = lower, xmax = upper),
                               width = 0.25, orientation = "y", color = "#00798c") +
        ggplot2::geom_point(size = 2.2, color = "#0f2537") +
        ggplot2::labs(title = "Fixed-Effect Estimates (95% Marginal REML CIs)",
                      x = "Estimate", y = NULL) +
        ggplot2::theme_minimal(base_size = 10)
    )
  }
}
