# ==============================================================================
# Analytical Wald Omnibus Test
# ==============================================================================

# Columns of beta that belong to one covariate.
#
# The recorded term grouping (see prepare_covariates()) is authoritative when
# present: it is the only thing that knows the two dummies of a three-level
# factor are one variable. Substring matching remains as a fallback for models
# fitted before the grouping was recorded, or built by hand, but it is exactly
# what the grouping exists to replace — `grep("Age", ...)` also captures
# `Age_Decades` and would silently test two covariates as one — so it warns
# when it lands on columns from more than one apparent variable.
.wald_term_columns <- function(params, term_name) {
  col_names <- colnames(params$beta)
  terms     <- params$terms

  if (!is.null(terms) && length(terms) == ncol(params$beta)) {
    idx <- which(terms == term_name)
    if (length(idx)) return(idx)
    # A user may name a single dummy column ("Marital.Single") rather than the
    # variable; honour that, but keep it to the columns actually named.
    idx <- which(col_names == term_name)
    if (length(idx)) return(idx)
    stop(sprintf("Covariate '%s' not found. Available: %s",
                 term_name, paste(unique(setdiff(terms, "Intercept")),
                                  collapse = ", ")), call. = FALSE)
  }

  idx <- grep(term_name, col_names, fixed = TRUE)
  if (length(idx) == 0L) stop("Variable name not found.")
  if (length(idx) > 1L)
    warning(sprintf(paste0(
      "Matched %d columns (%s) by name for covariate '%s'; this model carries ",
      "no term grouping, so the match may span more than one variable. Refit ",
      "to record it."),
      length(idx), paste(col_names[idx], collapse = ", "), term_name),
      call. = FALSE)
  idx
}

#' Analytical Wald Test for a Single Covariate
#'
#' @description
#' Does this covariate predict class membership at all? This test answers
#' with one Wald chi-squared statistic for all of the covariate's
#' coefficients at once: the null hypothesis is that it has no effect on
#' membership in any class relative to the reference class. The degrees of
#' freedom are (classes - 1) x (the covariate's columns).
#'
#' The test uses the variance the model was fitted with (see
#' [covariate_se]) and names it in the `Method` column. For small samples or
#' heavily overlapping classes, [wald_omnibus_test()] runs the same test on
#' bootstrapped standard errors from [bootstrap_covariates()]. To test any
#' other hypothesis about the coefficients, such as two classes sharing a
#' coefficient or a coefficient taking a stated value, use [wald_test()];
#' with every one of this covariate's coefficients set to zero it gives this
#' same statistic.
#'
#' A caveat for any Wald test of a strong effect: under the Hauck-Donner
#' phenomenon a coefficient large enough to nearly separate a class drives
#' the Wald statistic back towards zero. A non-significant test standing
#' beside large coefficients is therefore a warning, not a green light; a
#' likelihood-ratio or bootstrap test settles it.
#'
#' @param model A fitted model with class predictors, from
#'   [fit_mixture()]`(predictors = )` or [add_covariates()].
#' @param term_name The name of the covariate to test, as supplied to the
#'   model. For a factor this is the variable, not one of its dummy columns:
#'   naming a three-level `Marital` tests both of its contrasts jointly,
#'   which is the point of the test. Naming a single column
#'   (`"Marital.Single"`) tests that column alone.
#' @param ref_class The reference class. Default `1`.
#'
#' @return A single-row data frame with columns `Covariate`, `Wald_Chi2`,
#'   `df`, `p_value`, and `Method`, the name of the variance estimator behind
#'   the statistic.
#'
#' @examples
#' set.seed(1)
#' X <- matrix(rbinom(500, 1, 0.5), nrow = 100)
#' Z <- matrix(rnorm(100), nrow = 100)
#' colnames(Z) <- "age"
#' fit <- fit_mixture(X, n_classes = 3, measurement = "binary",
#'                    predictors = Z, n_init = 5)
#' analytical_wald_test(fit, term_name = "age")
#'
#' @export
analytical_wald_test <- function(model, term_name, ref_class = 1) {
  model <- .class_regression_view(model)
  if (is.null(model$sm) || !inherits(model$sm, "covariate"))
    .stop_no_covariates("analytical_wald_test", model)

  K <- model$n_components

  if (!is.numeric(ref_class) || length(ref_class) != 1 ||
      ref_class < 1 || ref_class > K)
    stop(sprintf(
      "ref_class must be an integer between 1 and %d. Got: %s",
      K, ref_class
    ))

  # K=1 means no contrasts can be formed (there is only one class).
  if (K == 1)
    stop("analytical_wald_test requires at least 2 classes. Got n_components = 1.")

  target_col_idx <- .wald_term_columns(model$sm$parameters, term_name)
  stat <- .wald_omnibus_core(model$sm$parameters, K, ref_class, target_col_idx,
                             target = model$sm$target,
                             intercept = !isFALSE(model$sm$intercept))

  result <- data.frame(
    Covariate = term_name,
    Wald_Chi2 = round(stat$W, 3),
    df        = stat$df,
    p_value   = stat$p_value,
    Method    = stat$method
  )
  class(result) <- c("mixture_wald", "data.frame")
  return(result)
}

# Wald statistic for the joint null that a set of beta columns has no effect on
# class membership, i.e. that every contrast against the reference class is zero
# for every one of those columns. df is (K-1) x (columns),
# which for a k-level factor is (K-1) x (k-1).
#
# The variance is whichever one the model was fitted with, so the test inherits
# the step-3 correction automatically (see covariate_se()); it is named in the
# return value so a printed statistic can say which one produced it.
.wald_omnibus_core <- function(params, K, ref_class, cols, target = NULL,
                               intercept = TRUE) {
  V_robust <- params$V_robust
  if (!is.null(V_robust)) {
    Sigma_full  <- V_robust
    test_method <- params$V_method %||% "Survey-robust"
  } else {
    H <- params$hessian
    if (is.null(H) || all(H == 0)) stop("Hessian matrix is missing. Refit the model.")
    # Free block inverted on its own; the padded K*D matrix never meets
    # pinv() (see .covariate_sigma_full() for the failure that avoids).
    Sigma_full  <- .covariate_sigma_full(params$beta, H)
    test_method <- params$V_method %||% "Q-function Hessian"
  }

  D            <- ncol(params$beta)
  total_params <- K * D
  test_classes <- setdiff(1:K, ref_class)
  # Under a binomial (target vs the rest) model a slope has one free value,
  # the target's slope against the rest: contrasts between two non-target
  # classes are fixed at zero, and every non-target class against the target
  # is the same number. So a slope column is tested once, target against a
  # non-target class, and the test of a predictor has df 1 per column.
  pairs <- expand.grid(v = cols, c = test_classes)
  pairs$r <- ref_class
  if (!is.null(target) && K >= 3L) {
    slope <- !(pairs$v == 1L & isTRUE(intercept))
    r0 <- if (ref_class != target) ref_class else setdiff(seq_len(K), target)[1L]
    sv <- unique(pairs$v[slope])
    pairs <- rbind(pairs[!slope, , drop = FALSE],
                   if (length(sv)) data.frame(v = sv, c = target, r = r0))
    pairs <- pairs[order(match(pairs$v, cols)), , drop = FALSE]
  }
  num_tests    <- nrow(pairs)

  C   <- matrix(0, nrow = num_tests, ncol = total_params)
  for (i in seq_len(num_tests)) {
    C[i, (pairs$c[i] - 1) * D + pairs$v[i]] <- 1
    C[i, (pairs$r[i] - 1) * D + pairs$v[i]] <- -1
  }

  diff_beta <- C %*% as.vector(t(params$beta))
  V_cov     <- C %*% Sigma_full %*% t(C)

  # Safe matrix inversion
  W  <- as.numeric(t(diff_beta) %*% .pinv_scaled(V_cov) %*% diff_beta)
  list(W = W, df = num_tests,
       p_value = pchisq(W, df = num_tests, lower.tail = FALSE),
       method = test_method)
}

#' @export
print.mixture_wald <- function(x, ...) {
  cat("=========================================================\n")
  if (is.null(x$Covariate)) {
    cat("                WALD TEST (CONSTRAINTS)                  \n")
    cat("=========================================================\n")
  } else {
    cat("                 WALD TEST (COVARIATE)                   \n")
    cat("=========================================================\n")
    cat(sprintf("  Covariate : %s\n", x$Covariate))
  }
  cat(sprintf("  Method    : %s\n", x$Method))
  cat("---------------------------------------------------------\n")
  cat(sprintf("  Wald \u03c7\u00b2(%d) = %.3f,  p%s\n",
              x$df, x$Wald_Chi2,
              if (x$p_value < 0.001) " < .001"
              else sprintf(" = %.3f", x$p_value)))
  cat("=========================================================\n")
  invisible(x)
}
