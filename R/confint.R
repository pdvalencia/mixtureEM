#' Confidence Intervals for Odds Ratios in a Mixture Model
#'
#' @description
#' Computes confidence intervals for the odds ratios of covariate effects on
#' latent class membership, using whichever analytical variance the model was
#' fitted with — see the \code{se} argument of \code{\link{fit_mixture}} and
#' \code{\link{covariate_se}}. The estimator used is named in the printed
#' output and carried in the \code{method} attribute of the result.
#' Bootstrapped standard errors from \code{\link{bootstrap_covariates}} can be
#' supplied instead, which is worth doing in small samples, when classes
#' overlap heavily, or as a check on the analytical intervals.
#'
#' @param object A fitted \code{mixture_model} object with a covariate
#'   structural model (fitted with \code{structural = "covariate"}).
#' @param parm A specification of which parameters are to be given confidence
#'   intervals. Currently ignored (intervals are returned for all covariate parameters).
#' @param level Numeric. The confidence level. Default is \code{0.95}.
#' @param boot_results Optional. A list returned by
#'   \code{\link{bootstrap_covariates}}. When provided, bootstrapped standard
#'   errors are used. When \code{NULL} (default), the analytical variance
#'   stored on the fitted model is used.
#' @param ref_class Integer. The reference latent class. Odds ratios for all
#'   other classes are expressed relative to this class. Default is \code{1}.
#' @param ... Currently unused. Present for S3 method compatibility.
#'
#' @return A named list with one data frame per predictor variable (including
#'   the intercept). Each data frame has columns `OR` (odds ratio), `Lower`,
#'   and `Upper` (confidence bounds), with one row per latent class. Values are
#'   returned at full precision and rounded only for display, so
#'   \code{log(confint(fit)$age$OR)} recovers the log-odds coefficient exactly.
#'
#'   For a latent transition model from [`fit_lta()`] with covariates, and for
#'   a [`fit_joint_classes()`] model, the result is instead one data frame
#'   with a row per coefficient: `parameter` (the label of
#'   [`vcov()`][vcov.mixture_model] and [`wald_test()`]), `estimate` and `se`
#'   (logit scale), `lower`, `upper`, and the odds ratio `OR` with `OR_lower`
#'   and `OR_upper`. There `parm` selects rows by label or position, and the
#'   covariance is the one the model was fitted with (`$se$method`).
#'
#' @seealso \code{\link[=coef.mixture_model]{coef}} for the coefficients
#'   themselves, on either scale, and \code{\link[=vcov.mixture_model]{vcov}}
#'   for their covariance matrix.
#'
#' @examples
#' set.seed(1)
#' X <- matrix(rbinom(500, 1, 0.5), nrow = 100)
#' Z <- matrix(rnorm(100), nrow = 100)
#' colnames(Z) <- "age"
#' fit <- fit_mixture(X, Y = Z, n_components = 2, measurement = "binary",
#'                    structural = "covariate",
#'                    n_steps = 3, correction = "ML", n_init = 5)
#'
#' # Analytical CIs (from Hessian)
#' confint(fit)
#'
#' \dontrun{
#' # Bootstrapped CIs
#' boot <- bootstrap_covariates(fit, X, Z, n_reps = 200)
#' confint(fit, boot_results = boot)
#' }
#'
#' @export
confint.mixture_model <- function(object, parm = NULL, level = 0.95,
                                  boot_results = NULL, ref_class = 1, ...) {
  object <- .class_regression_view(object)
  if (is.null(object$sm) || !inherits(object$sm, "covariate"))
    .stop_no_covariates("confint", object)

  K <- object$n_components

  if (!is.numeric(ref_class) || length(ref_class) != 1 ||
      ref_class < 1 || ref_class > K)
    stop(sprintf(
      "ref_class must be an integer between 1 and %d. Got: %s",
      K, ref_class
    ))

  D      <- ncol(object$sm$parameters$beta)
  z_crit <- qnorm(1 - (1 - level) / 2)

  # 1. Extract betas centered on ref_class
  betas     <- object$sm$parameters$beta
  betas_ref <- sweep(betas, 2, betas[ref_class, ], "-")

  # 2. Determine standard errors
  if (!is.null(boot_results)) {
    method <- "Bootstrap"

    # boot_betas is n_reps x K x D, centered on whatever ref_class was used
    # when bootstrap_covariates() was called.  Re-center on the requested
    # ref_class so SEs match the contrasts in betas_ref.
    boot_betas <- boot_results$boot_betas   # n_reps x K x D
    ref_mat    <- boot_betas[, ref_class, ] # n_reps x D

    boot_recentered <- boot_betas
    for (k in seq_len(K))
      boot_recentered[, k, ] <- boot_betas[, k, ] - ref_mat

    se <- apply(boot_recentered, c(2, 3), sd)

  } else {
    V_robust <- object$sm$parameters$V_robust
    if (!is.null(V_robust)) {
      method <- object$sm$parameters$V_method %||% "Survey-robust (linearization)"
      Sigma  <- V_robust
    } else {
      method <- object$sm$parameters$V_method %||% "Q-function Hessian"
      H <- object$sm$parameters$hessian
      if (is.null(H)) stop("Hessian missing. Refit model.")
      # Free block inverted on its own; the padded K*D matrix never meets
      # pinv() (see .covariate_sigma_full() for the failure that avoids).
      Sigma <- .covariate_sigma_full(betas, H)
    }
    se      <- matrix(0, nrow = K, ncol = D)
    clamped <- 0L
    for (c in seq_len(K)) {
      for (v in seq_len(D)) {
        idx_c   <- (c - 1L) * D + v
        idx_ref <- (ref_class - 1L) * D + v
        var_diff <- Sigma[idx_c, idx_c] + Sigma[idx_ref, idx_ref] -
          2 * Sigma[idx_c, idx_ref]
        # The clamp keeps an NaN out of the printed table, but a negative
        # contrast variance means the covariance matrix is not positive
        # semi-definite, and the zero-width interval it produces looks like a
        # precise estimate rather than a failure. Say so.
        scale <- max(1, abs(Sigma[idx_c, idx_c]), abs(Sigma[idx_ref, idx_ref]))
        if (is.finite(var_diff) && var_diff < -1e-8 * scale) clamped <- clamped + 1L
        se[c, v] <- sqrt(max(0, var_diff))
      }
    }
    if (clamped > 0L)
      warning(sprintf(paste("%d of %d standard errors came from a negative",
                            "variance and were set to zero, giving intervals of",
                            "zero width. The covariance matrix is not positive",
                            "semi-definite; refit with se = \"robust\" for",
                            "usable intervals."),
                      clamped, K * D))
  }

  # 3. Compute bounds on the log-OR scale, then exponentiate
  lower_beta <- betas_ref - z_crit * se
  upper_beta <- betas_ref + z_crit * se

  OR <- exp(betas_ref)
  LB <- exp(lower_beta)
  UB <- exp(upper_beta)

  # 4. Build result list (one data frame per predictor)
  cov_names <- colnames(betas)
  if (is.null(cov_names)) cov_names <- paste0("V", seq_len(D))

  unit                    <- object$unit_label %||% "Class"
  row_labels              <- paste(unit, seq_len(K))
  row_labels[ref_class]   <- paste(unit, ref_class, "(Ref)")

  res_list <- vector("list", D)
  names(res_list) <- cov_names

  # Full precision in the object; rounding is print.mixture_confint()'s job.
  # Rounding here destroyed three decimals of a stored result for no benefit,
  # and put a 0.001 floor under any comparison of these numbers -- larger than
  # the disagreements a test would want to measure.
  for (v in seq_len(D)) {
    df <- data.frame(OR    = OR[, v],
                     Lower = LB[, v],
                     Upper = UB[, v],
                     row.names = row_labels)
    res_list[[v]] <- df
  }

  # Attach metadata for the print method
  attr(res_list, "ref_class") <- ref_class
  attr(res_list, "level")     <- level
  attr(res_list, "method")    <- method
  attr(res_list, "unit")      <- unit
  class(res_list) <- c("mixture_confint", "list")

  return(res_list)
}

#' Covariance Matrix of the Class-Membership Coefficients
#'
#' @description
#' Returns the variance-covariance matrix of the multinomial-logit coefficients
#' for covariate effects on latent class membership, so that
#' \code{sqrt(diag(vcov(fit)))} gives their standard errors. This is the
#' log-scale companion to \code{\link[=confint.mixture_model]{confint}}, which
#' reports intervals on the odds-ratio scale — it exists so that the standard
#' errors can be got at directly, for reporting or for pooling estimates,
#' rather than reconstructed from an interval width.
#'
#' Which estimator it comes from depends on how the model was fitted: the
#' survey-robust or step-3 corrected covariance when one was computed, and the
#' Q-function Hessian otherwise. The estimator is named in the \code{method}
#' attribute, exactly as \code{confint()} reports it.
#'
#' @param object A fitted \code{mixture_model} object with a covariate
#'   structural model (fitted with \code{structural = "covariate"}).
#' @param ... Currently unused. Present for S3 method compatibility.
#'
#' @return A square numeric matrix over the free coefficients, of dimension
#'   \code{(K - 1) * D} where \code{K} is the number of classes and \code{D} the
#'   number of predictors including the intercept. Rows and columns are named
#'   \code{"Class k:predictor"}. The estimator's name is carried in the
#'   \code{method} attribute and the reference class in \code{ref_class}.
#'
#' @section Which contrast these are variances of:
#' One class is pinned at zero to identify the model, and the free coefficients
#' are the other \code{K - 1} classes relative to \strong{that} class. Which
#' class it is depends on the fit, because the classes are reordered by size
#' after estimation, so it is reported in the \code{ref_class} attribute rather
#' than fixed. This is not necessarily the same contrast as
#' \code{coef()}'s and \code{confint()}'s \code{ref_class} argument, which
#' defaults to class 1: pair these standard errors with
#' \code{coef(fit, exponentiate = FALSE, ref_class = attr(vcov(fit), "ref_class"))},
#' whose non-reference rows are then exactly the coefficients they belong to.
#'
#' For a latent transition model with covariates the matrix covers the
#' covariate coefficients [`lta_covariate_summary()`] prints, labelled
#' `"Initial Status k:term"`, `"Transition to Status k:term"` (or
#' `"Transition m to Status k:term"` when the transitions differ by occasion,
#' with `"from Status j"` when the effects differ by origin) and
#' `"Random intercept:term"`; a coefficient whose standard error that summary
#' prints as `NA` has `NA` variances. For a [`fit_joint_classes()`] model it
#' covers the rows of [`joint_coefficients()`]. In both, the attribute
#' `method` names the estimator.
#'
#' @seealso \code{\link[=coef.mixture_model]{coef}}, whose
#'   \code{exponentiate = FALSE} gives the coefficients these are the variances
#'   of, and \code{\link[=confint.mixture_model]{confint}}.
#'
#' @examples
#' set.seed(1)
#' X <- matrix(rbinom(500, 1, 0.5), nrow = 100)
#' Z <- matrix(rnorm(100), nrow = 100)
#' colnames(Z) <- "age"
#' fit <- fit_mixture(X, Y = Z, n_components = 2, measurement = "binary",
#'                    structural = "covariate",
#'                    n_steps = 3, correction = "ML", n_init = 5)
#' sqrt(diag(vcov(fit)))
#'
#' @export
vcov.mixture_model <- function(object, ...) {
  object <- .class_regression_view(object)
  if (is.null(object$sm) || !inherits(object$sm, "covariate"))
    .stop_no_covariates("vcov", object)

  K     <- object$n_components
  betas <- object$sm$parameters$beta
  D     <- ncol(betas)
  p     <- (K - 1L) * D
  if (p < 1L) stop("No free covariate coefficients.")

  # Everything upstream stores the K*D layout with the anchor class's block
  # padded out -- zeros in V_robust, a large negative diagonal in the Hessian.
  # That padding is not a variance, so it is dropped rather than returned as a
  # row of zeros a caller might take a square root of.
  #
  # Which block it is has to be found rather than assumed. `.fit_mnl()` pins the
  # last class, but `sort_model_classes()` then reorders the classes by size and
  # permutes `beta`, `hessian` and `V_robust` through the same index map, so on
  # a fitted object the anchor sits wherever the sort left it. It is the row of
  # `beta` that is identically zero, which is what pinning it means; the
  # fallback is the parameterisation's own default, for a model that never
  # reached the sort.
  anchor <- which(apply(betas, 1, function(r) all(r == 0)))
  if (length(anchor) != 1L) anchor <- K
  free <- setdiff(seq_len(K), anchor)
  idx  <- as.vector(vapply(free, function(k) ((k - 1L) * D + 1L):(k * D),
                           integer(D)))

  # Same preference order as confint(): a computed covariance beats an inverted
  # Hessian, so the two accessors can never disagree about which estimator the
  # fit carries.
  V_robust <- object$sm$parameters$V_robust
  if (!is.null(V_robust)) {
    method <- object$sm$parameters$V_method %||% "Survey-robust (linearization)"
    if (nrow(V_robust) < K * D)
      stop("Stored covariance is smaller than the coefficient vector. Refit model.")
    V <- V_robust[idx, idx, drop = FALSE]
  } else {
    method <- object$sm$parameters$V_method %||% "Q-function Hessian"
    H      <- object$sm$parameters$hessian
    if (is.null(H)) stop("Hessian missing. Refit model.")
    if (nrow(H) < K * D)
      stop("Stored covariance is smaller than the coefficient vector. Refit model.")
    # The free block inverted on its own, never the padded K*D matrix -- see
    # .covariate_sigma_full() for the failure that avoids.
    V <- .covariate_sigma_full(betas, H, anchor)[idx, idx, drop = FALSE]
  }

  cov_names <- colnames(betas) %||% paste0("V", seq_len(D))
  nms <- paste(rep(paste(object$unit_label %||% "Class", free), each = D),
               cov_names, sep = ":")
  dimnames(V) <- list(nms, nms)
  attr(V, "method")    <- method
  attr(V, "ref_class") <- anchor
  V
}

#' @export
print.mixture_confint <- function(x, ...) {
  ref_class <- attr(x, "ref_class")
  level     <- attr(x, "level")
  method    <- attr(x, "method")
  pct       <- paste0(round(level * 100), "%")

  cat("=========================================================\n")
  cat("        CONFIDENCE INTERVALS FOR ODDS RATIOS             \n")
  cat("=========================================================\n")
  cat(sprintf("Reference %-6s: %d\n", attr(x, "unit") %||% "Class", ref_class))
  cat(sprintf("Level           : %s   Method: %s\n", pct, method))
  cat("---------------------------------------------------------\n")
  cat(sprintf("  %-16s  %7s  %7s  %7s\n", "", "OR", "Lower", "Upper"))

  for (nm in names(x)) {
    cat(sprintf("\n%s\n", nm))
    df <- x[[nm]]
    for (i in seq_len(nrow(df))) {
      is_ref <- grepl("\\(Ref\\)", rownames(df)[i])
      if (is_ref) {
        cat(sprintf("  %-16s  %7.3f  %7s  %7s\n",
                    rownames(df)[i], df$OR[i], "-", "-"))
      } else {
        cat(sprintf("  %-16s  %7.3f  %7.3f  %7.3f\n",
                    rownames(df)[i], df$OR[i], df$Lower[i], df$Upper[i]))
      }
    }
  }
  cat("=========================================================\n")
  invisible(x)
}

# A class regression beside an outcome (a nested structural model: the
# one-step fit_mixture(predictors =, outcome =) or the joint step 3 of
# add_outcome(predictors =)) is reported from its `predictor` block, which
# holds the coefficients and their covariance as a lone one would.
.class_regression_view <- function(object) {
  sm <- object$sm
  if (inherits(sm, "nested") && inherits(sm$models$predictor, "covariate"))
    object$sm <- sm$models$predictor
  object
}

# coef(), vcov(), confint() and analytical_wald_test() report the class
# regression; a fit without class predictors has none. Say so, and say where
# the parameters it does have are reported.
.stop_no_covariates <- function(fn, object) {
  where <- if (inherits(object, c("gmm", "lcga"))) "growth_estimates()" else
    if (inherits(object, "higher_order"))
      "profile_table() (the profiles) and measurement_estimates() (the items)" else
    if (inherits(object, "lta_model"))
      "summary() (the statuses) and measurement_estimates() (the items)" else
    "measurement_estimates()"
  stop(sprintf(paste0("This fit has no class predictors, so %s() has no ",
                      "class-regression coefficients to report. Its parameters ",
                      "and their standard errors are in %s."), fn, where),
       call. = FALSE)
}

# Wald intervals from a labelled estimate vector and its covariance (the
# `list(estimate, vcov, method)` .wald_parameters() and
# .lta_structural_parameters() return): the logit, its interval, and the odds
# ratio with its interval. `parm` picks rows by label or position.
.confint_from_parameters <- function(pe, parm = NULL, level = 0.95) {
  est <- pe$estimate
  se  <- sqrt(pmax(diag(pe$vcov), 0))
  z   <- stats::qnorm(1 - (1 - level) / 2)
  out <- data.frame(parameter = names(est), estimate = unname(est),
                    se = unname(se), lower = unname(est - z * se),
                    upper = unname(est + z * se), OR = unname(exp(est)),
                    OR_lower = unname(exp(est - z * se)),
                    OR_upper = unname(exp(est + z * se)),
                    stringsAsFactors = FALSE)
  if (!is.null(parm)) {
    keep <- if (is.character(parm)) match(parm, out$parameter) else parm
    if (anyNA(keep) || any(keep < 1L | keep > nrow(out)))
      stop("`parm` names a parameter this fit does not have; the labels are ",
           "rownames(vcov(fit)).", call. = FALSE)
    out <- out[keep, , drop = FALSE]
  }
  rownames(out) <- NULL
  attr(out, "level")  <- level
  attr(out, "method") <- pe$method
  out
}

# logLik() for every fit, so that stats::AIC() and stats::BIC() (and any
# function built on them) give the numbers the printout reports. `df` is the
# count of free parameters the fit reports; `nobs` is the sample size its BIC
# was computed on (the effective n under weights), recovered from that BIC so
# that BIC(fit) equals fit$metrics$bic exactly, whatever n the family used.
.loglik_from_metrics <- function(m) {
  if (is.null(m$ll) || is.null(m$n_params))
    stop("This fit carries no log-likelihood.", call. = FALSE)
  nobs <- if (!is.null(m$bic) && m$n_params > 0)
    exp((m$bic + 2 * m$ll) / m$n_params) else NA_real_
  structure(m$ll, df = m$n_params, nobs = nobs, class = "logLik")
}

#' Log-likelihood of a fitted model
#'
#' The log-likelihood the printout reports, with its number of free
#' parameters, so that [stats::AIC()] and [stats::BIC()] give the printed
#' values. On a stepwise fit (two or three steps: a fit with `predictors`,
#' `outcome` or `group` and no `n_steps = 1`, and every [add_covariates()] or
#' [add_outcome()] result) that is the measurement model's (step 1), the
#' number to compare across numbers of classes. The structural model's own
#' log-likelihood, a pseudo-likelihood conditional on step 1, is `step = 3`.
#'
#' @param object A fit from [fit_mixture()] or [fit_lta()] (and the functions
#'   built on them).
#' @param step `1` (the default) for the measurement model on a stepwise fit,
#'   `3` for the structural model's pseudo-likelihood. On a one-step fit the
#'   two are the same.
#' @param ... Unused.
#' @return An object of class `"logLik"` with attributes `df` and `nobs`.
#' @export
logLik.mixture_model <- function(object, step = 1, ...) {
  step <- .loglik_step(step)
  m <- if (step == 1L) object$step1_metrics %||% object$metrics else object$metrics
  .loglik_from_metrics(m)
}

#' @rdname logLik.mixture_model
#' @export
logLik.lta_model <- function(object, step = 1, ...) {
  step <- .loglik_step(step)
  if (step == 1L && .is_threestep_lta(object) && !is.null(object$step1))
    return(.loglik_from_metrics(object$step1$metrics))
  .loglik_from_metrics(object$metrics)
}

.loglik_step <- function(step) {
  if (!(identical(step, 1) || identical(step, 1L) || identical(step, 3) ||
        identical(step, 3L)))
    stop("`step` is 1 (the measurement model) or 3 (the structural model).",
         call. = FALSE)
  as.integer(step)
}
