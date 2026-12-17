# ==============================================================================
# Pooling analyses of multiply imputed data (Rubin, 1987)
#
# A predictor with missing values can be filled in M times by an imputation
# model, the analysis run once on each completed data set, and the M results
# combined. pool_imputations() does the combining for the parts of a mixture
# model that are analysed after the classes are formed: the class regression
# on predictors (add_covariates(), or a fit with `predictors`) and the class
# means of a continuous distal outcome (add_outcome()). bch_weights() gives
# what the imputation model needs to carry for the predictors to keep their
# relation to the classes (Asparouhov & Muthen, 2021, sec. 11.1).
#
# The rules: the pooled estimate is the mean of the M estimates, Qbar; its
# variance is T = Ubar + (1 + 1/M) B, the mean within-imputation variance
# plus the between-imputation variance B inflated for the finite M. Each
# coefficient is tested against a t distribution on the degrees of freedom of
# Barnard & Rubin (1999), which reduce to Rubin's (M - 1) / lambda^2 as the
# sample grows and never exceed the complete-data degrees of freedom. lambda,
# the share of the total variance that comes from the missing values, and the
# fraction of missing information are reported per coefficient.
# ==============================================================================

#' Pool Analyses of Multiply Imputed Data
#'
#' Combines a list of fits, one per completed (imputed) data set, into one
#' set of estimates, standard errors and tests by Rubin's rules: the pooled
#' estimate is the average of the estimates, and its variance adds the
#' average within-imputation variance to the variance between the
#' imputations' estimates. Use it when predictors of class membership (or of
#' the classes' outcome) have missing values that you have filled in several
#' times, for example with the \pkg{mice} package.
#'
#' @param fits A list of fitted models, one per imputed data set, all of the
#'   same model: [add_covariates()] fits (or fits made with `predictors`),
#'   whose class regressions are pooled, or [add_outcome()] fits with one
#'   continuous outcome, whose class means are pooled.
#' @param ref_class For class regressions, the class the coefficients are
#'   contrasted with. `NULL` (the default) takes the first fit's reference
#'   class.
#'
#' @details
#' **Which workflow.** When the missing predictor enters only the analysis
#' after the classes are formed (the usual case: the classes come from the
#' items, and the predictor is added with [add_covariates()]), fit the class
#' model once, impute the predictor M times, run [add_covariates()] on each
#' completed data set with that same class model, and pool. The imputation
#' model must include each case's [bch_weights()] (or, with
#' `correction = "ML"`, its posterior class probabilities), so that the
#' imputed values keep their relation to the classes: an imputation model
#' that ignores the classes fills in values unrelated to them and pulls
#' every effect towards zero (Asparouhov & Muthen, 2021, sec. 11.1). Include
#' the other predictors and anything else related to the missing one.
#'
#' When the predictor is part of the class model itself (a one-step fit,
#' `fit_mixture(predictors = , n_steps = 1)`), impute first, from the items,
#' the predictors and the outcome if there is one, then fit the model on each
#' completed data set and pool its class regression (sec. 11.3). The classes
#' must then mean the same thing in every fit: fit every one after the first
#' with `refine_from` set to the first fit, which keeps the classes in the same order.
#' `pool_imputations()` compares the fits' class assignments and stops if two
#' of them number the classes differently. A missing outcome can be imputed
#' the same way and its class means pooled from [add_outcome()] fits on one
#' class model.
#'
#' Full-information maximum likelihood is an alternative that needs no
#' imputation (`missing_predictors = "fiml"` in [add_covariates()]).
#'
#' @return An object of class `"mixture_pool"`: `estimates`, a data frame with
#'   one row per coefficient (`term`, `estimate`, `se`, `statistic`, `df`,
#'   `p_value`, `fmi`, the fraction of missing information, and `riv`, the
#'   relative increase in variance due to the missing values), `vcov`, the
#'   pooled covariance matrix, `m`, the number of imputations, and `what`.
#'   [coef()] and [vcov()] return the pooled estimates and covariance.
#'
#' @references
#' Asparouhov, T., & Muthen, B. (2021). Auxiliary variables in mixture
#' modeling: Using the BCH method in Mplus to estimate a distal outcome model
#' and an arbitrary secondary model. \emph{Mplus Web Notes}, No. 21, version
#' 11.
#'
#' Rubin, D. B. (1987). *Multiple imputation for nonresponse in surveys*.
#' Wiley.
#'
#' Barnard, J., & Rubin, D. B. (1999). Small-sample degrees of freedom with
#' multiple imputation. *Biometrika*, 86(4), 948-955.
#'
#' @seealso [bch_weights()], [add_covariates()], [add_outcome()].
#' @examples
#' set.seed(1)
#' n <- 300
#' cls <- rbinom(n, 1, 0.5)
#' X <- matrix(rbinom(n * 5, 1, ifelse(cls == 1, 0.8, 0.2)), n)
#' x <- rnorm(n, cls)
#' x[sample(n, 60)] <- NA
#' fit <- fit_mixture(X, n_classes = 2, measurement = "binary", n_init = 5)
#' # Five crude imputations, for illustration only: draw from the observed
#' # values within each likely class. Use a real imputation model in practice.
#' modal <- max.col(exp(fit$log_resp))
#' imps <- lapply(1:5, function(m) {
#'   xm <- x
#'   for (k in 1:2) {
#'     miss <- is.na(x) & modal == k
#'     xm[miss] <- sample(x[!is.na(x) & modal == k], sum(miss), TRUE)
#'   }
#'   xm
#' })
#' fits <- lapply(imps, function(xm)
#'   add_covariates(fit, data.frame(x = xm), correction = "ML"))
#' pool_imputations(fits)
#' @export
pool_imputations <- function(fits, ref_class = NULL) {
  if (!is.list(fits) || inherits(fits, "mixture_model") || length(fits) < 2L)
    stop("`fits` must be a list of at least two fits, one per imputed data set.",
         call. = FALSE)
  M  <- length(fits)
  pc <- lapply(fits, .mi_pieces)
  what <- unique(vapply(pc, `[[`, "", "what"))
  if (length(what) != 1L)
    stop("The fits in `fits` are not the same model: some have ",
         paste(what, collapse = " and some "), ".", call. = FALSE)
  K <- unique(vapply(pc, `[[`, 1L, "K"))
  if (length(K) != 1L)
    stop("The fits in `fits` have different numbers of classes.", call. = FALSE)
  .mi_check_labels(pc)

  if (what == "class regression") {
    ref <- ref_class %||% pc[[1L]]$ref
    if (!ref %in% seq_len(K))
      stop(sprintf("`ref_class` must be a class number from 1 to %d.", K),
           call. = FALSE)
    pc <- lapply(pc, .mi_reanchor, ref = ref)
  }
  nms <- pc[[1L]]$names
  if (any(vapply(pc, function(p) !identical(p$names, nms), TRUE)))
    stop("The fits in `fits` do not have the same coefficients: ",
         "fit every imputation with the same model.", call. = FALSE)

  Q  <- do.call(rbind, lapply(pc, `[[`, "theta"))
  Qbar <- colMeans(Q)
  Ubar <- Reduce(`+`, lapply(pc, `[[`, "V")) / M
  B    <- if (M > 1L) stats::cov(Q) else 0 * Ubar
  Tm   <- Ubar + (1 + 1 / M) * B
  Tm   <- (Tm + t(Tm)) / 2

  u   <- diag(Ubar); b <- diag(B); tv <- diag(Tm)
  riv <- (1 + 1 / M) * b / u
  lam <- (1 + 1 / M) * b / tv
  n   <- min(vapply(pc, `[[`, 1, "n"))
  dfc <- max(1, n - length(Qbar))
  df_old <- ifelse(lam > 0, (M - 1) / lam^2, Inf)
  df_obs <- (dfc + 1) / (dfc + 3) * dfc * (1 - lam)
  df  <- ifelse(is.finite(df_old), df_old * df_obs / (df_old + df_obs), df_obs)
  fmi <- (riv + 2 / (df + 3)) / (riv + 1)
  se  <- sqrt(pmax(tv, 0))
  st  <- Qbar / se
  est <- data.frame(term = nms, estimate = Qbar, se = se, statistic = st,
                    df = df, p_value = 2 * stats::pt(-abs(st), df),
                    fmi = fmi, riv = riv, stringsAsFactors = FALSE)
  rownames(est) <- NULL
  dimnames(Tm) <- list(nms, nms)
  structure(list(estimates = est, vcov = Tm, m = M, what = what,
                 ref_class = if (what == "class regression") ref,
                 n = n, method = pc[[1L]]$method),
            class = "mixture_pool")
}

# What a fit contributes to the pool: the estimates, their covariance and
# labels, the reference class of a class regression, and the case posteriors
# the label check reads.
.mi_pieces <- function(fit) {
  if (!inherits(fit, "mixture_model"))
    stop("pool_imputations() pools fits from add_covariates(), add_outcome() ",
         "or fit_mixture(); this is a ", class(fit)[1L], ".", call. = FALSE)
  resp <- if (!is.null(fit$log_resp)) exp(fit$log_resp)
  n    <- fit$n_eff %||% NROW(fit$log_resp)
  sm   <- fit$sm
  if (!is.null(sm) && inherits(sm, "covariate")) {
    V   <- stats::vcov(fit)
    ref <- attr(V, "ref_class")
    Bf  <- coef(fit, exponentiate = FALSE, ref_class = ref)
    K   <- nrow(Bf)
    return(list(what = "class regression", K = K, ref = ref, B = Bf,
                V = unname(V), resp = resp, n = n,
                method = attr(V, "method"),
                terms = colnames(Bf) %||% paste0("V", seq_len(ncol(Bf)))))
  }
  p <- sm$parameters
  if (!is.null(p$means) && NCOL(p$means) == 1L && !is.null(p$Sigma_mu) &&
      identical(dim(p$Sigma_mu), rep(NROW(p$means), 2L))) {
    K <- NROW(p$means)
    return(list(what = "outcome means", K = K, theta = as.vector(p$means),
                V = unname(p$Sigma_mu), names = paste0("Class ", seq_len(K),
                                                       ": mean"),
                resp = resp, n = n, method = p$V_method %||% "model-based"))
  }
  stop("pool_imputations() pools class regressions (add_covariates(), or ",
       "`predictors`) and the class means of one continuous outcome ",
       "(add_outcome()); this fit has neither.", call. = FALSE)
}

# A class regression's coefficients against class `ref`: the full K x D
# matrix (the fit's reference row zero) is mapped linearly to the contrasts
# with `ref`, and so is its covariance.
.mi_reanchor <- function(p, ref) {
  K <- p$K; D <- ncol(p$B)
  free_old <- setdiff(seq_len(K), p$ref)
  free_new <- setdiff(seq_len(K), ref)
  # Full vector (class-major) and its covariance, the old reference's block 0.
  idx_old <- unlist(lapply(free_old, function(k) (k - 1L) * D + seq_len(D)))
  Vf <- matrix(0, K * D, K * D)
  Vf[idx_old, idx_old] <- p$V
  th <- as.vector(t(p$B))
  A  <- matrix(0, length(free_new) * D, K * D)
  for (i in seq_along(free_new)) for (d in seq_len(D)) {
    r <- (i - 1L) * D + d
    A[r, (free_new[i] - 1L) * D + d] <- 1
    A[r, (ref - 1L) * D + d] <- A[r, (ref - 1L) * D + d] - 1
  }
  p$theta <- as.vector(A %*% th)
  p$V     <- A %*% Vf %*% t(A)
  p$names <- paste0("Class ", rep(free_new, each = D), ": ",
                    rep(p$terms, length(free_new)))
  p
}

# The classes must mean the same thing in every fit. Each class of the first
# fit is matched with the class of fit m that its cases are most often
# assigned to; anything but the identity means fit m numbers them otherwise.
.mi_check_labels <- function(pc) {
  r1 <- pc[[1L]]$resp
  if (is.null(r1)) return(invisible())
  a1 <- max.col(r1, ties.method = "first")
  for (m in seq_along(pc)[-1L]) {
    rm <- pc[[m]]$resp
    if (is.null(rm) || nrow(rm) != nrow(r1)) next
    am  <- max.col(rm, ties.method = "first")
    tab <- table(factor(a1, seq_len(ncol(r1))), factor(am, seq_len(ncol(rm))))
    best <- max.col(tab, ties.method = "first")
    if (!identical(best, seq_len(ncol(r1))))
      stop(sprintf(paste0(
        "Fit %d numbers the classes differently from fit 1 (its class %d is ",
        "fit 1's class %d). Fit each imputation's class model with ",
        "`refine_from = ` the first fit, so the classes keep one order."),
        m, best[which(best != seq_len(ncol(r1)))[1L]],
        which(best != seq_len(ncol(r1)))[1L]), call. = FALSE)
  }
  invisible()
}

#' @export
print.mixture_pool <- function(x, digits = 3, ...) {
  cat(sprintf("Pooled over %d imputations (Rubin's rules)\n", x$m))
  cat(switch(x$what,
             "class regression" = sprintf(
               "Class regression, log odds against Class %d\n", x$ref_class),
             "outcome means" = "Outcome means by class\n"))
  e <- x$estimates
  tab <- data.frame(
    Term = e$term,
    Estimate = formatC(e$estimate, digits = digits, format = "f"),
    SE = formatC(e$se, digits = digits, format = "f"),
    t = formatC(e$statistic, digits = 2, format = "f"),
    df = formatC(e$df, digits = 0, format = "f"),
    p = ifelse(e$p_value < .001, "< .001",
               formatC(e$p_value, digits = 3, format = "f")),
    FMI = formatC(e$fmi, digits = 2, format = "f"))
  print(tab, row.names = FALSE, right = TRUE)
  cat("FMI: fraction of missing information; df: Barnard & Rubin (1999).\n")
  invisible(x)
}

#' @export
coef.mixture_pool <- function(object, ...)
  stats::setNames(object$estimates$estimate, object$estimates$term)

#' @export
vcov.mixture_pool <- function(object, ...) object$vcov

#' BCH Weights of a Fitted Class Model
#'
#' The weights the BCH three-step method gives each case for each class
#' (Bolck, Croon & Hagenaars, 2004; Vermunt, 2010): the case's posterior
#' class probabilities (or its modal class) corrected by the inverse of the
#' table of classification errors, so that a weighted analysis of the cases
#' recovers relations with the true classes. Some weights are negative; that
#' is the correction, not an error.
#'
#' Their main use outside [add_outcome()] and [add_covariates()], which form
#' them internally, is as variables in an imputation model for a missing
#' predictor or outcome: carried there, they keep the imputed values related
#' to the classes as the observed ones are (see [pool_imputations()]).
#'
#' @param fit A fitted class model from [fit_mixture()].
#' @param assignment `"proportional"` (the default, as in [add_outcome()])
#'   classifies each case by its posterior probabilities, `"modal"` by its
#'   most likely class.
#' @return An n x K matrix, one row per analysed case (the rows of
#'   `fit$log_resp`) and one column per class, each row summing to the case's
#'   weight (1 without sampling weights).
#' @references
#' Bolck, A., Croon, M., & Hagenaars, J. (2004). Estimating latent structure
#' models with categorical variables: One-step versus three-step estimators.
#' *Political Analysis*, 12(1), 3-27.
#'
#' Vermunt, J. K. (2010). Latent class modeling with covariates: Two improved
#' three-step approaches. *Political Analysis*, 18(4), 450-469.
#' @examples
#' set.seed(1)
#' X <- matrix(rbinom(500, 1, 0.5), nrow = 100)
#' fit <- fit_mixture(X, n_classes = 2, measurement = "binary", n_init = 3)
#' head(bch_weights(fit))
#' @export
bch_weights <- function(fit, assignment = c("proportional", "modal")) {
  assignment <- match.arg(assignment)
  if (!inherits(fit, "mixture_model") || is.null(fit$log_resp))
    stop("`fit` must be a fitted class model from fit_mixture().", call. = FALSE)
  resp <- exp(fit$log_resp)
  w    <- fit$sample_weights %||% rep(1, nrow(resp))
  A    <- if (assignment == "modal") get_modal_resp(resp) else resp
  out  <- .bch_weights(resp, A, w) * w
  dimnames(out) <- list(NULL, paste("Class", seq_len(ncol(out))))
  out
}
