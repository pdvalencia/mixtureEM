# ==============================================================================
# Held-out scoring and cross-validation at fixed estimates
# ==============================================================================

#' Score new cases at a fitted model's estimates
#'
#' Asks how well a fitted model describes cases it was **not** fitted to. Every
#' parameter stays where the estimation sample put it; the new cases are only
#' scored. A model that fits its own sample through that sample's accidents
#' scores worse on fresh data than one that captured structure the two samples
#' share, which is the logic of cross-validation for latent class models
#' (Collins & Lanza, 2010, sec. 4.3.4): fit on half A, score half B, and
#' compare competing models on B.
#'
#' @details
#' **Log-likelihood.** Each case contributes the log of its probability under
#' the fitted model, summed over classes, exactly the quantity the fit
#' maximised on its own sample. Higher (closer to zero) is better; compare it
#' across models scored on the *same* held-out cases. Scoring the estimation
#' sample itself returns the fit's own log-likelihood.
#'
#' **Pattern statistics.** For a model whose indicators are all categorical
#' or counts, and whose class probabilities do not depend on a predictor or a
#' group, the held-out cases also form a table of response patterns, and the
#' function returns its \eqn{L^2}, \eqn{X^2}, Cressie-Read
#' (\eqn{\lambda = 2/3}) and dissimilarity index against the model's expected
#' counts. They are read as distances for comparing models, not as tests: the
#' estimates were not fitted to this table, so no degrees of freedom are
#' subtracted and no p-value is given.
#'
#' **Missing values.** A missing answer drops out of the case's likelihood, as
#' in the fit. For the pattern statistics, cases are grouped by which items
#' they answered, and each group is compared with the model's distribution of
#' those items alone; the \eqn{X^2} and dissimilarity terms of the patterns no
#' case in a group gave are added in, as [`absolute_fit()`] does. A case
#' missing every indicator is not scored.
#'
#' **Matching the new data.** `newdata` is lined up with the model exactly as
#' [`predict()`][predict.mixture_model] does: indicators by name, factor
#' levels as at fit time, predictors and groups where the model has them.
#' Sampling weights are not applied to the new cases.
#'
#' @param object A model fitted by [`fit_mixture()`], [`fit_rmlca()`],
#'   [`fit_gmm()`], [`fit_lcga()`] or [`fit_lta()`]. The fits
#'   [`predict()`][predict.mixture_model] refuses are refused here too.
#' @param newdata A data frame or matrix of the cases to score, laid out as
#'   for [`predict()`][predict.mixture_model].
#' @param group For a multiple-group model, the new cases' groups, as in
#'   [`predict()`][predict.mixture_model].
#'
#' @return An object of class `holdout_fit`: `loglik` (the summed
#'   log-likelihood), `n` (cases scored), `n_dropped`, `ll_case` (one value
#'   per row of `newdata`, `NA` where not scored) and, where defined, `g2`,
#'   `x2`, `cressie_read`, `dissimilarity` and `n_patterns`; otherwise those
#'   are `NA` and `why_no_patterns` says why.
#'
#' @references
#' Collins, L. M., & Lanza, S. T. (2010). \emph{Latent class and latent
#' transition analysis: With applications in the social, behavioral, and
#' health sciences}. Wiley. \doi{10.1002/9780470567333}
#'
#' @seealso [`cross_validate()`] for the k-fold and double forms,
#'   [`absolute_fit()`] for the same statistics on the estimation sample.
#'
#' @examples
#' set.seed(1)
#' X <- matrix(rbinom(1200, 1, rep(c(0.2, 0.8), each = 600)), ncol = 6,
#'             dimnames = list(NULL, paste0("u", 1:6)))
#' half <- rep(1:2, 100)
#' fit2 <- fit_mixture(X[half == 1, ], n_classes = 2, measurement = "binary")
#' fit3 <- fit_mixture(X[half == 1, ], n_classes = 3, measurement = "binary")
#' holdout_fit(fit2, X[half == 2, ])
#' holdout_fit(fit3, X[half == 2, ])$loglik
#'
#' @export
holdout_fit <- function(object, newdata, group = NULL) {
  if (missing(newdata) || is.null(newdata))
    stop("`newdata` is required: the cases to score at the fitted estimates.",
         call. = FALSE)
  if (inherits(object, "lta_model")) return(.holdout_lta(object, newdata))
  if (!inherits(object, "mixture_model"))
    stop("`object` must be a model fitted by fit_mixture(), fit_rmlca(), ",
         "fit_gmm(), fit_lcga() or fit_lta().", call. = FALSE)
  .predict_refuse(object, "holdout_fit()")
  nc <- .prepare_new_cases(object, newdata, group)
  ll <- rep(NA_real_, nrow(nc$X))
  if (any(nc$ok)) ll[nc$ok] <- .new_cases_e_step(nc)$log_prob_norm

  why <- if (!.discrete_emission(object$mm))
    "an indicator is continuous"
  else if (!is.null(nc$Y))
    "class probabilities depend on a predictor or group"
  else if (!is.null(object$mm$xmat))
    "the growth factors depend on a predictor"
  else if (inherits(object$mm, "group_blocks") || .is_group_flat(object))
    "the items' parameters differ by group"
  .holdout_result(nc$X, ll, nc$ok, why)
}

# A latent transition model: the forward pass at the fitted estimates, one
# log-likelihood per case. predict()'s refusals apply.
.holdout_lta <- function(object, newdata) {
  .predict_refuse_lta(object)
  X  <- .predict_block_recode(object, .predict_occasions(object, newdata))
  ok <- rowSums(!is.na(X)) > 0L
  ll <- rep(NA_real_, nrow(X))
  if (any(ok)) {
    st <- object
    if (anyNA(X)) st$mm <- .with_missing_emission(st$mm)
    st$logB_fixed  <- NULL
    st$weights_vec <- rep(1, sum(ok))
    ll[ok] <- .lta_ll_case_state(st, X[ok, , drop = FALSE])
  }
  why <- if (!.discrete_emission(object$mm)) "an indicator is continuous"
  .holdout_result(X, ll, ok, why)
}

.holdout_result <- function(X, ll, ok, why = NULL) {
  out <- list(loglik = sum(ll[ok]), n = sum(ok), n_dropped = sum(!ok),
              ll_case = ll)
  ps <- if (is.null(why) && any(ok))
    .holdout_pattern_stats(X[ok, , drop = FALSE], ll[ok])
  out <- c(out, ps %||% list(g2 = NA_real_, x2 = NA_real_,
                             cressie_read = NA_real_, dissimilarity = NA_real_,
                             n_patterns = NA_integer_))
  out$why_no_patterns <- why
  structure(out, class = "holdout_fit")
}

# Whether every indicator of the emission takes a countable set of values, so
# that the cases form a table of response patterns.
.discrete_emission <- function(mm) {
  if (inherits(mm, c("lcga", "binary_growth"))) return(TRUE)
  if (is.list(mm$models) && length(mm$models))
    return(all(vapply(mm$models, .discrete_emission, logical(1))))
  sub("_nan$", "", class(mm)[1L]) %in%
    c("bernoulli", "multinoulli", "ordinal", "poisson", "zip", "negbin")
}

# L2, X2, Cressie-Read and the dissimilarity index of a pattern table against
# the model's expected counts, from the per-case log-likelihoods alone: a
# case's log-likelihood is log P(its observed pattern). Cases are grouped by
# which items they answered; within a group of n_m cases the expected count of
# a pattern is n_m P(pattern), and the patterns no case in the group gave carry
# the group's leftover mass n_m - sum(expected), which enters X2 and the
# dissimilarity index (each such cell adds its expected count) but not L2 or
# Cressie-Read (whose terms carry the observed count as a factor). With no
# missing values there is one group and these are absolute_fit()'s formulas.
.holdout_pattern_stats <- function(X, ll) {
  X    <- as.matrix(X)
  pat  <- .pattern_index(X)
  miss <- .pattern_index(is.na(X))$idx
  o    <- tabulate(pat$idx)
  rep_row <- match(seq_along(o), pat$idx)
  grp  <- miss[rep_row]
  n_m  <- tabulate(miss)[grp]
  e    <- n_m * exp(ll[rep_row])
  left <- pmax(tabulate(miss) - as.vector(tapply(e, factor(grp,
                levels = seq_len(max(miss))), sum)), 0)
  N    <- nrow(X)
  lam  <- 2 / 3
  list(g2 = 2 * sum(o * log(o / e)),
       x2 = sum((o - e)^2 / e) + sum(left),
       cressie_read = 2 / (lam * (lam + 1)) * sum(o * ((o / e)^lam - 1)),
       dissimilarity = (sum(abs(o - e)) + sum(left)) / (2 * N),
       n_patterns = length(o))
}

#' @export
print.holdout_fit <- function(x, digits = 3, ...) {
  rule <- strrep("-", 57)
  cat("Held-out scoring at the fitted estimates\n", rule, "\n", sep = "")
  cat(sprintf("Cases scored   : %d%s\n", x$n,
              if (x$n_dropped) sprintf(" (%d not scored)", x$n_dropped) else ""))
  cat(sprintf("Log-likelihood : %s\n", format(round(x$loglik, digits),
                                              nsmall = digits)))
  if (!is.na(x$g2)) {
    f <- function(v) format(round(v, digits), nsmall = digits)
    cat(sprintf("L2 / X2        : %s / %s\n", f(x$g2), f(x$x2)))
    cat(sprintf("Cressie-Read   : %s\n", f(x$cressie_read)))
    cat(sprintf("Dissimilarity  : %s\n", f(x$dissimilarity)))
    cat(sprintf("Patterns       : %d\n", x$n_patterns))
  } else if (!is.null(x$why_no_patterns)) {
    cat(sprintf("No pattern table: %s.\n", x$why_no_patterns))
  }
  cat(rule, "\n", sep = "")
  invisible(x)
}

#' Cross-validate a fitted model by refitting it on folds of its data
#'
#' Splits the estimation sample into folds, refits the same model on all but
#' one fold, scores the left-out fold at those estimates with
#' [`holdout_fit()`], and sums the scores over the folds. Every case is scored
#' exactly once, by a model that never saw it, so the total is an honest
#' out-of-sample log-likelihood; compare it across numbers of classes (or
#' other specifications) fitted to the same data, higher being better.
#'
#' @details
#' **Double cross-validation** (Collins & Lanza, 2010, sec. 4.3.4) is the
#' two-fold case: give `folds` a two-valued vector marking halves A and B, and
#' the result carries A's estimates scored on B and B's scored on A, one row
#' each.
#'
#' **What is refitted.** The same model, at the same number of classes, with
#' the same measurement specification and prior strengths, fitted afresh from
#' `n_init` random starts on each training set. Models that cannot be rebuilt
#' from their own object this way are refused with the reason: multiple-group
#' fits, class predictors fitted in one step, direct effects on items,
#' residual covariances or factors, survey designs and weights, and latent
#' transition models. For those, split the data yourself, fit each part and
#' use [`holdout_fit()`].
#'
#' @param object A model fitted by [`fit_mixture()`], [`fit_rmlca()`],
#'   [`fit_gmm()`] or [`fit_lcga()`], carrying its data.
#' @param folds The number of folds for a random split, or a vector with one
#'   fold label per case of the estimation sample.
#' @param n_init Random starts for each refit. Default `20`.
#' @param random_state Seed for the random split and the refits' starts.
#'   Default `1`.
#' @param n_cores Number of processes to spread each refit's starts over.
#'   Default `1`.
#'
#' @return An object of class `cross_validation`: `folds`, a data frame with
#'   one row per fold (`fold`, `n_train`, `n_test`, `loglik`, and `g2` where
#'   the pattern table is defined); `loglik`, the sum over folds; `fold_id`,
#'   the label of each case; and `fits`, the refitted models.
#'
#' @references
#' Collins, L. M., & Lanza, S. T. (2010). \emph{Latent class and latent
#' transition analysis: With applications in the social, behavioral, and
#' health sciences}. Wiley. \doi{10.1002/9780470567333}
#'
#' @seealso [`holdout_fit()`].
#'
#' @examples
#' set.seed(1)
#' X <- matrix(rbinom(1200, 1, rep(c(0.2, 0.8), each = 600)), ncol = 6)
#' fit <- fit_mixture(X, n_classes = 2, measurement = "binary")
#' cross_validate(fit, folds = 2, n_init = 5)
#'
#' @export
cross_validate <- function(object, folds = 5, n_init = 20, random_state = 1,
                           n_cores = 1) {
  if (inherits(object, "lta_model"))
    stop("cross_validate() does not refit latent transition models yet. Split ",
         "the data, fit each part, and score the others with holdout_fit().",
         call. = FALSE)
  if (!inherits(object, "mixture_model"))
    stop("`object` must be a model fitted by fit_mixture(), fit_rmlca(), ",
         "fit_gmm() or fit_lcga().", call. = FALSE)
  cl <- object$call
  if (!is.null(cl) && any(c("weights", "strata", "cluster") %in% names(cl)))
    stop("cross_validate() cannot refit a model with sampling weights or a ",
         "survey design: the folds would need the design split too. Split the ",
         "data yourself and score with holdout_fit().", call. = FALSE)
  growth <- inherits(object, c("gmm", "lcga"))
  spec <- tryCatch(if (growth) .blrt_growth_spec(object) else
                   .blrt_mixture_spec(object),
                   error = function(e) stop(sub("blrt\\(from_fit = \\)",
                     "cross_validate()", conditionMessage(e)), call. = FALSE))

  mmn  <- .normalize_measurement(spec$measurement, spec$indicators)
  Xd   <- mmn$indicators
  n    <- nrow(Xd)
  args <- spec$args
  args <- c(.categorical_engine_args(mmn, args), args)
  G    <- args$growth_covariates

  if (length(folds) == 1L) {
    k <- as.integer(folds)
    if (is.na(k) || k < 2L || k > n)
      stop("`folds` must be at least 2 and at most the number of cases.",
           call. = FALSE)
    fold_id <- .cv_random_split(n, k, random_state)
  } else {
    if (length(folds) != n)
      stop(sprintf("`folds` has %d labels; the estimation sample has %d cases.",
                   length(folds), n), call. = FALSE)
    if (anyNA(folds)) stop("`folds` must not contain NA.", call. = FALSE)
    fold_id <- folds
  }
  labels <- sort(unique(fold_id))
  if (length(labels) < 2L)
    stop("`folds` needs at least two different labels.", call. = FALSE)

  K <- object$n_components
  rows <- vector("list", length(labels)); fits <- rows
  for (i in seq_along(labels)) {
    test <- fold_id == labels[i]
    a <- args
    if (!is.null(G)) a$growth_covariates <- G[!test, , drop = FALSE]
    f <- do.call(fit_mixture_internal,
                 c(list(X = Xd[!test, , drop = FALSE], n_components = K,
                        measurement = mmn$descriptor, n_init = n_init,
                        random_state = random_state, n_cores = n_cores), a))
    Xt <- Xd[test, , drop = FALSE]
    ms <- f
    if (anyNA(Xt)) ms$mm <- .with_missing_emission(ms$mm)
    if (!is.null(G)) ms$mm$xmat <- G[test, , drop = FALSE]
    ok <- rowSums(!is.na(Xt)) > 0L
    ll <- rep(NA_real_, nrow(Xt))
    if (any(ok)) ll[ok] <- e_step(ms, Xt[ok, , drop = FALSE])$log_prob_norm
    why <- if (!.discrete_emission(f$mm)) "continuous" else if (!is.null(G)) "covariates"
    h <- .holdout_result(Xt, ll, ok, why)
    rows[[i]] <- data.frame(fold = labels[i], n_train = sum(!test),
                            n_test = h$n, loglik = h$loglik, g2 = h$g2)
    fits[[i]] <- f
  }
  tab <- do.call(rbind, rows)
  if (all(is.na(tab$g2))) tab$g2 <- NULL
  structure(list(folds = tab, loglik = sum(tab$loglik), fold_id = fold_id,
                 fits = stats::setNames(fits, labels), n_classes = K),
            class = "cross_validation")
}

# A random split into k near-equal folds under `seed`, leaving the caller's
# random number stream as it was.
.cv_random_split <- function(n, k, seed) {
  old <- if (exists(".Random.seed", envir = globalenv(), inherits = FALSE))
    get(".Random.seed", envir = globalenv())
  on.exit(if (is.null(old)) rm(".Random.seed", envir = globalenv())
          else assign(".Random.seed", old, envir = globalenv()))
  if (!is.null(seed)) set.seed(seed)
  sample(rep(seq_len(k), length.out = n))
}

#' @export
print.cross_validation <- function(x, digits = 3, ...) {
  rule <- strrep("-", 57)
  cat(sprintf("Cross-validation, %d folds, %d classes\n", nrow(x$folds),
              x$n_classes), rule, "\n", sep = "")
  tab <- x$folds
  num <- vapply(tab, is.numeric, logical(1)) & !names(tab) %in%
    c("n_train", "n_test")
  tab[num] <- lapply(tab[num], round, digits)
  print(tab, row.names = FALSE)
  cat(rule, "\n", sprintf("Held-out log-likelihood, summed: %s\n",
      format(round(x$loglik, digits), nsmall = digits)), sep = "")
  invisible(x)
}
