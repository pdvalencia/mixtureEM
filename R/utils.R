# ==============================================================================
# mixtureEM Implementation - Utilities and Math Helpers
# ==============================================================================

# Null-coalescing helper. Defined locally so the package carries no dependency
# on rlang or on base R >= 4.4 (which introduced `%||%`).
`%||%` <- function(a, b) if (is.null(a)) b else a

# An argument renamed for consistency across the families keeps its old name
# as an alias: a formal after `...` with default NULL, so it is matched only
# by its exact name, never by position or by a prefix. `new_given` is
# `!missing(<new>)` in the caller. The old name wins when it alone is given;
# both given with different values is refused rather than one silently kept.
.arg_alias <- function(new, old, new_given, new_name, old_name) {
  if (is.null(old)) return(new)
  if (new_given && !identical(new, old))
    stop(sprintf("`%s` is the old name of `%s`; give one of them.",
                 old_name, new_name), call. = FALSE)
  old
}

# Log-Sum-Exp trick for numerical stability
logsumexp <- function(x, MARGIN = 1) {
  if (is.null(dim(x))) {
    max_x <- max(x)
    if (max_x == -Inf) return(-Inf)
    return(max_x + log(sum(exp(x - max_x))))
  } else {
    # Row maxima via .row_max() rather than apply(): the row-wise form is the
    # inner loop of the forward-backward recursion in latent transition models
    # and apply() dominates the runtime there.
    max_x <- if (MARGIN == 1) .row_max(x) else apply(x, MARGIN, max)
    max_x[max_x == -Inf] <- 0
    if (MARGIN == 1) {
      res <- max_x + log(rowSums(exp(x - max_x)))
    } else {
      res <- max_x + log(colSums(exp(sweep(x, 2, max_x, "-"))))
    }
    return(res)
  }
}

# Row maxima of a matrix. Same result as apply(x, 1, max), but apply() builds a
# list of rows and calls the closure once per case, which is the single largest
# cost in the E-step of a large fit. max.col() does the search in one pass; the
# tie rule is irrelevant here because only the value is taken, never the index.
.row_max <- function(x) x[cbind(seq_len(nrow(x)), max.col(x, ties.method = "first"))]

# Row indices of cases with no observed value on any measurement indicator.
#
# Such a case carries no information about class membership: under FIML every
# item drops out of its likelihood, so its posterior is exactly the class prior
# and its log-likelihood contribution is exactly zero. It is not free, though —
# it still counts toward the sample size in BIC/SABIC, is assigned modally to
# the largest class, and enters the entropy calculation as a maximally uncertain
# case, which drags relative entropy down. The convention is to delete these
# cases before estimation, and the package follows it.
#
# The pattern is almost always an import artifact (a trailing blank line, a
# mis-parsed delimiter, a merge that did not match) rather than a substantive
# missing-data pattern, which is why the count is reported separately from
# item-level missingness rather than folded into the FIML summary.
#
# `retain` marks cases kept whatever their indicators: in a one-step fit with a
# distal outcome the outcome is part of the joint likelihood, so a case that
# observes it contributes log sum_k pi_k f(y_i | k) and is data, not an
# artifact (see .distal_retained()).
.empty_rows <- function(X, retain = NULL) {
  if (is.null(X) || nrow(X) == 0L) return(integer(0))
  rows <- which(rowSums(!is.na(X)) == 0L)
  if (!is.null(retain)) rows <- rows[!retain[rows]]
  rows
}

# Cases a one-step distal fit keeps although they observe no indicator: those
# whose outcome is observed. NULL when nothing is retained (no outcome, or a
# stepwise fit, whose step 1 has nothing to assign such a case from).
.distal_retained <- function(outcome, n_steps, n) {
  if (is.null(outcome) || !identical(as.integer(n_steps), 1L)) return(NULL)
  y <- if (is.null(dim(outcome))) outcome else outcome[, 1L]
  if (length(y) != n) return(NULL)
  !is.na(y)
}

# Subset the cases of a row-aligned argument, whatever shape it arrived in.
# User-supplied covariates and grouping variables may be vectors, factors,
# matrices, or data frames; NULL passes through so callers can apply this
# unconditionally to optional arguments.
.subset_cases <- function(v, keep) {
  if (is.null(v)) return(NULL)
  if (is.null(dim(v))) return(v[keep])
  v[keep, , drop = FALSE]
}

# Render a vector of row indices for a message, keeping it short enough to read.
# Reporting which rows were dropped is what lets a user trace the problem back
# to the file they imported, so the first few are always named.
.abbreviate_indices <- function(idx, max_show = 6L) {
  if (length(idx) <= max_show) return(paste(idx, collapse = ", "))
  paste0(paste(idx[seq_len(max_show)], collapse = ", "),
         ", ... (", length(idx) - max_show, " more)")
}

# Shorten display labels that would not fit a printed table column. Labels at
# or under `width` characters pass through unchanged; longer ones are
# abbreviated to `width` (with a strtrim fallback for non-ASCII text, which
# abbreviate() refuses) and disambiguated when the abbreviation collides.
# The mapping from shortened to full label is attached as attr(, "legend") so
# the caller can print a key; .cat_label_legend() does exactly that.
# Data frames returned to the user always carry the full names — shortening
# is a display concern only.
.shorten_labels <- function(x, width = 28L) {
  x <- as.character(x)
  too_long <- !is.na(x) & nchar(x) > width
  if (!any(too_long)) return(x)

  short <- vapply(x[too_long], function(s) {
    if (grepl("[^\x01-\x7F]", s)) paste0(strtrim(s, width - 1L), "~")
    else abbreviate(s, minlength = width, strict = TRUE, dot = FALSE)
  }, character(1), USE.NAMES = FALSE)

  # Uniqueness against both the unchanged labels and each other; make.unique
  # can push a label a couple of characters past `width`, which beats showing
  # two identical rows for different variables.
  short <- make.unique(c(x[!too_long], short), sep = "~")
  short <- short[(sum(!too_long) + 1L):length(x)]

  out <- x
  out[too_long] <- short
  attr(out, "legend") <- stats::setNames(x[too_long], short)
  out
}

# Width of the label column for a printed table: wide enough for the longest
# (already shortened) label, never narrower than `min`.
.label_width <- function(x, min = 13L) {
  if (!length(x)) return(as.integer(min))
  max(as.integer(min), max(nchar(x), 0L, na.rm = TRUE))
}

# Print the key for labels shortened by .shorten_labels(), one per line.
# Prints nothing when no label was shortened.
.cat_label_legend <- function(labels, indent = "  ") {
  legend <- attr(labels, "legend")
  if (is.null(legend) || !length(legend)) return(invisible(NULL))
  cat(sprintf("%sAbbreviated names:\n", indent))
  for (i in seq_along(legend))
    cat(sprintf("%s  %s = %s\n", indent, names(legend)[i], legend[[i]]))
  invisible(NULL)
}

# Line up a block of fitted item parameters with the columns of the stored
# indicator matrix, so that anything reported per item can be put beside the
# data it came from.
#
# By name first, which is the only rule that can be trusted: a mixed measurement
# model fits its blocks in an order that need not be the data's, and a sorted or
# subset fit may have moved them again. Positionally only when there are no
# names to go on *and* the block accounts for every column of the data, which is
# the single-block unnamed-matrix case where the fitting order is the data
# order by construction. NULL when neither rule applies - the caller must then
# do without rather than guess, since a wrong alignment reports one item's
# number under another item's name.
.match_indicator_columns <- function(cols, data) {
  if (is.null(cols) || is.null(data) || !length(cols)) return(NULL)
  matched <- match(cols, colnames(data))
  if (anyNA(matched) && length(cols) == ncol(data) && is.null(colnames(data)))
    matched <- seq_along(cols)
  if (anyNA(matched)) return(NULL)
  matched
}

# Resolve case weights and the effective sample size used by BIC and SABIC.
#
# Two kinds of weight mean different things:
#
#   "sampling"  -- probability or design weights, saying how much of the
#                  population each case stands for. Only their relative sizes
#                  carry information, so they are rescaled to sum to the number
#                  of observed cases. This keeps the effective sample size equal
#                  to the number of cases actually collected, which is what
#                  stops BIC from being inflated by an arbitrary weight scale.
#
#   "frequency" -- counts of identical cases, as in a response-pattern table
#                  where one row stands for many respondents. Here the total
#                  really is the sample size, so the weights are used unchanged
#                  and the effective sample size is their sum.
.resolve_weights <- function(weights, n_samples, weight_type = "sampling",
                             label = "weights") {
  weight_type <- match.arg(weight_type, c("sampling", "frequency"))

  if (is.null(weights))
    return(list(weights = rep(1, n_samples), n_eff = n_samples,
                type = weight_type))

  weights <- as.numeric(weights)
  if (length(weights) != n_samples)
    stop(sprintf("`%s` must have one entry per case (expected %d, got %d).",
                 label, n_samples, length(weights)), call. = FALSE)
  if (anyNA(weights) || any(!is.finite(weights)) || any(weights < 0))
    stop(sprintf("`%s` must be finite and non-negative.", label), call. = FALSE)
  if (sum(weights) <= 0)
    stop(sprintf("`%s` must include at least one positive value.", label),
         call. = FALSE)

  if (weight_type == "frequency")
    return(list(weights = weights, n_eff = sum(weights), type = "frequency"))

  list(weights = weights / sum(weights) * n_samples,
       n_eff = n_samples, type = "sampling")
}

# Do the supplied weights look like frequency counts rather than sampling
# weights? Whole numbers that add up to far more than the number of rows are the
# signature of a response-pattern table. Used only to point out a likely
# mis-specification, never to override what was asked for.
.looks_like_frequencies <- function(weights, n_samples) {
  if (is.null(weights)) return(FALSE)
  w <- as.numeric(weights)
  if (anyNA(w) || any(!is.finite(w))) return(FALSE)
  all(abs(w - round(w)) < 1e-8) && all(w >= 1) && sum(w) > 1.5 * n_samples
}

# Row-wise softmax of a matrix of logits. This sits inside the inner loop of
# the multinomial-logit fitter, which an EM algorithm calls once per
# iteration, and builds every case-level table of a covariate LTA.
#
# The clamp rewrites every cell, and a fitted regression's logits are almost
# never near it, so it runs only when the range says some cell is past it (or
# is missing): the same values, without two passes that copy the matrix.
# Once every logit is within +-clamp, exp() cannot overflow (exp(50) is 5e21)
# or underflow to zero, so the usual shift by the row maximum buys nothing
# and is skipped: the softmax does not depend on it, and on a 40,000-case
# covariate LTA finding it was a third of this function's time. A clamp past
# 300 keeps the shift.
softmax_rows <- function(logits, clamp = 50) {
  r <- range(logits)
  if (anyNA(r) || r[1L] < -clamp || r[2L] > clamp)
    logits <- pmax(pmin(logits, clamp), -clamp)
  if (clamp > 300)
    logits <- logits - logits[cbind(seq_len(nrow(logits)),
                                    max.col(logits, ties.method = "first"))]
  e <- exp(logits)
  e / rowSums(e)
}

# Input validation: Check if positive
check_positive <- function(...) {
  args <- list(...)
  for (name in names(args)) {
    val <- args[[name]]
    if (!is.numeric(val) || any(val <= 0, na.rm = TRUE))
      stop(sprintf("Expected %s > 0, got %s", name, paste(val, collapse=" ")), call. = FALSE)
  }
}

# Input validation: Check if non-negative
check_nonneg <- function(...) {
  args <- list(...)
  for (name in names(args)) {
    val <- args[[name]]
    if (!is.numeric(val) || any(val < 0, na.rm = TRUE))
      stop(sprintf("Expected %s >= 0, got %s", name, paste(val, collapse=" ")), call. = FALSE)
  }
}

# Input validation: Check if value is in allowed choices
check_in <- function(choices, ...) {
  args <- list(...)
  for (name in names(args)) {
    val <- args[[name]]
    if (!all(val %in% choices))
      stop(sprintf("%s value '%s' not recognized. Choose from: %s",
                   name, paste(val, collapse=" "), paste(choices, collapse=", ")),
           call. = FALSE)
  }
}

# Modal (Hard) Assignment of Probabilities
modal <- function(resp, clip = FALSE) {
  max_idx <- max.col(resp, ties.method = "random")
  modal_resp <- matrix(0, nrow = nrow(resp), ncol = ncol(resp))
  modal_resp[cbind(1:nrow(resp), max_idx)] <- 1
  if (clip) modal_resp <- pmax(pmin(modal_resp, 1 - 1e-15), 1e-15)
  return(modal_resp)
}

# Multiple categorical one-hot encoding (0-indexed input)
max_one_hot <- function(mat, max_n_outcomes = NULL, total_outcomes = NULL) {
  n_samples <- nrow(mat)
  n_features <- ncol(mat)

  if (is.null(max_n_outcomes) || is.null(total_outcomes)) {
    outcomes <- apply(mat, 2, max, na.rm = TRUE) + 1
    total_outcomes <- sum(outcomes)
    max_n_outcomes <- max(outcomes)
  }

  one_hot <- matrix(0, nrow = n_samples, ncol = n_features * max_n_outcomes)

  for (c in 1:n_features) {
    integer_codes <- mat[, c]
    not_observed <- is.na(integer_codes)
    integer_codes[not_observed] <- 0
    col_indices <- integer_codes + (c - 1) * max_n_outcomes + 1
    one_hot[cbind(1:n_samples, col_indices)] <- 1
    if (any(not_observed)) {
      start_col <- (c - 1) * max_n_outcomes + 1
      end_col   <- c * max_n_outcomes
      one_hot[not_observed, start_col:end_col] <- NA
    }
  }

  return(list(one_hot = one_hot,
              max_n_outcomes = max_n_outcomes,
              total_outcomes = total_outcomes))
}

# Moore-Penrose pseudoinverse (pure base R)
pinv <- function(X, tol = sqrt(.Machine$double.eps)) {
  s <- svd(X)
  d <- s$d
  d_inv <- ifelse(d > tol * d[1], 1/d, 0)
  return(s$v %*% diag(d_inv, nrow = length(d)) %*% t(s$u))
}

# pinv() of a symmetric matrix after scaling it to a unit diagonal, then
# scaled back: X^+ = D^-1 (D^-1 X D^-1)^+ D^-1 with D = sqrt|diag X|. pinv()'s
# cutoff is relative to the largest singular value, so on an information
# matrix it depends on the units of the data: a covariate measured in years
# rather than decades multiplies its slope's curvature by a hundred and can
# push a weakly determined but genuine direction (a small class's intercept
# and slope) under the cutoff, where it is dropped and reported with zero
# variance. After the scaling the cutoff reads a correlation-like matrix, so
# it drops only what is singular whatever the units. Where X is invertible
# the result is X's inverse either way.
.pinv_scaled <- function(X, tol = sqrt(.Machine$double.eps)) {
  d <- sqrt(abs(diag(X)))
  d[!is.finite(d) | d == 0] <- 1
  pinv(X / outer(d, d), tol) / outer(d, d)
}

# Each covariate column's standard deviation over its observed values, 1 where
# it is undefined or zero: the scale a fitting loop divides a covariate by so
# that its fixed-size safeguards do not depend on the covariate's units.
.covariate_sds <- function(Z) {
  Z <- as.matrix(Z)
  if (!ncol(Z)) return(numeric(0))
  s <- apply(Z, 2, stats::sd, na.rm = TRUE)
  s[!is.finite(s) | s <= 0] <- 1
  unname(s)
}

# Central-difference steps sized to each parameter's own scale. The usual
# step 1e-4 * max(1, |theta|) is a fixed size in the parameter's units, so a
# slope on a covariate measured in large units (age in days, income in
# dollars), whose standard error is tiny, gets a step that is a sizeable
# fraction of that error, and the curvature read across it is no longer the
# curvature at the estimate. Any coordinate whose step exceeds `ratio` of a
# standard error (1/sqrt of `info_diag`, its information) is given `target` of
# one instead; the rest keep theirs, so an ordinary fit's derivatives are
# unchanged. Returns the steps with the indices changed in attribute
# "refined": only those shrunk by more than half, so that a caller repeating
# the refinement stops once the steps settle.
.fd_refine_steps <- function(h, info_diag, ratio = 0.1, target = 0.01) {
  s <- sqrt(abs(info_diag))
  r <- which(is.finite(s) & s > 0 & h * s > ratio)
  r <- r[target / s[r] < 0.5 * h[r]]
  h[r] <- target / s[r]
  attr(h, "refined") <- r
  h
}

# Repeats .fd_refine_steps() until the steps settle (five rounds at most).
# The information read across a step far too coarse is not merely inaccurate
# but can be far too small -- across thirty logits a case's probability
# saturates and the curvature vanishes -- so one round can leave the step
# too coarse. `info()` returns the current estimate of the information's
# diagonal; the caller passes the larger of the differenced curvature and the
# scores' outer product, which needs no step where the scores are exact.
# `redo(h, r)` takes the derivatives again at steps `h`, `r` the coordinates
# whose steps changed. Returns the final steps.
.fd_refine_loop <- function(h, info, redo, rounds = 5L, ...) {
  h <- as.vector(h)
  for (i in seq_len(rounds)) {
    hn <- .fd_refine_steps(h, info(), ...)
    r  <- attr(hn, "refined")
    if (!length(r)) break
    h <- as.vector(hn)
    redo(h, r)
  }
  h
}

# Central-difference Hessian of an objective from its gradient `grad`,
# symmetrised, at steps `h`, with any coordinate whose step is too coarse for
# its own standard error differenced again (.fd_refine_loop()).
#
# With `inner`, `grad(x, hs)` is itself a difference at steps `hs`, taken as a
# tenth of these; any resizing then changes every gradient, and the whole
# matrix is taken again. `opg(hs)`, where given, is the scores' outer-product
# diagonal at those steps, a second estimate of the information. The steps
# used are returned in attribute "h".
.fd_hessian_grad <- function(grad, par, h = 1e-4 * pmax(1, abs(par)),
                             inner = FALSE, opg = NULL) {
  g <- if (inner) function(x) grad(x, h / 10) else grad
  col <- function(j) {
    a <- par; a[j] <- a[j] + h[j]
    b <- par; b[j] <- b[j] - h[j]
    (g(a) - g(b)) / (2 * h[j])
  }
  p <- length(par)
  H <- vapply(seq_len(p), col, numeric(p))
  h <- .fd_refine_loop(h,
    info = function() pmax(abs(diag(H)), if (is.null(opg)) 0 else opg(h / 10)),
    redo = function(hn, r) {
      h <<- hn
      if (inner) H <<- vapply(seq_len(p), col, numeric(p))
      else for (j in r) H[, j] <<- col(j)
    })
  H <- (H + t(H)) / 2
  attr(H, "h") <- h
  H
}

# Design-adjusted "meat" matrix for the robust sandwich estimator under a
# complex survey design (Taylor-series linearization).
#
# Given an N x P matrix of individual-level score (gradient) vectors, the
# scores are aggregated to the primary sampling unit (PSU) level within each
# stratum and combined as
#
#   B = sum_o (C_o / (C_o - 1)) sum_c (g_oc - g_bar_o)(g_oc - g_bar_o)^T
#
# where o indexes strata, c indexes the C_o PSUs in stratum o, g_oc is the
# summed score over all cases in PSU c, and g_bar_o is the mean PSU score in
# the stratum. The finite population correction is omitted, which is the
# standard choice for large-scale surveys where it approaches 1.
#
# PSUs are identified within strata: an identical cluster label appearing in
# two different strata denotes two distinct PSUs.
#
# Singleton strata (C_o = 1) make the C_o/(C_o - 1) multiplier undefined.
# They are handled with the "adjust" / centered-at-grand-mean convention:
# the single PSU is centered on the overall mean of all PSU scores and the
# multiplier defaults to 1, which contributes a conservative variance term
# rather than dropping the stratum.
compute_survey_B <- function(score_mat, strata, cluster) {
  score_mat <- as.matrix(score_mat)
  P <- ncol(score_mat)
  B <- matrix(0, nrow = P, ncol = P)

  # Combined key so PSUs are unique within (and only within) their stratum.
  psu_key <- paste(strata, cluster, sep = "\r")

  # Every PSU's summed score in one pass (rowsum(), in order of first
  # appearance), and the stratum each PSU belongs to. Looking each PSU's rows
  # up with which() instead cost a pass over the data per PSU: with 3,750
  # PSUs on 30,000 cases, 86% of a one-step survey fit, which forms this meat
  # at every M-step.
  g_all_psu <- rowsum(score_mat, psu_key, reorder = FALSE)
  psu_str   <- strata[match(rownames(g_all_psu), psu_key)]
  dimnames(g_all_psu) <- NULL

  # Grand mean of PSU-aggregated scores, used to center singleton strata.
  g_bar_grand <- colMeans(g_all_psu)

  for (o in unique(strata)) {
    # Aggregate individual scores to the PSU level within this stratum.
    g_oc <- g_all_psu[which(psu_str == o), , drop = FALSE]
    C_o  <- nrow(g_oc)

    if (C_o == 1L) {
      # Singleton stratum: center on the grand mean, multiplier = 1.
      centered  <- sweep(g_oc, 2, g_bar_grand, "-")
      stratum_B <- crossprod(centered)
    } else {
      # Standard linearization: center on the stratum mean.
      g_bar_o   <- colMeans(g_oc)
      centered  <- sweep(g_oc, 2, g_bar_o, "-")
      stratum_B <- (C_o / (C_o - 1)) * crossprod(centered)
    }

    B <- B + stratum_B
  }

  return(B)
}

# The meat of a sandwich over case-level scores (already carrying their case
# weights). Under a survey design it is the linearization above. Without one it
# is N / (N - 1) times the plain outer product, NOT centred on the mean score:
# every case is its own PSU, and at a penalised maximum the data's scores do
# not sum to zero -- they balance the prior's gradient -- so centring would
# remove a piece of the estimating equation the sandwich is built on. Without
# a prior the two coincide.
#
# `n` is the number of cases in the N / (N - 1) factor: the rows, unless each
# row stands for several cases (frequency weights), when it is their total.
.score_meat <- function(S, strata = NULL, cluster = NULL, survey = FALSE,
                        n = nrow(S)) {
  if (isTRUE(survey)) return(compute_survey_B(S, strata, cluster))
  S <- as.matrix(S)
  (n / max(n - 1, 1)) * crossprod(S)
}

# What multiplies each case's score before the meat's outer product. A sampling
# weight w stands for one sampled case counted w times, so its score enters as
# w s and the meat is sum w^2 s s'. A frequency weight w is w identical cases,
# each contributing its own s s', so the score enters as sqrt(w) s and the meat
# is sum w s s' -- what the same data expanded to one row per case give
# unweighted.
.meat_weights <- function(w, weight_type = "sampling") {
  if (identical(weight_type, "frequency")) sqrt(w) else w
}

# The case count for .score_meat()'s N / (N - 1) factor.
.meat_n <- function(w, weight_type = "sampling") {
  if (identical(weight_type, "frequency")) sum(w) else length(w)
}

# Relative Entropy (normalised by log(K), scales 0-1)
relative_entropy <- function(absolute_entropy, n_samples, n_classes) {
  if (n_classes <= 1) return(1)
  rel_ent <- 1 - (absolute_entropy / (n_samples * log(n_classes)))
  return(max(0, min(1, rel_ent)))
}

# Completion of incomplete covariates for structural models under the
# endogenous-constrained-x approach (Sterba, 2014, Multivariate Behavioral
# Research, 49, 614-632; see also Depaoli, Jia & Visser, 2025).
#
# Rather than listwise deleting cases with missing covariates or filling them
# with an unconditional column mean, the covariates are treated as endogenous
# with a single Gaussian marginal distribution whose parameters are held
# common across latent classes. Each missing block of a row is filled with its
# conditional expectation given the observed block under that shared Gaussian,
#
#   E[x_mis | x_obs] = mu_mis + Sigma_{mis,obs} Sigma_{obs,obs}^{-1} (x_obs - mu_obs),
#
# which is the best linear predictor and uses the inter-covariate associations
# (the off-diagonal of Sigma) instead of ignoring them. Holding the marginal
# class-invariant is what lets the joint likelihood recover the conditional
# model: the marginal density cancels from the class posteriors (Sterba, 2014,
# eq. 13), so completion never lets covariate shape define the class structure.
#
# On complete data this function is an exact no-op, preserving the equivalence
# between the conditional (exogenous-x) and joint (endogenous-constrained-x)
# specifications that holds when covariates are fully observed.
complete_covariates <- function(Z) {
  Z <- as.matrix(Z)
  if (ncol(Z) == 0L || !anyNA(Z)) return(Z)

  mu <- colMeans(Z, na.rm = TRUE)

  # A column with no observed values cannot inform any conditional mean. Centre
  # it at zero and warn, matching the previous all-NA safeguard.
  all_na <- is.nan(mu)
  if (any(all_na)) {
    warning(sprintf(
      paste0("complete_covariates: column(s) %s are entirely NA. ",
             "Centring at 0. Check your data for completely missing covariates."),
      paste(which(all_na), collapse = ", ")))
    mu[all_na] <- 0
  }

  p <- ncol(Z)
  if (p == 1L) {
    # A single covariate has nothing to condition on, so the conditional mean
    # under the shared Gaussian reduces to the marginal mean.
    na_idx <- is.na(Z[, 1L])
    Z[na_idx, 1L] <- mu[1L]
    return(Z)
  }

  # Class-invariant covariance of the covariates. Pairwise-complete estimation
  # uses every observed cell; a small ridge keeps the observed blocks solvable.
  Sigma <- stats::cov(Z, use = "pairwise.complete.obs")
  Sigma[is.na(Sigma)] <- 0
  diag(Sigma) <- diag(Sigma) + 1e-6

  miss_rows <- which(rowSums(is.na(Z)) > 0L)
  for (i in miss_rows) {
    mis <- which(is.na(Z[i, ]))
    obs <- which(!is.na(Z[i, ]))
    if (length(obs) == 0L) {
      Z[i, mis] <- mu[mis]                 # whole row missing: marginal mean
      next
    }
    S_oo_inv  <- .pinv_scaled(Sigma[obs, obs, drop = FALSE])
    S_mo      <- Sigma[mis, obs, drop = FALSE]
    Z[i, mis] <- mu[mis] +
      as.vector(S_mo %*% S_oo_inv %*% (Z[i, obs] - mu[obs]))
  }
  Z
}

# Complete only the covariate columns carried by a structural sub-model, under
# the endogenous-constrained-x scheme. For distal-outcome models the first
# column of Y is the endogenous outcome and is left untouched (its own
# likelihood masks missing values via FIML); the remaining columns are
# covariates/moderators. For a class-prediction (covariate) model every column
# is a covariate. A nested model is completed block by block, so a distal
# block's outcome column stays missing there too; completing its columns all
# at once, as the generic branch would, fills a missing outcome as though it
# were a covariate.
complete_structural_covariates <- function(sm, Y) {
  if (is.null(Y) || is.null(sm)) return(Y)
  Y <- as.matrix(Y)
  if (inherits(sm, "nested")) {
    start <- 0L
    for (name in names(sm$models)) {
      idx   <- start + seq_len(sm$columns_per_model[[name]])
      start <- start + length(idx)
      Y[, idx] <- complete_structural_covariates(sm$models[[name]],
                                                 Y[, idx, drop = FALSE])
    }
    return(Y)
  }
  # A mediation block's mediator and outcomes are modelled (a missing one is
  # integrated out by its own likelihood); only its covariates are completed.
  if (inherits(sm, "mediation_path")) {
    dep <- sm$n_outcomes + (sm$n_mediators %||% 1L)
    if (ncol(Y) > dep)
      Y[, -seq_len(dep)] <- complete_covariates(Y[, -seq_len(dep), drop = FALSE])
    return(Y)
  }
  distal_types <- c("distal_continuous", "distal_continuous_regression",
                    "distal_continuous_pooled", "distal_pooled",
                    "distal_regression", "distal_categorical")
  if (inherits(sm, distal_types)) {
    if (ncol(Y) > 1L)
      Y[, -1L] <- complete_covariates(Y[, -1L, drop = FALSE])
  } else {
    Y <- complete_covariates(Y)
  }
  Y
}

# ==============================================================================
# Shared helpers for categorical distal outcome models
# (used by both distal_regression.R and distal_pooled.R)
# ==============================================================================

# One-hot encode a 1-indexed integer vector Y into an (n x max_val) matrix.
# Missing values produce all-zero rows.
distal_one_hot <- function(Y, max_val) {
  n   <- length(Y)
  out <- matrix(0, nrow = n, ncol = max_val)
  valid <- !is.na(Y)
  if (any(valid)) out[cbind(which(valid), Y[valid])] <- 1
  return(out)
}

# Multinomial softmax forward pass.
# The first category is the reference (fixed logit = 0).
# @param Z        N x D design matrix
# @param beta_matrix (M-1) x D coefficient matrix
# A length-n vector recycles down the columns of an n-row matrix, so `x - v`
# and `x / v` take row i's value from v[i]: the same arithmetic sweep() does,
# without the transposed copy sweep() builds (this runs once per Newton step
# of every categorical outcome's M-step).
distal_forward <- function(Z, beta_matrix) {
  logits_active <- Z %*% t(beta_matrix)
  logits_full   <- cbind(0, logits_active)
  exp_logits    <- exp(logits_full - as.vector(.row_max(logits_full)))
  exp_logits / rowSums(exp_logits)
}

# ==============================================================================
# prepare_covariates()
#
# Converts a user-supplied Y (data.frame, matrix, or vector) into a plain
# numeric matrix suitable for structural models, with two behaviours:
#
#   * Numeric / integer columns are passed through unchanged.
#   * Factor / character columns are dummy-coded (reference = first level):
#       - 2-level factor  → 1 binary column named after the variable
#       - k-level factor  → k-1 columns named "var.level2", "var.level3", ...
#
# Column names are always preserved / generated, so downstream summary
# functions can display real variable names instead of Z1, Z2, etc.
#
# The result also carries a "covariate_terms" attribute: one entry per column
# naming the *original* variable it came from, so that the k-1 dummies of a
# k-level factor can be recognised as one term. Column names alone cannot do
# this — recovering the grouping from "Marital.Single" by pattern matching is
# ambiguous the moment two variables share a prefix (Age and Age_Decades) — and
# the grouping is what an omnibus test of a multi-category covariate needs.
# ==============================================================================
prepare_covariates <- function(Y, min_level_n = 5L) {
  # Plain numeric matrix — nothing to do. An already-prepared matrix passes
  # through here on its way into fit_mixture_internal(), so returning it
  # untouched is also what preserves the terms attribute set below.
  if (is.matrix(Y) && is.numeric(Y)) return(Y)

  # Bare numeric vector — wrap in single-column matrix
  if (is.numeric(Y) && is.null(dim(Y)))
    return(matrix(Y, ncol = 1L,
                  dimnames = list(NULL, deparse(substitute(Y)))))

  df <- as.data.frame(Y)
  out_cols <- vector("list", ncol(df))
  out_terms <- vector("list", ncol(df))
  levels_seen <- list()
  idx <- 0L

  for (nm in names(df)) {
    col <- df[[nm]]

    # ── numeric / integer: pass through ──────────────────────────────────────
    if (is.numeric(col) || is.integer(col)) {
      idx <- idx + 1L
      m   <- matrix(as.numeric(col), ncol = 1L,
                    dimnames = list(NULL, nm))
      out_cols[[idx]]  <- m
      out_terms[[idx]] <- nm
      next
    }

    # ── factor / character: dummy-code ───────────────────────────────────────
    if (!is.factor(col)) col <- factor(col)

    # Levels with no observations get no dummy. They typically appear when the
    # data were subset (e.g. one country from a pooled file) without
    # droplevels(); keeping them would print a degenerate OR = 1.00 [1, 1]
    # row that reads like a result but is an artifact of the empty column.
    n_unused <- sum(table(col) == 0L)
    if (n_unused > 0L) {
      col <- droplevels(col)
      message(sprintf(
        "prepare_covariates: dropped %d unused level%s of '%s'.",
        n_unused, if (n_unused == 1L) "" else "s", nm))
    }
    lvls <- levels(col)

    if (length(lvls) < 2L) {
      warning(sprintf(
        "prepare_covariates: variable '%s' has fewer than 2 levels and will be dropped.",
        nm))
      next
    }

    # A level observed a handful of times still gets its dummy — dropping
    # observed data silently would be worse — but its coefficient rests on
    # almost no information, so say so before the summary prints an enormous
    # confidence interval without explanation.
    counts <- table(col)
    small  <- counts[counts < min_level_n]
    if (length(small))
      warning(sprintf(
        paste0("Covariate '%s': level%s %s ha%s fewer than %d observations; ",
               "the corresponding coefficients will be unstable. Consider ",
               "merging sparse categories."),
        nm, if (length(small) == 1L) "" else "s",
        paste0("'", names(small), "' (n = ", small, ")", collapse = ", "),
        if (length(small) == 1L) "s" else "ve", min_level_n),
        call. = FALSE)

    other <- lvls[-1L]   # reference = first level
    levels_seen[[nm]] <- lvls

    if (length(other) == 1L) {
      # Binary: single column named "var.Level" so the active level is clear
      idx <- idx + 1L
      out_cols[[idx]] <- matrix(as.integer(col == other),
                                ncol = 1L,
                                dimnames = list(NULL, paste0(nm, ".", other)))
      out_terms[[idx]] <- nm
    } else {
      # Multicategorical: k-1 columns named "var.levelX"
      idx <- idx + 1L
      m   <- matrix(0L, nrow = length(col), ncol = length(other),
                    dimnames = list(NULL, paste0(nm, ".", other)))
      for (j in seq_along(other))
        m[, j] <- as.integer(col == other[j])
      out_cols[[idx]]  <- m
      out_terms[[idx]] <- rep(nm, length(other))
    }
  }

  out <- do.call(cbind, out_cols[seq_len(idx)])
  attr(out, "covariate_terms") <- unlist(out_terms[seq_len(idx)], use.names = FALSE)
  if (length(levels_seen)) attr(out, "covariate_levels") <- levels_seen
  out
}

# ==============================================================================
# Warnings raised inside a sweep over K
# ==============================================================================
#
# compare_mixtures() and compare_longitudinal() fit one model per K. A warning
# one of those fits raises used to reach the user bare, after the table, with
# nothing saying which K it came from. `.sweep_collect()` runs one fit,
# holding back its warnings (each kept as the condition it was, class and
# all); `.sweep_reraise()` raises them once the loop is done, prefixed with the
# model they belong to, an identical message from several K raised once with
# all of them named. The condition keeps its class, so a muffle written for
# it (here or in the user's own withCallingHandlers()) still matches.
.sweep_collect <- function(expr, k, store) {
  withCallingHandlers(expr, warning = function(w) {
    store$w[[length(store$w) + 1L]] <- list(k = k, cond = w)
    invokeRestart("muffleWarning")
  })
}

.sweep_reraise <- function(store, unit = "class") {
  if (!length(store$w)) return(invisible(NULL))
  msgs <- vapply(store$w, function(x) conditionMessage(x$cond), "")
  for (m in unique(msgs)) {
    hit <- which(msgs == m)
    ks  <- unlist(lapply(store$w[hit], `[[`, "k"))
    ks  <- if (is.numeric(ks)) sort(unique(ks)) else unique(ks)
    lead <- if (length(ks) == 1L) sprintf("%s-%s model: ", ks, unit) else
      sprintf("Models with %s %s: ",
              paste0(paste(ks[-length(ks)], collapse = ", "), " and ", ks[length(ks)]),
              if (unit == "class") "classes" else "statuses")
    cond <- store$w[[hit[1L]]]$cond
    cond$message <- paste0(lead, m)
    cond$call <- NULL
    warning(cond)
  }
  invisible(NULL)
}

# ==============================================================================
# Term grouping for a prepared covariate matrix
# ==============================================================================
#
# `.covariate_terms()` answers "which original variable did each column come
# from?". It reads the attribute prepare_covariates() sets, and falls back to
# the column names when there is none — which is the right answer for a plain
# numeric matrix the user supplied directly, where every column is its own term.
#
# `.cbind_covariates()` is cbind() that carries the grouping across, since
# cbind() drops attributes; the covariate matrix is assembled in pieces when an
# outcome column or a grouping variable's design is bound alongside it.
# `.keep_covariate_attrs()` is the same for a row subset.

# `M` with `from`'s "covariate_terms" / "covariate_levels" attributes, which
# `[` drops: a row subset of a prepared predictor matrix keeps them.
.keep_covariate_attrs <- function(M, from) {
  for (a in c("covariate_terms", "covariate_levels"))
    if (!is.null(attr(from, a))) attr(M, a) <- attr(from, a)
  M
}

.covariate_terms <- function(M) {
  if (is.null(M)) return(NULL)
  tm <- attr(M, "covariate_terms")
  if (!is.null(tm) && length(tm) == ncol(M)) return(as.character(tm))
  nms <- colnames(M)
  if (!is.null(nms)) return(as.character(nms))
  paste0("V", seq_len(ncol(M)))
}

.cbind_covariates <- function(...) {
  parts <- list(...)
  parts <- parts[!vapply(parts, is.null, logical(1))]
  if (!length(parts)) return(NULL)
  terms <- unlist(lapply(parts, .covariate_terms), use.names = FALSE)
  lvls  <- do.call(c, lapply(parts, attr, "covariate_levels"))
  out   <- do.call(cbind, parts)
  attr(out, "covariate_terms") <- terms
  if (length(lvls)) attr(out, "covariate_levels") <- lvls
  out
}

# The fit_mixture() arguments a longitudinal wrapper passes on through `...`
# (`dots`: their names, unevaluated) but whose models it does not build:
# multiple groups, and direct effects of covariates on items. Refused by name
# before they reach fit_mixture(), where they would fail on an argument the
# wrapper never sets.
# A name in `...` that `fn` does not take was dropped without a word, so a
# misspelled argument ran a different model. Names starting with a dot are
# the package's own internal hand-offs and pass. The nearest argument name
# is suggested when one is close.
.refuse_unknown_dots <- function(fn, nms, n_dots, takes) {
  if (n_dots == 0L) return(invisible(NULL))
  if (is.null(nms) || any(!nzchar(nms)))
    stop(sprintf("Every argument after the documented ones in %s() must be named.",
                 fn), call. = FALSE)
  bad <- setdiff(nms[!startsWith(nms, ".")], takes)
  if (!length(bad)) return(invisible(NULL))
  d <- utils::adist(bad[1], takes)[1, ]
  hint <- if (min(d) <= 3) sprintf(" Did you mean `%s`?", takes[which.min(d)]) else ""
  stop(sprintf("%s() has no argument %s.%s See ?%s for its arguments.", fn,
               paste0("`", bad, "`", collapse = ", "), hint, fn), call. = FALSE)
}

.refuse_wrapper_dots <- function(fn, dots) {
  grp <- intersect(dots, c("group", "group_effects", "group_invariant_items",
                                  "group_invariant_params", "group_prevalence_equal"))
  if (length(grp))
    stop(sprintf(paste0(
      "%s() does not fit multiple-group models, so `%s` is not available ",
      "here. To compare groups, enter the grouping variable in `predictors`, ",
      "or fit each group on its own."), fn, grp[1]), call. = FALSE)
  dif <- intersect(dots, c("predictors_items", "predictors_items_by_class"))
  if (length(dif))
    stop(sprintf(paste0(
      "%s() does not fit direct effects of covariates on the indicators, so ",
      "`%s` is not available here; it is a fit_mixture() option for binary ",
      "and ordinal items measured once."), fn, dif[1]), call. = FALSE)
  invisible(NULL)
}

# A wrapper's `...` travels down to fit_mixture(), then to the fitting engine
# and the emission constructors, and each layer keeps the names it knows and
# drops the rest, so a misspelled argument (`time_invariance` for
# `measurement_invariance`) used to fit the default model without a word.
# The names are consumed several layers down, so the check is generous: a
# name is known if the wrapper, fit_mixture() or the engine takes it, or if
# any function of the package reads it from its `...`. Anything else draws a
# warning, not an error, so a name this scan misses costs a note, never a fit.
# Free for the usual call: the package scan runs only when a name is left
# over, once a session.
.warn_unknown_wrapper_dots <- function(fn, nms, own) {
  if (!length(nms)) return(invisible(NULL))
  nms <- nms[nzchar(nms) & !startsWith(nms, ".")]
  if (!length(nms)) return(invisible(NULL))
  bad <- setdiff(nms, c(own, names(formals(fit_mixture)),
                        names(formals(fit_mixture_internal))))
  if (length(bad)) bad <- setdiff(bad, .names_read_from_dots())
  if (!length(bad)) return(invisible(NULL))
  own  <- setdiff(own, "...")
  pool <- unique(c(own, setdiff(names(formals(fit_mixture)), "...")))
  tail <- sub("^[^_]*", "", bad[1])
  d    <- utils::adist(bad[1], pool)[1, ]
  near <- pool[d == min(d) & d <= min(3, max(1, nchar(bad[1]) %/% 3))]
  if (!length(near) && nzchar(tail)) near <- own[endsWith(own, tail)]
  hint <- if (length(near)) sprintf(" Did you mean `%s`?", near[1]) else ""
  warning(sprintf("%s() has no argument %s, so it was ignored.%s See ?%s.", fn,
                  paste0("`", bad, "`", collapse = ", "), hint, fn), call. = FALSE)
  invisible(NULL)
}

.dots_cache <- new.env(parent = emptyenv())

# Every argument name an emission constructor takes, or any function of the
# package reads from `...` (`list(...)$x`, `list(...)[["x"]]`, `dots$x`).
.names_read_from_dots <- function() {
  if (!is.null(.dots_cache$names)) return(.dots_cache$names)
  ns <- asNamespace("mixtureEM")
  out <- character()
  for (f in ls(ns, all.names = TRUE)) {
    g <- get(f, ns)
    if (!is.function(g) || is.primitive(g)) next
    fm <- names(formals(g))
    if (endsWith(f, "_model") && "n_components" %in% fm) out <- c(out, fm)
    b <- paste(deparse(body(g)), collapse = " ")
    if (!grepl("...", b, fixed = TRUE) && !grepl("dots", b, fixed = TRUE)) next
    m <- regmatches(b, gregexpr(paste0(
      "(list\\(\\.\\.\\.\\)|dots)(\\$|\\[\\[\")[A-Za-z_][A-Za-z_.0-9]*"), b))[[1]]
    out <- c(out, sub(".*(\\$|\\[\\[\")", "", m))
  }
  .dots_cache$names <- unique(setdiff(out, "..."))
}

# Does a fit, or a call's survey arguments, carry a survey design: strata,
# clusters, or sampling weights that are not all equal? Frequency weights are
# not a design: they say how many cases a row stands for.
.has_design <- function(strata = NULL, cluster = NULL, weights = NULL,
                        weight_type = "sampling")
  !is.null(strata) || !is.null(cluster) ||
    (!identical(weight_type, "frequency") && length(weights) > 1L &&
       is.numeric(weights) && length(unique(weights[is.finite(weights)])) > 1L)
.fit_has_design <- function(fit)
  isTRUE(fit$has_survey_design) ||
    .has_design(weights = fit$sample_weights, weight_type = fit$weight_type)

# The model-based "hessian" standard errors assume simple random sampling.
# Under a survey design they are replaced by the design-based sandwich
# ("robust"), with a message, wherever a user asks for them.
.route_design_se <- function(se, design) {
  if (!identical(se, "hessian") || !isTRUE(design)) return(se)
  message("This fit has a survey design (sampling weights, strata or ",
          "clusters), which the model-based \"hessian\" standard errors ",
          "ignore; the design-based \"robust\" standard errors are reported ",
          "instead.")
  "robust"
}
