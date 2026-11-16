# ==============================================================================
# Duplicate and empty classes
# ==============================================================================
#
# A K-class likelihood has stationary points that are really (K-1)-class
# solutions: two classes with the same measurement parameters (the data cannot
# tell them apart, so how the cases are shared between them is arbitrary), or a
# class holding no cases at all. EM can stop at either one, because neither the
# E-step nor the M-step has a reason to pull the two copies apart or to put
# cases into the empty class. The log-likelihood there equals the (K-1)-class
# fit's, so the K-class fit is a search failure, not an answer: the K-class
# maximum is at least as high, and usually higher. See ?duplicate_classes.
#
# The check reads each case's log-likelihood under each class, which every
# measurement model already computes for its E-step, so it is one definition
# for every family: two classes are copies when no case is more likely under
# one than under the other. It never looks at the posteriors for that, since
# with class predictors the posteriors of two copies still differ.

#' Copied and empty classes
#'
#' @description
#' A fit with K classes can come back holding only K - 1 real ones: two of its
#' classes are copies of each other, or one class holds no cases at all. The
#' package warns when it sees either, and the comparison tables of
#' [`compare_mixtures()`] and [`compare_longitudinal()`] mark the row (`!` after
#' the log-likelihood, `NoGain = TRUE` in `$fit_table`). This page says what
#' such a fit is and what to do about it.
#'
#' @section What the fit is:
#' EM improves a solution one step at a time, and some starting points lead it
#' to a place it cannot leave even though it is not the best solution. Two
#' classes with the same parameters are one: every case is exactly as likely
#' under the first as under the second, so nothing in the data can pull them
#' apart, and each step splits the cases between them the same way as the step
#' before. A class with no cases has nothing to learn its parameters from, so
#' it stays empty. In both cases the model with K classes is really the model
#' with K - 1 classes written out with one class too many, and its
#' log-likelihood equals the (K - 1)-class fit's. The best K-class solution
#' is always at least as good, and almost always better.
#'
#' Such a fit is the search stopping early, not an answer about the data. It
#' says nothing about whether K classes exist: the class counts, the profiles,
#' and any test of K - 1 against K classes ([`lr_test()`], [`vlmr_test()`],
#' [`blrt()`]) all describe the (K - 1)-class model. A test on it returns a
#' statistic of zero, or close to it, because it compares a model with itself.
#'
#' @section What to do:
#' Fit the K-class model again with more random starts (`n_init`). Each start
#' is a different place for EM to begin, and the copy or the empty class is
#' where only some of them end. If a large `n_init` keeps returning one, the
#' data are probably not able to support K classes under this model. The
#' default priors (`bayes_constants`) make a copy unstable, so this happens
#' mostly to fits with the priors turned off.
#'
#' @section How it is detected:
#' Two classes are copies when no case's log-likelihood differs between them
#' by more than 0.001; two genuinely different classes differ by far more on
#' some case. A class is empty when its share of the posterior is less than
#' one case. In a comparison table, a row is also marked when its
#' log-likelihood is less than 0.01 above the row with one class fewer, since
#' a K-class maximum is never below a (K - 1)-class one.
#'
#' @seealso [`compare_mixtures()`], [`compare_longitudinal()`]
#' @name duplicate_classes
NULL

# Largest per-case gap, in log-likelihood units, between two classes that still
# counts as a copy. Copies differ by rounding only (EM keeps an exact copy
# exact); two genuinely different classes differ by far more on some case.
.duplicate_gap_tol <- 1e-3

# A class whose posterior mass is below this many cases is empty: it carries
# less than one case's worth of the sample.
.empty_class_cases <- 1

# Below this gain in log-likelihood over the (K-1)-class row, a sweep marks the
# K-class row as no better than K-1.
.no_gain_tol <- 0.01

# Each case's log-likelihood under each class, one n x K matrix per occasion for
# a transition model (whose classes are statuses at every occasion) and a single
# one otherwise. NULL when the fit does not carry what is needed, which leaves
# the fit unchecked rather than failing it.
.class_loglik_blocks <- function(fit) {
  X  <- fit$data
  mm <- fit$mm
  if (is.null(X) || is.null(mm)) return(NULL)
  tryCatch({
    if (inherits(fit, "lta_model")) {
      if (!inherits(mm, "blocks")) return(NULL)
      J <- mm$n_items
      lapply(seq_len(mm$n_blocks), function(b)
        log_likelihood(mm$models[[b]], X[, .time_block_cols(b, J), drop = FALSE]))
    } else list(log_likelihood(mm, X))
  }, error = function(e) NULL)
}

# Expected number of cases in each class: the posterior mass, weighted. For a
# transition model a status is empty only when it is empty at every occasion.
.class_case_counts <- function(fit) {
  w <- fit$sample_weights %||% fit$weights_vec
  if (inherits(fit, "lta_model")) {
    g <- fit$gamma
    if (!is.list(g) || !length(g)) return(NULL)
    cnt <- lapply(g, function(m) colSums((if (length(w) == nrow(m)) w else 1) * m))
    return(do.call(pmax, cnt))
  }
  if (is.null(fit$log_resp)) return(NULL)
  r <- exp(fit$log_resp)
  colSums((if (length(w) == nrow(r)) w else 1) * r)
}

# The duplicate pairs and empty classes of one fit, or NULL when there are none
# (or the fit cannot be checked). A three-step transition model is checked on
# its measurement model, the one that has statuses to duplicate.
.duplicate_classes <- function(fit) {
  if (!is.null(fit$step1) && inherits(fit$step1, "lta_model") &&
      .is_threestep_lta(fit)) fit <- fit$step1
  K <- fit$n_statuses %||% fit$n_components
  if (is.null(K) || K < 2L) return(NULL)
  L <- .class_loglik_blocks(fit)
  pairs <- NULL
  if (!is.null(L) && all(vapply(L, ncol, 1L) == K)) {
    for (a in seq_len(K - 1L)) for (b in (a + 1L):K) {
      gap <- max(vapply(L, function(m) {
        d <- abs(m[, a] - m[, b])
        d <- d[is.finite(d)]
        if (length(d)) max(d) else Inf
      }, 1))
      if (gap < .duplicate_gap_tol) pairs <- rbind(pairs, c(a, b))
    }
  }
  cnt   <- .class_case_counts(fit)
  empty <- if (length(cnt) == K) which(cnt < .empty_class_cases) else integer(0)
  # An empty class copies nothing worth naming: its parameters are whatever
  # the prior left them at, so it is reported as empty and not as a copy.
  if (length(empty) && !is.null(pairs))
    pairs <- pairs[!(pairs[, 1] %in% empty | pairs[, 2] %in% empty), ,
                   drop = FALSE]
  if (!is.null(pairs) && !nrow(pairs)) pairs <- NULL
  if (is.null(pairs) && !length(empty)) return(NULL)
  list(pairs = pairs, empty = empty, K = K,
       unit = if (inherits(fit, "lta_model")) "status" else "class")
}

# The warning text, short (the explanation is in ?duplicate_classes).
.duplicate_message <- function(d) {
  Unit  <- if (d$unit == "status") "Status" else "Class"
  Units <- if (d$unit == "status") "Statuses" else "Classes"
  units <- if (d$unit == "status") "statuses" else "classes"
  if (!is.null(d$pairs)) {
    p <- d$pairs[1L, ]
    sprintf(paste0(
      "%s %d and %d are copies of each other (no case is more likely under ",
      "one than the other), so this %d-%s fit is the %d-%s fit with one ",
      "split in two: a point EM can stop at. Refit with a larger n_init; see ",
      "?duplicate_classes."),
      Units, p[1], p[2], d$K, d$unit, d$K - 1L, d$unit)
  } else {
    e <- d$empty
    sprintf(paste0(
      "%s %s %s less than one case's worth of the sample, so this %d-%s fit ",
      "is a %d-%s fit with %s added: a point EM can stop at. Refit with a ",
      "larger n_init; see ?duplicate_classes."),
      if (length(e) == 1L) Unit else Units,
      paste(e, collapse = " and "), if (length(e) == 1L) "holds" else "hold",
      d$K, d$unit, d$K - length(e), d$unit,
      if (length(e) == 1L) "an empty one" else paste("empty", units))
  }
}

# Raised as a classed condition, so the sweeps and the user's own handlers can
# match it by class. Returns whether it fired.
.warn_duplicate <- function(d) {
  if (is.null(d)) return(invisible(FALSE))
  warning(structure(class = c("mixtureEM_duplicate_class", "warning",
                              "condition"),
                    list(message = .duplicate_message(d), call = NULL)))
  invisible(TRUE)
}

# The sweeps' check. A row is marked `NoGain` when the fit itself holds a copy
# or an empty class, or when its log-likelihood gains less than `.no_gain_tol`
# over the row above (a K-class maximum is never below a (K-1)-class one, so a
# loss is the same failure). Only a row whose K is one more than the previous
# row's is compared on the likelihood. Each marked row gets one warning, held
# in `held` so .sweep_reraise() names the model it belongs to.
.sweep_flag_duplicates <- function(tab, models, held) {
  n    <- nrow(tab)
  flag <- logical(n)
  for (i in seq_len(n)) {
    k   <- tab$Classes[i]
    fit <- models[[paste0("K", k)]]
    d   <- if (is.null(fit)) NULL else .duplicate_classes(fit)
    gain <- if (i > 1L && is.numeric(k) && k > 1L && tab$Classes[i - 1L] == k - 1L)
      tab$LL[i] - tab$LL[i - 1L] else NA_real_
    low <- is.finite(gain) && gain < .no_gain_tol
    if (is.null(d) && !low) next
    flag[i] <- TRUE
    msg <- if (!is.null(d)) .duplicate_message(d) else .no_gain_message(
      k, if (inherits(fit, "lta_model")) "status" else "class")
    held$w[[length(held$w) + 1L]] <- list(k = k, cond = structure(
      class = c("mixtureEM_duplicate_class", "warning", "condition"),
      list(message = msg, call = NULL)))
  }
  tab$NoGain <- flag
  tab
}

.no_gain_message <- function(k, unit) {
  sprintf(paste0(
    "its log-likelihood is no higher than the %d-%s model's (a gain below ",
    "%s), so the search stopped short of the %d-%s maximum. Refit with a ",
    "larger n_init; see ?duplicate_classes."),
    k - 1L, unit, format(.no_gain_tol), k, unit)
}

# A test of K - 1 against K on a K-class fit that holds a copy or an empty
# class compares the smaller model with itself: the statistic is zero, or
# near it, by construction. Said once, before the test runs.
.warn_duplicate_test <- function(restricted, full) {
  k0 <- restricted$n_statuses %||% restricted$n_components
  k1 <- full$n_statuses %||% full$n_components
  if (is.null(k0) || is.null(k1) || !isTRUE(k1 > k0)) return(invisible(NULL))
  d <- .duplicate_classes(full)
  if (is.null(d)) return(invisible(NULL))
  warning(structure(class = c("mixtureEM_duplicate_class", "warning",
                              "condition"),
    list(message = sprintf(paste0(
      "The %d-%s model holds a copied or empty %s, so it is a %d-%s model ",
      "again and the test statistic is zero or near it by construction, not ",
      "evidence about %d %s. Refit it with a larger n_init first; see ",
      "?duplicate_classes."), k1, d$unit, d$unit, k1 - 1L, d$unit, k1,
      if (d$unit == "status") "statuses" else "classes"),
      call = NULL)))
  invisible(NULL)
}
