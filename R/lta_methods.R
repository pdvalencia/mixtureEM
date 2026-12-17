# ==============================================================================
# Latent transition analysis - extractors, tests, and display methods
# ==============================================================================

# ------------------------------------------------------------------------------
# Extractors
# ------------------------------------------------------------------------------

#' Transition Probability Matrices
#'
#' @description
#' Who moves where between occasions. Each row is a status at one occasion,
#' and it gives the probability that the people in it are in each status at
#' the next occasion. Rows sum to one; the diagonal is the probability of
#' staying put.
#'
#' There is one table per pair of adjacent occasions, or a single table when
#' the transitions are held equal over time (`transition_invariance` in
#' [`fit_lta()`]). With several latent classes (`n_classes` > 1 or
#' `mover_stayer = TRUE`) each class has its own tables, and `class` picks
#' one out.
#'
#' When covariates predict the transitions, every case has its own table.
#' The one returned is their average, each case weighted by its chance of
#' being in the row's status, so a row describes the people in that status.
#'
#' @param object An object returned by [`fit_lta()`].
#' @param occasion Optional index of a single transition (1 for the move from
#'   occasion 1 to occasion 2, and so on). Omit to get them all.
#' @param class Optional latent class, for a model fitted with `n_classes` > 1
#'   or `mover_stayer = TRUE`. Omit to get every class.
#' @return A matrix (rows the earlier status, columns the later one), or a
#'   named list of them when `occasion` is omitted and each pair of occasions
#'   has its own table. With several classes and no `class`, a list of those
#'   by class.
#' @seealso [`transition_patterns()`] for the whole sequence of statuses at
#'   once, rather than one pair of occasions at a time.
#' @examples
#' items <- ecls_reading[1:300, -1]   # five reading skills at four occasions
#' fit <- fit_lta(items, n_statuses = 3, times = 4, measurement = "binary",
#'                n_init = 3, random_state = 1)
#' transition_matrix(fit)               # one table per pair of occasions
#' transition_matrix(fit, occasion = 1)  # just the move from T1 to T2
#' @export
transition_matrix <- function(object, occasion = NULL, class = NULL) {
  if (!inherits(object, "lta_model"))
    stop("`object` must be a fitted latent transition model.", call. = FALSE)
  labs <- object$longitudinal$time_labels
  K    <- object$n_statuses
  C    <- object$n_classes %||% 1L
  st   <- paste0("Status ", seq_len(K))

  # A different number of statuses at each occasion: each table is the
  # earlier occasion's statuses by the later one's (R/lta_unequal.R).
  Ks <- .lta_k_at(object)
  one_class <- function(taus) {
    out <- lapply(seq_along(taus), function(i) {
      m <- taus[[i]]
      dimnames(m) <- list(from = st, to = st)
      if (!is.null(object$n_statuses_by_occasion))
        m <- m[seq_len(Ks[i]), seq_len(Ks[i + 1L]), drop = FALSE]
      m
    })
    names(out) <- sprintf("%s -> %s", labs[-length(labs)], labs[-1])
    # A shared table is returned as a bare matrix rather than a one-element
    # list, and without an extra attribute: print() already reports that the
    # transitions are held equal, and a stray attribute under the table is
    # noise.
    if (isTRUE(object$tau_homogeneous) && is.null(occasion)) return(out[[1]])
    if (!is.null(occasion)) return(out[[occasion]])
    out
  }

  if (C == 1L) return(one_class(object$tau))
  if (!is.null(class)) return(one_class(object$tau[[class]]))
  out <- lapply(object$tau, one_class)
  names(out) <- .lta_class_labels(object)
  out
}

#' @rdname class_assignments
#'
#' @details
#' For a latent transition model the assignment is of latent *status*, and a
#' status assignment is made at every occasion rather than once per case — the
#' same convention [`status_prevalences()`] and the entropy in
#' [`fit_lta()`]'s `metrics` already follow. Supply `occasion` to work with one
#' occasion at the shape the mixture methods return; omit it for all of them at
#' once. To assign the latent *class* of a mixture latent Markov model, use
#' `object$class_posterior`.
#'
#' `type = "viterbi"` decodes globally instead: it returns the single most
#' probable *sequence* of statuses across all occasions at once, rather than
#' the most probable status at each occasion taken separately. The two can
#' disagree — the occasion-by-occasion assignment above may string together a
#' sequence the model itself gives zero probability, if a locally-favoured
#' status at one occasion can only be reached by a transition the model
#' forbids or scores as unlikely, while Viterbi decoding can never do that. Its
#' `occasion` argument still selects one occasion's column of that path; it
#' does not change which path is decoded. With `n_classes` > 1 the class and
#' the path are decoded jointly, and the class each case was assigned to is
#' available as `attr(result, "class_assigned")`.
#'
#' @param occasion For an `lta_model`, the index of a single occasion. Omit for
#'   every occasion, which `type = "both"` does not support.
#' @export
class_assignments.lta_model <- function(object,
                                        type = c("modal", "posterior", "both",
                                                 "viterbi"),
                                        occasion = NULL, ...) {
  type <- match.arg(type)
  gam  <- object$gamma
  labs <- object$longitudinal$time_labels
  st   <- paste0("Status ", seq_len(object$n_statuses))

  if (type == "viterbi") {
    v <- .lta_viterbi(object)
    if (!is.null(occasion)) {
      if (length(occasion) != 1L || !occasion %in% seq_along(gam))
        stop("`occasion` must be a single index between 1 and ", length(gam),
             ".", call. = FALSE)
      return(v$path[, occasion])
    }
    out <- v$path
    colnames(out) <- labs
    attr(out, "probability")    <- exp(v$logp - object$ll_case)
    attr(out, "class_assigned") <- v$class
    return(out)
  }

  if (!is.null(occasion)) {
    if (length(occasion) != 1L || !occasion %in% seq_along(gam))
      stop("`occasion` must be a single index between 1 and ", length(gam),
           ".", call. = FALSE)
    g <- gam[[occasion]]
    modal <- max.col(g, ties.method = "first")
    if (type == "modal") return(modal)
    colnames(g) <- st
    g <- g[, seq_len(.lta_k_at(object)[occasion]), drop = FALSE]
    if (type == "posterior") return(g)
    return(data.frame(status      = modal,
                      probability = g[cbind(seq_len(nrow(g)), modal)],
                      g,
                      check.names = FALSE))
  }

  if (type == "both")
    stop("`type = \"both\"` needs a single `occasion`: an LTA case has one ",
         "status per occasion, not one overall.", call. = FALSE)

  if (type == "posterior") {
    Ks  <- .lta_k_at(object)
    out <- lapply(seq_along(gam), function(t) {
      g <- gam[[t]]; colnames(g) <- st
      g[, seq_len(Ks[t]), drop = FALSE]
    })
    names(out) <- labs
    return(out)
  }

  out <- vapply(gam, max.col, ties.method = "first",
                FUN.VALUE = integer(nrow(gam[[1]])))
  colnames(out) <- labs
  out
}

# Class labels, naming the stayer where there is one. The stayer is the last
# class by construction; see .lta_tau_allowed().
.lta_class_labels <- function(object) {
  C <- object$n_classes %||% 1L
  labs <- paste("Class", seq_len(C))
  if (isTRUE(object$mover_stayer)) {
    labs[C] <- paste0(labs[C], " (stayer)")
    labs[-C] <- paste0(labs[-C], " (mover)")
  }
  labs
}

#' Latent Status Prevalences by Occasion
#'
#' @description
#' How common each latent status is at each occasion: the share of the
#' sample in each status, one row per occasion.
#'
#' @param object An object returned by [`fit_lta()`].
#' @param type `"model"` (the default) gives the shares the fitted model
#'   implies: the first-occasion prevalences carried forward through the
#'   transition tables. `"posterior"` averages each case's posterior status
#'   probabilities instead.
#' @param class Optional latent class, for a model fitted with `n_classes` > 1
#'   or `mover_stayer = TRUE`. Without it the result is the whole sample.
#' @return An occasions-by-statuses matrix whose rows sum to one.
#' @seealso [`transition_patterns()`] for the whole sequence of statuses at
#'   once, rather than one occasion at a time.
#' @examples
#' items <- ecls_reading[1:300, -1]   # five reading skills at four occasions
#' fit <- fit_lta(items, n_statuses = 3, times = 4, measurement = "binary",
#'                n_init = 3, random_state = 1)
#' status_prevalences(fit)
#' status_prevalences(fit, type = "posterior")
#' @export
status_prevalences <- function(object, type = c("model", "posterior"),
                               class = NULL) {
  if (!inherits(object, "lta_model"))
    stop("`object` must be a fitted latent transition model.", call. = FALSE)
  type <- match.arg(type)
  C <- object$n_classes %||% 1L
  if (!is.null(class) && C == 1L)
    stop("`class` applies only to a model with more than one latent class.",
         call. = FALSE)

  if (type == "model") {
    if (is.null(class))
      return(.lta_mask_padding(object, .lta_bare_prevalences(object$prevalences)))
    return(attr(object$prevalences, "by_class")[[class]])
  }

  w <- object$weights_vec
  # A class's empirical prevalence weights each case by how likely it is to
  # belong to that class, which is what makes the per-class curves add back up
  # to the whole-sample one.
  gam <- if (is.null(class)) object$gamma else object$gamma_by_class[[class]]
  wc  <- if (is.null(class)) w else w * object$class_posterior[, class]
  P <- t(vapply(gam, function(g) colSums(g * wc) / sum(wc),
                numeric(object$n_statuses)))
  dimnames(P) <- dimnames(.lta_bare_prevalences(object$prevalences))
  .lta_mask_padding(object, P)
}

# class_sizes() for an LTA: status_prevalences()'s proportions, long, with the
# expected and modal counts beside them, one block of rows per occasion.
#' @rdname class_sizes
#' @export
class_sizes.lta_model <- function(object, ...) {
  P <- status_prevalences(object, type = "model")
  w <- object$weights_vec
  K <- object$n_statuses
  occ <- rownames(P) %||% paste0("T", seq_len(nrow(P)))
  rows <- lapply(seq_len(nrow(P)), function(t) {
    modal <- max.col(object$gamma[[t]], ties.method = "first")
    data.frame(occasion = occ[t], status = seq_len(K),
               proportion = as.vector(P[t, ]),
               n_expected = as.vector(P[t, ]) * sum(w),
               n_modal = vapply(seq_len(K), function(k) sum(w[modal == k]),
                                numeric(1)),
               stringsAsFactors = FALSE)
  })
  out <- do.call(rbind, rows)
  # A status that does not exist at an occasion is not a row of it.
  out <- out[!is.na(out$proportion), , drop = FALSE]
  rownames(out) <- NULL
  out
}

# Every possible sequence of statuses, one row per pattern, sorted by occasion
# 1, then occasion 2, and so on (the order `transition_matrix()` uses).
.transition_pattern_grid <- function(K, Tn, labs) {
  grid <- expand.grid(rep(list(seq_len(K)), Tn))[, Tn:1, drop = FALSE]
  colnames(grid) <- labs
  grid <- grid[do.call(order, as.list(grid)), , drop = FALSE]
  rownames(grid) <- NULL
  grid
}

# Model-implied probability of each status pattern in `grid`: delta propagated
# through the transition matrices along the path. With more than one latent
# class the classes are summed, weighted by `class_weights`, unless `class`
# picks one out.
#
# Shared by `transition_patterns(type = "model")` and by the flat-mixture
# rebuild `.absolute_fit_mar()` uses, so the two cannot drift apart.
.lta_pattern_probs <- function(object, grid, class = NULL) {
  Tn <- ncol(grid)
  C  <- object$n_classes %||% 1L
  one <- function(delta, tau) apply(grid, 1, function(p) {
    prob <- delta[p[1]]
    if (Tn > 1L) for (t in 2:Tn) prob <- prob * tau[[t - 1L]][p[t - 1L], p[t]]
    prob
  })
  if (C == 1L || !is.null(class)) {
    cc <- class %||% 1L
    return(one(object$delta_c[[cc]], object$tau_c[[cc]]))
  }
  Reduce(`+`, Map(function(cc, wt) wt * one(object$delta_c[[cc]],
                                           object$tau_c[[cc]]),
                  seq_len(C), object$class_weights))
}

# An LTA rewritten as the flat mixture it exactly is.
#
# A T-occasion, K-status latent transition model is a K^T-class latent class
# model whose components are the status *paths*: component m has weight
# P(S_1 = m_1, ..., S_T = m_T) -- delta propagated through the transitions --
# and, because each indicator loads on its own occasion's status only, item j
# of occasion t takes the row of its ordinary K x R probability matrix that
# path m assigns to occasion t. Conditional independence across items given
# the whole path is exactly the LTA's own assumption, so this is a rewrite,
# not an approximation.
#
# The rewrite is what lets `.absolute_fit_mar()` serve an `lta_model` without
# a second implementation of anything: that code only ever asks for a vector
# of mixture weights and one probability matrix per item, and knows nothing
# about where they came from. Handing it the *unexpanded* K-row matrices and
# a K-vector instead would silently fit a different model -- one latent
# variable behind all T occasions, i.e. every case forced onto a constant
# status path -- which is why this expansion exists rather than a guard lift.
#
# The measurement model is shared across latent classes in a mixture over
# chains (`.lta_class_state()` swaps only delta, tau and tau_allowed), so a
# multi-class fit needs no more than the class-weighted `gamma` that
# `.lta_pattern_probs()` already returns.
.lta_flat_mixture <- function(object, items) {
  K    <- object$n_statuses
  Tn   <- object$n_times
  labs <- object$longitudinal$time_labels %||% paste0("T", seq_len(Tn))
  grid <- .transition_pattern_grid(K, Tn, labs)

  n_items <- length(items) %/% Tn
  flat <- lapply(seq_along(items), function(j) {
    t  <- ((j - 1L) %/% n_items) + 1L      # .time_block_cols()'s layout
    it <- items[[j]]
    it$probs <- it$probs[grid[[t]], , drop = FALSE]
    it
  })
  list(items = flat, gamma = .lta_pattern_probs(object, grid))
}

#' Joint Latent-Status Pattern Table
#'
#' @description
#' Which whole sequences of statuses are common: one row per possible
#' sequence across every occasion, with the count and proportion of cases
#' following it. [`transition_matrix()`] and [`status_prevalences()`] look
#' at one or two occasions at a time; this table shows the full paths, such
#' as how many people move up once and stay there.
#'
#' @param object An object returned by [`fit_lta()`].
#' @param type Where the counts come from. `"model"` (the default) gives the
#'   shares the fitted model implies. `"posterior"` adds up each case's
#'   posterior probability of every path. `"modal"` counts each case's
#'   single most likely path. See "Which type".
#' @param class Optional latent class, for a model fitted with `n_classes` > 1.
#'   Applies only to `type = "model"`; ignored otherwise.
#'
#' @section Which type:
#' `"model"` carries the first-occasion prevalences forward through the
#' transition tables. With `n_classes` > 1 it sums over the classes,
#' weighted by their sizes, unless `class` picks one.
#'
#' `"posterior"` is exact, but it has to list every path for every case, so
#' it is slower. It is not available with `n_classes` > 1; use `"modal"`
#' there.
#'
#' `"modal"` counts the most likely whole path of each case, from
#' `class_assignments(object, "viterbi")`. That is not the same as counting
#' each occasion's most likely status separately: the separate counts can
#' put cases on a path the model itself gives zero probability (see
#' [`class_assignments()`]). For the more usual per-occasion table, use
#' `table(class_assignments(object, "modal"))`.
#'
#' @section Size limit:
#' The table has one row for each of the \eqn{K^T}{K^T} possible sequences
#' (`K` statuses, `T` occasions), whatever `type` is asked for, and it is
#' refused above 10,000 rows. For a larger model, use
#' [`transition_matrix()`] or [`status_prevalences()`], or decode each
#' case's own path with `class_assignments(object, "viterbi")`, which has
#' one row per case.
#'
#' @return A data frame with one integer column per occasion, named from the
#'   model's time labels, then `count` and `proportion`.
#' @seealso [`transition_matrix()`], [`status_prevalences()`].
#' @examples
#' items <- ecls_reading[1:300, -1]   # five reading skills at four occasions
#' fit <- fit_lta(items, n_statuses = 3, times = 4, measurement = "binary",
#'                n_init = 3, random_state = 1)
#' pat <- transition_patterns(fit)
#' head(pat[order(-pat$proportion), ])   # the most common paths
#' @export
transition_patterns <- function(object, type = c("model", "posterior", "modal"),
                                 class = NULL) {
  if (!inherits(object, "lta_model"))
    stop("`object` must be a fitted latent transition model.", call. = FALSE)
  type <- match.arg(type)
  labs <- object$longitudinal$time_labels
  K    <- object$n_statuses
  Tn   <- object$longitudinal$n_times
  C    <- object$n_classes %||% 1L

  # Every type returns one row per possible pattern, so the K^T grid is the
  # size of the *result*, not an implementation detail one type can avoid --
  # this cap therefore has to be checked before the grid is built, and applies
  # to all three types. (It was once checked inside the `"posterior"` branch
  # only, which put it after the grid it exists to prevent: the enumeration
  # had already been materialised by the time it was consulted, and a model
  # large enough to need it died allocating instead.)
  if (K^Tn > 10000)
    stop(sprintf(paste0(
      "`transition_patterns()` would enumerate %.0f patterns (K^T = %d^%d), ",
      "one row of the returned table each, which is refused above 10000. ",
      "Summarise a model this size one or two occasions at a time with ",
      "`transition_matrix()` or `status_prevalences()`, or decode each ",
      "case's own path with `class_assignments(object, \"viterbi\")`."),
      K^Tn, K, Tn), call. = FALSE)

  grid <- .transition_pattern_grid(K, Tn, labs)
  # A different number of statuses at each occasion: only the paths through
  # statuses that exist (R/lta_unequal.R).
  if (!is.null(object$n_statuses_by_occasion)) {
    Ks <- object$n_statuses_by_occasion
    ok <- Reduce(`&`, lapply(seq_len(Tn), function(t) grid[[t]] <= Ks[t]))
    grid <- grid[ok, , drop = FALSE]
    rownames(grid) <- NULL
  }

  if (type == "modal") {
    path <- as.data.frame(class_assignments(object, "viterbi"))
    obs_key  <- do.call(paste, c(path, sep = "_"))
    grid_key <- do.call(paste, c(as.list(grid), sep = "_"))
    n_obs <- as.numeric(table(factor(obs_key, levels = grid_key)))
  } else if (type == "model") {
    n_obs <- .lta_pattern_probs(object, grid, class) * sum(object$weights_vec)
  } else {
    if (C > 1L)
      stop("`type = \"posterior\"` is not available for a mixture over ",
           "chains (n_classes > 1); the path posterior would need the class ",
           "posterior folded in as well. Use `type = \"modal\"`, which ",
           "decodes the class and the path jointly, or `type = \"model\"` ",
           "with `class` set.", call. = FALSE)
    logB      <- .lta_emission_loglik(object$mm, object$data)
    log_delta <- .lta_log_delta(object)
    log_tau   <- .lta_log_tau(object)
    n         <- nrow(logB[[1]])
    n_obs <- apply(grid, 1, function(p) {
      logp <- (if (is.matrix(log_delta)) log_delta[, p[1]] else
        rep(log_delta[p[1]], n)) + logB[[1]][, p[1]]
      if (Tn > 1L) for (t in 2:Tn) {
        LT   <- log_tau[[t - 1L]]
        step <- if (is.list(LT)) LT[[p[t - 1L]]][, p[t]] else
          rep(LT[p[t - 1L], p[t]], n)
        logp <- logp + step + logB[[t]][, p[t]]
      }
      sum(object$weights_vec * exp(logp - object$ll_case))
    })
  }

  out <- grid
  out$count      <- n_obs
  out$proportion <- n_obs / sum(n_obs)
  out
}

# ------------------------------------------------------------------------------
# Absolute fit
# ------------------------------------------------------------------------------

#' Likelihood-Ratio Goodness-of-Fit Statistic
#'
#' @description
#' Computes the likelihood-ratio chi-square \eqn{G^2} (also written \eqn{L^2})
#' comparing the observed response-pattern frequencies with those the model
#' implies, together with its degrees of freedom
#' \eqn{df = W - P - 1}, where \eqn{W} is the number of cells in the contingency
#' table formed by crossing every item at every occasion and \eqn{P} the number
#' of free parameters (Collins & Lanza, 2010, sec. 4.3.2 and 7.6).
#'
#' The statistic is defined only for fully categorical indicators observed
#' without missingness. Even then it should be read with care: the table has
#' \eqn{W} cells and is usually extremely sparse, so the chi-square reference
#' distribution is unreliable and the value is best used to compare models rather
#' than to test one in isolation.
#'
#' This is the longitudinal-facing name for [`absolute_fit()`], which computes
#' the same \eqn{G^2} for any categorical mixture model and reports the Pearson
#' \eqn{X^2} and Cressie-Read statistics alongside it. The two are
#' interchangeable; this one returns a plain list for backward compatibility.
#'
#' @param object A model fitted by [`fit_lta()`] or [`fit_rmlca()`].
#' @return A list with `g2`, `df`, `p_value`, `n_cells` and `n_patterns`, or
#'   `NULL` (with a message) when the statistic does not apply.
#' @seealso [`absolute_fit()`], [`bivariate_residuals()`].
#' @export
lta_g2 <- function(object) {
  fit <- absolute_fit(object)
  if (is.null(fit)) return(NULL)
  fit[c("g2", "df", "p_value", "n_cells", "n_patterns")]
}

# Number of response categories for each column of the indicator matrix, or
# NULL if any indicator is not categorical. Derived from the same accessor the
# bivariate residuals use (R/fit_diagnostics.R), so a measurement model that can
# produce a two-way table can produce a full one and vice versa.
.longitudinal_col_levels <- function(mm, n_cols) {
  items <- .categorical_item_probs(mm)
  if (is.null(items) || length(items) != n_cols) return(NULL)
  vapply(items, function(it) length(it$categories), integer(1))
}

# Uniform accessor over the model classes that can have a contingency table.
# `conditional` marks a fit whose case-level probabilities depend on covariates,
# for which no single model-implied table exists.
.nested_fit_info <- function(object) {
  if (inherits(object, "lta_model"))
    return(list(ll = object$loglik, n_params = object$n_params,
                data = object$data, mm = object$mm,
                weights = object$weights_vec, ll_case = object$ll_case,
                conditional = !is.null(object$Z_delta) ||
                              !is.null(object$Z_tau),
                weight_type = object$weight_type %||% "sampling",
                strata = object$strata, cluster = object$cluster,
                has_survey_design = isTRUE(object$has_survey_design),
                fit = object,
                label = "LTA"))
  if (inherits(object, "mixture_model"))
    return(list(ll = object$metrics$ll, n_params = object$metrics$n_params,
                data = object$data, mm = object$mm,
                weights = object$sample_weights,
                ll_case = object$lower_bound,
                conditional = .supplies_class_probs(object$sm),
                weight_type = object$weight_type %||% "sampling",
                strata = object$strata, cluster = object$cluster,
                has_survey_design = isTRUE(object$has_survey_design),
                fit = object,
                label = if (inherits(object, "rmlca")) "RMLCA" else "Mixture"))
  # A transition or joint-classes model with residual associations
  # (R/lta_associations.R) keeps its cases and each one's log-likelihood.
  if (inherits(object, "lta_assoc"))
    return(list(ll = object$log_likelihood, n_params = object$n_params,
                data = object$data, col_levels = object$col_levels,
                weights = rep(1, nrow(object$data)),
                ll_case = object$ll_case, conditional = FALSE,
                weight_type = "frequency", has_survey_design = FALSE,
                fit = object,
                label = if (inherits(object, "joint_assoc")) "Joint" else "LTA"))
  if (inherits(object, "linked_model"))
    return(list(ll = object$loglik, n_params = object$n_parameters,
                weights = object$weights %||% rep(1, object$n_cases),
                conditional = FALSE,
                weight_type = object$weight_type %||% "frequency",
                strata = object$strata, cluster = object$cluster,
                has_survey_design = isTRUE(object$has_survey_design),
                fit = object, label = "Linked"))
  stop("Unsupported model object.", call. = FALSE)
}

# Two mixture regressions are nested only when they modelled the same values:
# the same outcomes, observed on the same rows. A person count alone does not
# say so, since a row or a single outcome value can differ between two fits
# of the same people (a predictor missing from one model's formulas only).
.check_mixreg_pair <- function(restricted, full) {
  mr <- c(inherits(restricted, "mixture_regression"), inherits(full, "mixture_regression"))
  if (!any(mr)) return(invisible(NULL))
  if (!all(mr))
    stop(paste("One model is a mixture regression and the other is not; their",
               "log-likelihoods are of different data."), call. = FALSE)
  cells <- function(f) vapply(f$mm$spec$out, function(s) sum(s$obs), numeric(1))
  a <- cells(restricted); b <- cells(full)
  if (!identical(sort(names(a)), sort(names(b))) ||
      !identical(restricted$regression$n_rows, full$regression$n_rows) ||
      !identical(unname(a[sort(names(a))]), unname(b[sort(names(b))])))
    stop(paste("The two mixture regressions were not fitted to the same outcome",
               "values (different outcomes, rows or missing values), so their",
               "log-likelihoods do not nest. Fit both on the same rows."), call. = FALSE)
  invisible(NULL)
}

# Two link_models() fits are nested only when their step 3s modelled the same
# data: the same assigned classes, the same error tables and the same weights
# and design. A link beside any other kind of fit is a step-3 likelihood of
# the assignments against a likelihood of the items, so it is refused.
.check_linked_pair <- function(restricted, full) {
  lk <- c(inherits(restricted, "linked_model"), inherits(full, "linked_model"))
  if (!any(lk)) return(invisible(NULL))
  if (!all(lk))
    stop(paste(
      "One model is a link_models() fit and the other is not. A link's",
      "log-likelihood is that of the assigned classes in step 3, so it is on",
      "a different scale from any other fit's. Compare two links built from",
      "the same models."), call. = FALSE)
  same <- identical(restricted$modal, full$modal) &&
    identical(restricted$correction, full$correction) &&
    isTRUE(all.equal(restricted$classification_error, full$classification_error)) &&
    isTRUE(all.equal(restricted$weights, full$weights)) &&
    identical(restricted$strata, full$strata) &&
    identical(restricted$cluster, full$cluster)
  if (!same)
    stop(paste(
      "The two links were built on different step-1 results, corrections,",
      "weights or designs, so their step-3 log-likelihoods are of different",
      "data. Link the same models both times, changing only `association` or",
      "the covariates."), call. = FALSE)
  invisible(NULL)
}

# The scaling factor c = tr(A^-1 B) / p of a link's step 3 (see
# .scaling_pieces(), R/vlmr.R): A the information of the step-3
# log-likelihood, B the meat of its case scores, survey-aggregated under a
# design. The error tables are held at their step-2 values, as the step-3
# likelihood holds them.
.link_scaling_pieces <- function(info) {
  f <- info$fit
  if (is.null(f$hessian) || is.null(f$scores)) return(NULL)
  w <- f$weights %||% rep(1, f$n_cases)
  s <- .meat_weights(w, f$weight_type %||% "frequency") *
    f$scores$G[f$scores$grp, , drop = FALSE]
  B <- if (isTRUE(info$has_survey_design))
    compute_survey_B(s, info$strata, info$cluster)
  else
    crossprod(s)
  p <- length(f$coefficients)
  list(c = sum(diag(.psd_pinv(-f$hessian) %*% B)) / p, p = p)
}

# A `mixture_model` fit whose class-membership regression makes `metrics$ll`
# a step-3 (BCH/ML-corrected) pseudo-likelihood of the *regression*, not the
# joint model's own log-likelihood: `fit_mixture()` already warns about this
# at fit time (its "Using 3-step estimation" message), but until now
# `lr_test()` differenced it anyway. Measured: a weighted `"prevalence"` vs
# `"both"` pair at the default (3-step) settings returned a statistic of
# -26.29 on df = 12, negative because the two models' *step-3* likelihoods
# do not nest the way the underlying mixtures do. A 1-step fit with the same
# `sm` -- every call in `multiple_group_lca.Rmd` -- is unaffected: there `ll` is the
# joint EM's own log-likelihood, exactly what the test needs, which is also
# what `.joint_pack()` (R/step3_variance.R) requires before it will touch the
# structural block at all.
.is_step3_conditional <- function(fit) {
  inherits(fit, "mixture_model") && isTRUE(fit$n_steps == 3) &&
    .supplies_class_probs(fit$sm)
}

# fit_lta(n_steps = 3) returns the step-3 fit, whose `loglik` is the likelihood
# of the assigned statuses under fixed classification errors, not of the items.
# It is on a different scale from a one- or two-step fit's, so the pair is
# refused. Two three-step fits are comparable only when step 3 saw the same
# data: the same assigned statuses and the same fixed error matrices.
.is_threestep_lta <- function(fit) {
  inherits(fit, "lta_model") && isTRUE(fit$n_steps == 3L)
}

# A two-step fit (`n_steps = 2`) holds the measurement model at a step-1
# estimate and maximises the joint log-likelihood over the structural block
# alone, so its `loglik` is a genuine joint log-likelihood -- but only at that
# fixed measurement block. Two fits nest, then, only when they share it: two
# two-step fits on the same step 1, or a two-step fit beside the step-1 fit
# it was built on (the structural coefficients at zero give back step 1's
# class weights). A one-step joint fit, or a two-step on another step 1, sits
# at a different measurement block, and the difference tests nothing.
.check_twostep_pair <- function(restricted, full) {
  two <- function(fit) isTRUE(fit$n_steps == 2L)
  if (!two(restricted) && !two(full)) return(invisible(NULL))
  same <- isTRUE(all.equal(restricted$mm$parameters, full$mm$parameters,
                           tolerance = 1e-8))
  if (!same)
    stop(paste(
      "At least one model is a two-step fit (`n_steps = 2`), which holds the",
      "measurement model fixed at its step-1 estimate, and the two models do",
      "not share that measurement model. Its log-likelihood is a maximum only",
      "at that fixed block, so the two fits do not nest and the difference is",
      "not a test of anything. Build both from the same step-1 fit -- that",
      "fit itself can serve as `restricted` -- or refit both with",
      "`n_steps = 1`."), call. = FALSE)
  invisible(NULL)
}

.check_threestep_pair <- function(restricted, full) {
  s3 <- c(.is_threestep_lta(restricted), .is_threestep_lta(full))
  if (!any(s3)) return(invisible(NULL))
  if (!all(s3))
    stop(paste(
      "One model is a three-step fit (`n_steps = 3`) and the other is not.",
      "A three-step fit's log-likelihood is that of the assigned statuses in",
      "step 3, not of the items, so it is on a different scale from a one- or",
      "two-step fit's and the difference is not a test of anything. Refit",
      "both with the same `n_steps`."), call. = FALSE)
  a <- restricted$threestep
  b <- full$threestep
  same <- identical(a$assignment, b$assignment) &&
    identical(a$correction, b$correction) &&
    identical(a$modal, b$modal) &&
    isTRUE(all.equal(a$classification_error, b$classification_error))
  if (!same)
    stop(paste(
      "The two three-step fits were built on different step-1 results (their",
      "assigned statuses or classification-error matrices differ), so their",
      "step-3 log-likelihoods are of different data. Fit both from the same",
      "step 1: the same measurement specification, `assignment`,",
      "`correction` and `random_state`."), call. = FALSE)
  invisible(NULL)
}

# ------------------------------------------------------------------------------
# Choosing the number of classes / statuses
# ------------------------------------------------------------------------------

#' Compare Longitudinal Mixture Models Across a Range of Class Counts
#'
#' @description
#' How many classes (or statuses) do repeated measures hold?
#' `compare_longitudinal()` fits the same longitudinal model once for each
#' count in `k_range` and prints one table of fit indices, one row per count.
#' It is [`compare_mixtures()`] for latent transition analysis (`"lta"`),
#' repeated-measures latent class analysis (`"rmlca"`) and the growth models
#' (`"gmm"`, `"lcga"`). Lower AIC, BIC and SABIC are better; entropy
#' summarises how cleanly cases are classified.
#'
#' @details
#' The table informs the decision; it does not make it. As Ram and Grimm
#' (2009, p. 571) put it, "there is not a deterministic set of rules to follow
#' when selecting the best model. Rather, model selection is an art --
#' informed by theory, past findings, past experience, and a variety of
#' statistical fit indices."
#'
#' The columns mean what they mean in [`compare_mixtures()`], whose help page
#' explains each. `Unreplicated` marks a K whose reported maximum was found by
#' exactly one random start: refit those with more starts (`n_init = 100` is
#' the usual next step) before reporting. `NoGain` marks a fit no better than
#' the one with a status (class) fewer, a copied or empty one; see
#' [`duplicate_classes`]. `Collapsed` (printed `^`) marks a fit with a
#' collapsed class variance, whose BIC is not comparable. Neither kind of row
#' is named the best K.
#'
#' @section Choosing the number of statuses in an LTA:
#' Selecting the number of latent statuses for an LTA should use the data from
#' every occasion at once rather than a separate cross-sectional analysis per
#' occasion: pooling the repeated measures gives the model more information,
#' so a solution can be supported longitudinally that no single occasion
#' would support on its own (Collins & Lanza, 2010, sec. 7.3.3).
#'
#' To compare models whose occasions have different numbers of statuses, give
#' `k_range` as a list with one number per occasion in each element, such as
#' `list(c(5, 5, 5), c(5, 4, 5))` (see [`fit_lta()`]'s `n_statuses`). The rows
#' are then labelled `"5-5-5"`, `"5-4-5"`, kept in the order given, and
#' `best_k` is the label of the lowest BIC. When any element has different
#' numbers at different occasions, every row is fitted with
#' `measurement_invariance = "none"` unless you pass it, so the rows differ in
#' the counts alone. The VLMR and BLRT columns are not computed for such a
#' list.
#'
#' @section The one-class growth model:
#' For the growth models the comparison should include the one-class
#' solution, which is the ordinary latent growth curve model: it is the
#' benchmark the class solutions have to beat, and reporting it is asked for
#' by name in the GRoLTS reporting checklist (van de Schoot et al., 2017,
#' item 11). It is therefore in the default `k_range` for `"gmm"` and
#' `"lcga"` and not for the other two, where a one-status LTA is not a model
#' anyone reports.
#'
#' @section Tests of K - 1 against K:
#' An ordinary likelihood-ratio test of K against K - 1 classes does not have
#' its usual chi-squared reference distribution, so the table never prints
#' one. Two tests built to get round this can be added, each off by default:
#'
#' * `vlmr` adds the Vuong-Lo-Mendell-Rubin test, for `"rmlca"`, `"gmm"` and
#'   `"lcga"`. See [`compare_mixtures()`] for what its two forms are and why
#'   it is off by default. It is not available for `model = "lta"`, whose
#'   latent variable is a status per occasion rather than one class per case;
#'   those rows come back `NA` with a message.
#' * `blrt = TRUE` adds the bootstrap likelihood-ratio test (`BLRT_p`), for
#'   the growth models; the LTA and RMLCA rows come back `NA`. It is computed
#'   by [`blrt()`] on the sweep's own two fits, so the observed statistic is
#'   twice the gap in the `LL` column. It is the costliest thing the package
#'   does: it refits both models on `blrt_reps` simulated data sets for every
#'   pair. The cost is announced before the first draw and the time left is
#'   shown as pairs finish; an interrupt keeps the pairs already done. A
#'   p-value that no draw reached is printed as `< 1/B` (`< 0.010` at 100
#'   draws), since a bootstrap cannot measure anything smaller. Pairs the
#'   bootstrap does not cover come back `NA`, with one warning naming them,
#'   before any draw. A finished sweep gets the column later with `blrt(x)`.
#'   The pair ending at K is drawn from seed `blrt_control$random_state + K`,
#'   so one row can be reproduced alone with `set.seed(random_state + K)` and
#'   `blrt(fits = )`. `n_cores`, passed in `...`, spreads the draws as it
#'   spreads the starts.
#'
#' @section Reading the Entropy column:
#' Relative entropy describes how cleanly a solution separates its classes.
#' The usual anchors are 0.40, 0.60 and 0.80 for low, medium and high
#' separation (Clark & Muthen, 2009, as reported by Lee et al., 2023, p.
#' 653), and Ram and Grimm (p. 571) suggest preferring the higher-entropy
#' model when choosing among models with similar BIC. Those anchors are on
#' the same normalisation this package uses. Entropy is not evidence for how
#' many classes there are, though, and there is no threshold it has to clear
#' -- "there are no set cut-off criteria for deciding whether the entropy is
#' reasonably high" (Jung & Wickrama, 2008, p. 312) -- so the package applies
#' none.
#'
#' @section The same model at every K:
#' Whatever is passed through `...` is passed to every K. That is the point:
#' the criteria in the table are only comparable across models that differ in
#' nothing else. Ram and Grimm (2009, p. 571) state the same rule for the
#' tests: they "compare models that differ only in the number of classes ...
#' but are not appropriate for comparing models that allow for different
#' types of between-class differences". With `n_steps = 3` every row reads
#' the step-1 measurement model's criteria, since step 3's log-likelihood is
#' of the assigned statuses.
#'
#' @section Warnings:
#' The per-model warning about a collapsed variance is not repeated for each
#' K; the `Collapsed` column carries it. Any other warning a fit raises is
#' given after the table, starting with the model it came from ("3-class
#' model: ..."), and a message several models raised is given once, naming
#' them all.
#'
#' @param indicators The repeated indicators, in any format accepted by
#'   [`fit_rmlca()`]; for `model = "gmm"` or `"lcga"`, the single repeated
#'   outcome, in any format accepted by [`fit_gmm()`].
#' @param k_range Integer vector of class or status counts to fit. Defaults to
#'   `1:4` for the growth models and `2:4` for the others. For `model =
#'   "lta"` it can also be a list of per-occasion counts; see "Choosing the
#'   number of statuses in an LTA".
#' @param model `"lta"` (default), `"rmlca"`, `"gmm"` or `"lcga"`.
#' @param times Number of occasions; required for wide input.
#' @param verbose Print progress.
#' @param vlmr Add the Vuong-Lo-Mendell-Rubin test of K - 1 against K to each
#'   row: `"none"` (the default), `"standard"`, `"robust"` or `"both"`. Not
#'   for `model = "lta"`. See "Tests of K - 1 against K".
#' @param alongside Optional fitted models to show beside the table without
#'   ranking them, such as a gaussian LCGA next to a sweep of Poisson ones;
#'   one fit or a named list. See [`compare_mixtures()`]: they print in a
#'   block of their own, take no part in the best-model choice, and the block
#'   says why when they assume a different within-class distribution.
#' @param blrt `TRUE` adds the bootstrap likelihood-ratio test of K - 1
#'   against K on each row, for the growth models. Default `FALSE`, because
#'   it is slow; see "Tests of K - 1 against K".
#' @param blrt_reps Number of bootstrap draws per pair (see [`blrt()`]'s
#'   `n_reps`). Default `100`.
#' @param blrt_control A list of further bootstrap settings: `n_init_boot`
#'   (default `10`), `random_state` (default `1`) and `sequential` (default
#'   `TRUE`), as in [`blrt()`].
#' @param ... Further arguments for the fitting function, the same at every
#'   K: `measurement`, `time_invariance` or `tau_homogeneous` for the
#'   categorical models, `degree`, `time_scores`, `random_effects`, `psi` or
#'   `residual` for the growth models, and `n_init` for any of them.
#'
#' @return An object of class `mixture_comparison`, a list with `fit_table`
#'   (columns `Classes`, `LL`, `Params`, `AIC`, `BIC`, `CAIC`, `AWE`, `AIC3`,
#'   `ICL`, `SABIC`, `Entropy`, `Unreplicated`, `NoGain`, `Collapsed`, `BF`
#'   and `cmP`, defined as in [`compare_mixtures()`]; for an LTA whose
#'   indicators are all continuous, also `Separation`, the smallest distance
#'   between two statuses' means at any occasion, as
#'   [`classification_diagnostics()`] reports it by occasion), the fitted
#'   `models` (named `"K2"`, `"K3"`, ...) and `best_k`, the class count with
#'   the lowest BIC among the rows that are neither `Collapsed` nor `NoGain`.
#'   It indexes exactly as a plain list; [print.mixture_comparison()] shows
#'   the table (a short view by default, `columns = "all"` for every column),
#'   and [`plot()`][plot.mixture_comparison] draws the criteria against K.
#'   Under `verbose` the table is printed when the fits finish and the object
#'   is returned invisibly.
#'
#' @examples
#' # Five reading skills (mastered or not) at four occasions: two or three
#' # statuses? The first 300 children keep the example quick; a real analysis
#' # would use every case and more starts.
#' items <- ecls_reading[1:300, -1]   # column 1 is `poverty`, not an item
#' cmp <- compare_longitudinal(items, k_range = 2:3, times = 4,
#'                             measurement = "binary", n_init = 3,
#'                             verbose = FALSE)
#' cmp            # one row per number of statuses; lower BIC is better
#' cmp$best_k
#'
#' @references
#' van de Schoot, R., Sijbrandij, M., Winter, S. D., Depaoli, S., & Vermunt,
#' J. K. (2017). The GRoLTS-checklist: Guidelines for reporting on latent
#' trajectory studies. \emph{Structural Equation Modeling}, \emph{24}(3),
#' 451-467.
#'
#' Collins, L. M., & Lanza, S. T. (2010). \emph{Latent class and latent
#' transition analysis: With applications in the social, behavioral, and
#' health sciences}. Wiley. \doi{10.1002/9780470567333}
#'
#' Jung, T., & Wickrama, K. A. S. (2008). An introduction to latent class growth
#' analysis and growth mixture modeling. \emph{Social and Personality Psychology
#' Compass}, \emph{2}(1), 302-317. \doi{10.1111/j.1751-9004.2007.00054.x}
#'
#' Lee, T. K., Wickrama, K. A. S., & O'Neal, C. W. (2023). An introduction to
#' growth mixture models (GMM). In \emph{International Encyclopedia of
#' Education} (4th ed., Vol. 14, pp. 646-655). Elsevier.
#' \doi{10.1016/B978-0-12-818630-5.10076-4}
#'
#' Ram, N., & Grimm, K. J. (2009). Growth mixture modeling: A method for
#' identifying differences in longitudinal change among unobserved groups.
#' \emph{International Journal of Behavioral Development}, \emph{33}(6),
#' 565-576. \doi{10.1177/0165025409343765}
#' @export
compare_longitudinal <- function(indicators, k_range = NULL,
                                 model = c("lta", "rmlca", "gmm", "lcga"),
                                 times = NULL, verbose = TRUE,
                                 vlmr = c("none", "standard", "robust",
                                          "both"),
                                 alongside = NULL, blrt = FALSE,
                                 blrt_reps = 100, blrt_control = list(),
                                 ...) {
  model <- match.arg(model)
  vlmr  <- match.arg(vlmr)
  alongside <- .alongside_rows(alongside)
  blrt_control <- .sweep_n_init_boot(list(...)$n_init_boot, blrt, blrt_control)
  if (isTRUE(blrt)) .blrt_sweep_control(blrt_reps, blrt_control)
  growth <- model %in% c("gmm", "lcga")
  # fit_gmm() and fit_lcga() assume no outcome distribution, so the sweep
  # asks for it once rather than failing at every K.
  if (growth && !"family" %in% names(match.call(expand.dots = FALSE)$...))
    stop(sprintf(paste0("`family` is required for model = \"%s\" (passed on to ",
                        "fit_%s()): %s."), model, model,
                 if (model == "gmm") "\"gaussian\" or \"binomial\""
                 else "\"binomial\", \"gaussian\", \"poisson\", \"zip\" or \"negbin\""),
         call. = FALSE)
  # Likewise the items' type for the two status models.
  if (!growth && !"measurement" %in% names(match.call(expand.dots = FALSE)$...))
    .require_occasion_measurement(
      paste0("fit_", model), indicators,
      !"id" %in% names(match.call(expand.dots = FALSE)$...),
      if (model == "lta") c("binary", "categorical", "ordinal", "continuous",
                            "count")
      else c("binary", "categorical", "continuous"))
  if (is.null(k_range)) k_range <- if (growth) 1:4 else 2:4
  # A list gives one number of statuses per occasion in each element, so its
  # rows are labels ("5-4-5"), not points on a K axis: kept in the order
  # given, never compared as K - 1 against K.
  by_occasion <- is.list(k_range)
  free_items  <- FALSE
  if (by_occasion) {
    if (model != "lta")
      stop("A list in `k_range` (one number of statuses per occasion) is for ",
           "model = \"lta\" only.", call. = FALSE)
    k_range <- lapply(k_range, function(k) as.integer(k))
    if (any(vapply(k_range, function(k) !length(k) || anyNA(k) || any(k < 1L), NA)))
      stop("`k_range` must hold positive whole numbers.", call. = FALSE)
    labels <- vapply(k_range, paste, "", collapse = "-")
    if (anyDuplicated(labels))
      stop("`k_range` names the same model twice.", call. = FALSE)
    if (vlmr != "none" || isTRUE(blrt)) {
      message("VLMR and BLRT are not computed for a list of status counts: ",
              "they test K - 1 against K statuses, which a latent transition ",
              "model does not offer here.")
      vlmr <- "none"; blrt <- FALSE
    }
    # Rows of a table are comparable only when they differ in the counts
    # alone. Equal counts default to items held equal over time, different
    # counts cannot hold them, so without this the rows would differ in the
    # measurement model too.
    free_items <- any(vapply(k_range, function(k) length(unique(k)) > 1L, NA)) &&
      !"measurement_invariance" %in% names(match.call(expand.dots = FALSE)$...)
    if (free_items)
      message("Every row is fitted with measurement_invariance = \"none\": ",
              "occasions with different numbers of statuses cannot hold the ",
              "item parameters equal, and the rows must differ in the counts ",
              "alone. Pass measurement_invariance to choose otherwise.")
  } else if (any(k_range < 1L))
    stop("`k_range` must be positive.", call. = FALSE)

  if (verbose)
    message(sprintf("Comparing %s models across K = %s ...", toupper(model),
                    if (by_occasion) paste(labels, collapse = ", ")
                    else paste(range(k_range), collapse = " to ")))

  models <- list()
  rows   <- list()
  held   <- new.env(parent = emptyenv()); held$w <- list()
  on.exit(.sweep_reraise(held, if (model == "lta") "status" else "class"),
          add = TRUE)
  for (k in k_range) {
    lab <- if (by_occasion) paste(k, collapse = "-") else k
    if (verbose) message(sprintf("  Fitting %s-%s model...", lab,
                                 if (model == "lta") "status" else "class"))
    # Every fit here warns on its own about an unreplicated maximum, so a
    # four-K comparison would raise the same warning four times before the
    # table it belongs next to has even been printed. The column below carries
    # the same information, per K, in the place the user is reading. The
    # transition prior's warning is muffled for the same reason, and it is the
    # more insistent of the two: adding statuses divides the sample among more
    # origin rows, so a sweep raises it on every K above the one it starts at.
    # print() on the chosen model still shows it.
    # Every other warning is held back and raised after the loop with the
    # model it came from (.sweep_reraise()).
    fit <- .sweep_collect(withCallingHandlers(
      switch(model,
        lta   = if (by_occasion && free_items)
                  fit_lta(indicators, n_statuses = k, times = times,
                          measurement_invariance = "none", ...)
                else fit_lta(indicators, n_statuses = k, times = times, ...),
        rmlca = fit_rmlca(indicators, n_classes = k, times = times, ...),
        gmm   = fit_gmm(indicators, n_classes = k, times = times, ...),
        lcga  = fit_lcga(indicators, n_classes = k, times = times, ...)),
      mixtureEM_replication = function(w) invokeRestart("muffleWarning"),
      mixtureEM_smoothing   = function(w) invokeRestart("muffleWarning"),
      # Raised once by the sweep below, for the fit and for the likelihood
      # rule together, rather than here and again there.
      mixtureEM_duplicate_class = function(w) invokeRestart("muffleWarning")),
      lab, held)

    # Under `n_steps = 3` each row reads step 1, the measurement model: that is
    # the model choosing K is about, and step 3's likelihood is of the assigned
    # statuses, a different scale from one K to the next.
    m <- (if (.is_threestep_lta(fit)) fit$step1 else fit)$metrics
    models[[paste0("K", lab)]] <- fit
    # A one-class model has no classification to be entropic about, so the cell
    # is NA rather than a 1 that would read as perfect separation.
    rows[[length(rows) + 1L]] <- data.frame(
      Classes = lab, LL = m$ll, Params = m$n_params,
      AIC = m$aic, BIC = m$bic,
      CAIC = m$caic, AWE = m$awe, AIC3 = m$aic3, ICL = m$icl,
      SABIC = m$sabic,
      Entropy = if (identical(as.integer(k), 1L)) NA_real_
                else m$entropy %||% NA_real_,
      Unreplicated = .is_unreplicated(m),
      Separation = if (model == "lta")
        attr(.lta_separation(fit), "min") %||% NA_real_ else NA_real_)
  }

  tab <- do.call(rbind, rows)
  # As in compare_mixtures(): a column that is NA in every row is left out.
  if (all(is.na(tab$Separation))) tab$Separation <- NULL
  if (!by_occasion) tab <- tab[order(tab$Classes), , drop = FALSE]
  rownames(tab) <- NULL
  tab <- .bf_cmp(tab)
  tab <- .sweep_flag_duplicates(tab, models, held)
  tab <- .sweep_flag_collapsed(tab, models)
  # `lta` is the one model here that does not ride the mixture engine, so
  # .vlmr_pair() declines it by class rather than by a special case.
  if (vlmr != "none")
    tab <- .vlmr_augment(tab, models, vlmr,
                         if (model == "lta") "statuses" else "classes")
  best <- tab$Classes[.sweep_best_row(tab)]
  # Same class as compare_mixtures() returns, so one plot method serves both.
  out <- list(fit_table = tab, models = models, best_k = best)
  if (vlmr != "none") {
    out$vlmr <- attr(tab, "vlmr_detail")
    attr(out$fit_table, "vlmr_detail") <- NULL
  }
  if (!is.null(alongside)) {
    out$alongside <- alongside
    attr(out, "family") <- .emission_family(models[[1L]])
  }
  out$call <- match.call()
  class(out) <- "mixture_comparison"
  attr(out, "unit") <- if (model == "lta") "statuses" else "classes"
  # The growth models' replicates are specified by the fits themselves
  # (blrt(from_fit = )); the others are refused pair by pair.
  attr(out, "blrt_spec") <- list(indicators = indicators, measurement = NULL,
                                 dots = list(...))
  if (isTRUE(blrt))
    out <- .sweep_blrt(out, attr(out, "blrt_spec"), blrt_reps, blrt_control,
                       list(...)$n_cores %||% .default_n_cores(),
                       verbose = verbose)
  # The table and its footnotes come from print.mixture_comparison(), as for
  # compare_mixtures(). Printed here under `verbose`, and then returned
  # invisibly so it is not printed twice; returned visibly otherwise.
  if (verbose) {
    print(out)
    return(invisible(out))
  }
  out
}

# ------------------------------------------------------------------------------
# Nested-model tests
# ------------------------------------------------------------------------------

#' Likelihood-Ratio Test for Two Nested Models
#'
#' @description
#' Does freeing some parameters buy a significantly better fit? `lr_test()`
#' compares a restricted model with a fuller one that contains it, by the
#' likelihood-ratio difference test,
#' \eqn{-2(\ell_0 - \ell_1)}{-2 (LL_restricted - LL_full)} on
#' \eqn{P_1 - P_0}{P_full - P_restricted} degrees of freedom. It accepts any
#' pair of fits from [`fit_mixture()`], [`fit_rmlca()`] or [`fit_lta()`] (and
#' from [`fit_joint_classes()`] and [`link_models()`]).
#'
#' It is not a test of the number of classes: two models with different
#' numbers of classes are not nested in the way this test needs. Use
#' [`blrt()`] for that.
#'
#' @details
#' The models must be nested and fitted to the same data. That is not checked
#' beyond the parameter counts and sample size, so it remains the analyst's
#' responsibility.
#'
#' @section Questions it answers:
#' \itemize{
#'   \item **Measurement invariance across groups** (Collins & Lanza, 2010, sec.
#'     5.8): fit [`fit_mixture()`] with `group_effects = "prevalence"` and with
#'     `"both"`, and compare. This is a cross-sectional test.
#'   \item **Equal prevalences across groups** (sec. 5.11): compare
#'     `group_effects = "none"` against `"prevalence"`.
#'   \item **Measurement invariance across time** (sec. 7.11): fit [`fit_lta()`]
#'     with `measurement_invariance = "full"` and `"none"` and compare.
#'   \item **The same question before any transitions are modelled**: the
#'     configural against the invariant measurement model, with the occasions
#'     unlinked, which is how a three-step analysis settles invariance before
#'     step 3 (Nylund-Gibson, Arch & Carter, 2026). A three-step fit's `$step1`
#'     is exactly that model, so fit [`fit_lta()`] with `n_steps = 3` and
#'     `measurement_invariance = "full"` and `"none"`, and test
#'     `lr_test(fit_full$step1, fit_none$step1)`. With `"none"` the step-1
#'     model is one free latent class model per occasion; with `"full"` the
#'     item probabilities are shared, so the degrees of freedom are the item
#'     parameters freed at every occasion after the first.
#'   \item **A time-homogeneous transition matrix** (sec. 7.14): fit
#'     [`fit_lta()`] with `transition_invariance = "full"` and `"none"`.
#'   \item **Whether two latent class variables are associated** (Hagenaars,
#'     1993): fit [`fit_joint_classes()`] with `association = "none"` and
#'     `"free"`. Whether a covariate moderates that association: the same
#'     model with the covariate acting on `y` in common and by `x` class
#'     (`y_effects`).
#'   \item **Whether two separately fitted classifications are related**:
#'     link the same models with [`link_models()`] twice, with
#'     `association = "none"` and `"free"`, and test the pair. Two links are
#'     tested only when they were built from the same models with the same
#'     weights and design; a link is never tested beside another kind of fit.
#' }
#'
#' @section Stepwise fits:
#' A three-step fit (`fit_lta(n_steps = 3)`) reports the log-likelihood of its
#' third step, which models the assigned statuses rather than the items, so it
#' is refused beside a one- or two-step fit. Two three-step fits are tested
#' only when their third steps saw the same data: the same assigned statuses
#' and the same classification-error matrices.
#'
#' A two-step fit (`n_steps = 2`, or [`add_covariates()`] with `n_steps = 2`)
#' holds the measurement model at its step-1 estimate, and its log-likelihood
#' is the joint one at that fixed block. Two such fits are tested when they
#' share the measurement model: two structural models built on the same step-1
#' fit, or a class-predictor model beside that step-1 fit itself, which is the
#' model with every predictor's coefficient at zero. A pair that does not
#' share the measurement model is refused.
#'
#' @section When the fuller model fits worse:
#' Because `full` strictly nests `restricted`, its log-likelihood can never be
#' genuinely lower. If it comes out that way here, the `full` model's
#' random-start search landed on a worse local optimum than the `restricted`
#' model's did, not a real result. A warning is issued in that case; refitting
#' `full` with a larger `n_init` is the usual fix. The other cause is a
#' `restricted` fit on a degenerate solution (a class variance near zero) that
#' outscores the full model without describing the data better: compare the
#' fitted variances of the two models.
#'
#' A fit whose class variance has collapsed (it carries the degeneracy warning
#' of [fit_mixture()], or a growth model's boundary flag) is also warned
#' about: its log-likelihood is a spike in the likelihood rather than fit to
#' the data, so the test means nothing in either direction. Refit it with one
#' of the remedies that warning names, and apply the same remedy to both
#' models, since a test between fits estimated under different constraints is
#' not a test of anything.
#'
#' @section Survey weights and the scaled test:
#' Under sampling weights or a complex survey design the log-likelihoods are
#' pseudo-log-likelihoods, and their difference is not chi-squared on its
#' own. The test then divides it by the Satorra-Bentler/Asparouhov scaling
#' factor for the difference of the two models, which `scaled = "auto"` does
#' whenever either fit needs it. `scaled = "yes"` applies the same correction
#' to an unweighted pair, which gives the robust difference test that goes
#' with sandwich standard errors. A negative scaled statistic means the
#' correction has failed for that pair; report `statistic_raw` instead.
#'
#' @param restricted The more constrained model (fewer parameters).
#' @param full The less constrained model.
#' @param scaled Whether to apply the scaling correction for weights or
#'   survey designs: `"auto"` (the default) applies it exactly where it is
#'   required, under sampling weights or a complex survey design; `"yes"`
#'   applies it to an unweighted pair as well; `"no"` suppresses it even
#'   under weights. See "Survey weights and the scaled test".
#' @return A list of class `"lr_test"`, printed as a short report:
#'   `statistic` (the likelihood-ratio statistic, scaled when `scaled` is
#'   `TRUE`), `df`, `p_value`, `ll_restricted` and `ll_full`,
#'   `params_restricted` and `params_full`, `scaled` (whether the correction
#'   was applied), `statistic_raw` (the unscaled statistic) and
#'   `scaling_factor` (the correction's divisor, `NA` when not applied).
#' @examples
#' # Do the chances of moving between reading statuses change over time?
#' # Fit the transitions free at each pair of occasions, and held equal.
#' items <- ecls_reading[1:300, -1]   # column 1 is `poverty`, not an item
#' free <- fit_lta(items, n_statuses = 2, times = 4, measurement = "binary",
#'                 n_init = 3, random_state = 1)
#' same <- fit_lta(items, n_statuses = 2, times = 4, measurement = "binary",
#'                 transition_invariance = "full", n_init = 3,
#'                 random_state = 1)
#' lr_test(same, free)   # a small p-value says the transitions change
#' @references
#' Collins, L. M., & Lanza, S. T. (2010). \emph{Latent Class and Latent
#' Transition Analysis: With Applications in the Social, Behavioral, and Health
#' Sciences}. Wiley.
#'
#' Hagenaars, J. A. (1993). \emph{Loglinear Models with Latent Variables}.
#' Sage.
#'
#' Nylund-Gibson, K., Arch, D. A. N., & Carter, D. (2026). Latent transition
#' analysis with auxiliary variables: A demonstration of the ML 3-step and BCH
#' in Mplus. \emph{The Quantitative Methods for Psychology}, \emph{22}(1).
#' \doi{10.20982/tqmp.22.1.p001}
#' @export
lr_test <- function(restricted, full, scaled = c("auto", "yes", "no")) {
  scaled <- match.arg(scaled)
  a <- .nested_fit_info(restricted)
  b <- .nested_fit_info(full)

  # Checked before the parameter counts: a step-3 fit carries no measurement
  # parameters, so a mixed pair in the right order would otherwise be refused
  # as "reversed", which names the wrong problem.
  .check_linked_pair(restricted, full)
  .check_mixreg_pair(restricted, full)
  .check_threestep_pair(restricted, full)
  .check_twostep_pair(restricted, full)

  if (a$n_params > b$n_params)
    stop("`restricted` has more parameters than `full`; the arguments look ",
         "reversed.", call. = FALSE)
  if (length(a$weights) != length(b$weights))
    stop("The two models were fitted to different numbers of cases.",
         call. = FALSE)
  .warn_duplicate_test(restricted, full)

  if (.is_step3_conditional(restricted) || .is_step3_conditional(full))
    stop(paste(
      "At least one model's log-likelihood is a step-3 (BCH/ML-corrected)",
      "pseudo-likelihood of the class-membership regression, not the joint",
      "model's own log-likelihood, so a plain likelihood-ratio difference is",
      "not a test of anything -- the two step-3 likelihoods do not nest the",
      "way the underlying mixtures do. Refit both with `n_steps = 1` to",
      "compare the joint models instead."), call. = FALSE)

  # A collapsed class variance in either fit invalidates the test in both
  # directions, so it is checked before the sign of the statistic is even looked
  # at. A degenerate fit's log-likelihood is not on the same scale as an
  # admissible one -- it is a spurious optimum sitting on a spike in the
  # likelihood -- so neither a large statistic nor a small one means anything.
  # See R/gaussian_boundary.R.
  # A growth model records the same finding in its own field, since its remedy
  # is structural rather than the variance prior; the consequence for a
  # likelihood-ratio test is identical.
  collapsed <- function(fit)
    !is.null(fit$degenerate) || length(fit$growth$boundary) > 0L
  degenerate <- c(if (collapsed(restricted)) "restricted",
                  if (collapsed(full))       "full")
  if (length(degenerate))
    warning(sprintf(
      paste0("The %s model carries a collapsed class variance, so this test ",
             "means nothing in either direction. Refit with a remedy the ",
             "fit's own warning names, apply it to both models, and test ",
             "again. See ?lr_test."),
      paste(degenerate, collapse = " and ")), call. = FALSE)

  if (b$ll < a$ll)
    warning("`full` has a lower log-likelihood than `restricted`, even ",
            "though it nests it, so the statistic below is negative and is ",
            "not a valid test. Usually `full`'s search missed the better ",
            "solution: refit it with a larger `n_init`. See ?lr_test for the ",
            "other cause.", call. = FALSE)

  stat_raw <- -2 * (a$ll - b$ll)
  df       <- b$n_params - a$n_params

  # Under sampling weights or a complex survey design the log-likelihoods
  # above are pseudo-likelihoods, and their difference is not asymptotically
  # chi-square on `df` -- it needs the Satorra-Bentler/Asparouhov scaling
  # correction (see R/vlmr.R). Computed where the packed step-one parameter
  # vector reaches: plain LCA/LPA, weighted and/or under a design, and now
  # also a `group`/covariate structural model whose class-membership
  # regression was fit jointly with the measurement model (`n_steps = 1`;
  # the `.is_step3_conditional()` check above already refused a 3-step
  # fit). Refused where it does not reach -- `group_prevalence_equal`'s
  # constrained parameterisation, or a measurement family with no
  # unconstrained packing -- since a wrong number silently returned is worse
  # than none.
  # Computed before `scaled` is overwritten with the outcome flag below: the
  # argument and the returned field share a name, and the argument is read
  # exactly here.
  want <- switch(scaled,
                 auto = .needs_scaling_correction(a) || .needs_scaling_correction(b),
                 yes  = TRUE,
                 no   = FALSE)
  scaled <- FALSE
  stat   <- stat_raw
  cd     <- NA_real_
  if (want) {
    pa <- .pieces_for(a)
    pb <- .pieces_for(b)
    if (is.null(pa) || is.null(pb) || pa$p == pb$p)
      stop(paste0(
        if (.needs_scaling_correction(a) || .needs_scaling_correction(b))
          paste0("At least one of the two models was fit under sampling ",
                 "weights or a complex survey design, so the log-likelihoods ",
                 "above are pseudo-likelihoods and a plain -2 x diff is not ",
                 "chi-square on `df`. ")
        else
          "A scaling correction was requested with `scaled = \"yes\"`. ",
        "The ",
        "Satorra-Bentler/Asparouhov scaling correction this needs could not ",
        "be computed for this pair -- ",
        if (is.null(pa) || is.null(pb))
          paste("one of the two carries a structural model this correction",
                "does not cover (group_prevalence_equal's constrained",
                "parameterisation), a measurement family with no",
                "unconstrained packing, or -- for a latent transition model --",
                "covariates on the initial status or the transitions, or a",
                "measurement family whose parameters are not all on an",
                "unconstrained scale.")
        else
          paste("the two models pack to the same number of step-one",
                "parameters, so the correction is undefined."),
        " wald_omnibus_test() / analytical_wald_test() are valid under the ",
        "design, since both already run off a robust sandwich, and do not ",
        "need this correction."), call. = FALSE)
    cd     <- (pa$p * pa$c - pb$p * pb$c) / (pa$p - pb$p)
    stat   <- stat_raw / cd
    scaled <- TRUE
  }

  out <- list(
    statistic = stat, df = df,
    p_value = if (df > 0) stats::pchisq(stat, df, lower.tail = FALSE) else NA_real_,
    ll_restricted = a$ll, ll_full = b$ll,
    params_restricted = a$n_params, params_full = b$n_params,
    scaled = scaled, statistic_raw = stat_raw, scaling_factor = cd
  )
  class(out) <- "lr_test"
  out
}

#' Likelihood-Ratio Test for Two Nested Models (deprecated name)
#'
#' @description
#' Deprecated. The test was never specific to longitudinal models — it accepts
#' any pair of nested fits, and most uses of it in this package are
#' cross-sectional multiple-group invariance tests. Use [`lr_test()`].
#'
#' @param restricted The more constrained model (fewer parameters).
#' @param full The less constrained model.
#' @return A list of class `"lr_test"`.
#' @seealso [`lr_test()`]
#' @export
longitudinal_lrt <- function(restricted, full) {
  .Deprecated("lr_test")
  lr_test(restricted, full)
}

#' @export
print.lr_test <- function(x, ...) {
  cat("\nLikelihood-ratio test for nested models\n")
  cat("---------------------------------------------------------\n")
  cat(sprintf("  Restricted : LL = %12.4f   parameters = %d\n",
              x$ll_restricted, x$params_restricted))
  cat(sprintf("  Full       : LL = %12.4f   parameters = %d\n",
              x$ll_full, x$params_full))
  if (isTRUE(x$scaled))
    cat(sprintf(
      "  -2 x diff  : %.4f (raw %.4f, scaling factor %.4f)   df = %d   p = %s\n",
      x$statistic, x$statistic_raw, x$scaling_factor, x$df,
      format.pval(x$p_value, digits = 4, eps = 1e-16)))
  else
    cat(sprintf("  -2 x diff  : %.4f   df = %d   p = %s\n",
                x$statistic, x$df,
                format.pval(x$p_value, digits = 4, eps = 1e-16)))
  if (!is.na(x$p_value) && x$p_value < 0.05)
    cat("  The restriction is rejected: the full model fits significantly better.\n")
  else if (!is.na(x$p_value))
    cat("  The restriction is not rejected; prefer the more parsimonious model.\n")
  cat("\n")
  invisible(x)
}

# ------------------------------------------------------------------------------
# Display
# ------------------------------------------------------------------------------

#' @export
print.lta_model <- function(x, ...) {
  lg <- x$longitudinal
  K  <- x$n_statuses
  cat("\n")
  cat("=========================================================\n")
  cat("             LATENT TRANSITION ANALYSIS\n")
  cat("=========================================================\n")
  if (is.null(x$n_statuses_by_occasion))
    cat(sprintf("Latent statuses    : %d\n", K))
  else
    cat(sprintf("Latent statuses    : %s (by occasion)\n",
                paste(x$n_statuses_by_occasion, collapse = ", ")))
  if ((x$n_classes %||% 1L) > 1L)
    cat(sprintf("Latent classes     : %d%s\n", x$n_classes,
                if (isTRUE(x$mover_stayer))
                  ", the last restricted to no change (mover-stayer)" else ""))
  cat(sprintf("Items x Occasions  : %d x %d\n", lg$n_items, lg$n_times))
  cat(sprintf("Item parameters    : %s, %s\n",
              if (is.list(lg$measurement)) "mixed" else lg$measurement,
              switch(lg$time_invariance,
                     full    = "held equal across occasions",
                     none    = "estimated separately at each occasion",
                     partial = if (length(.lta_tie_labels(lg$constraints)))
                       sprintf("%d status-item cells tied by `constraints`",
                               length(.lta_tie_labels(lg$constraints)))
                     else if (length(lg$invariant_statuses))
                       .lta_status_tie_text(lg)
                     else sprintf("%d of %d held equal across occasions",
                                  length(lg$invariant_items), lg$n_items))))
  if (!is.null(x$mm$fixed_cells))
    cat(sprintf("Fixed values       : %s\n", .lta_fixed_line(x$mm$fixed_cells)))
  if (!is.null(x$occasion_covariances))
    cat(sprintf("Within-status      : %s\n", .lta_cov_line(x$occasion_covariances)))
  cat(sprintf("Transitions        : %s\n",
              if (isTRUE(x$tau_homogeneous))
                "one table, shared by every pair of occasions"
              else sprintf("%d tables, one per pair of occasions",
                           lg$n_times - 1L)))
  if (!is.null(x$group_info))
    cat(sprintf("Grouping variable  : %d groups (%s), affecting %s\n",
                length(x$group_info$levels),
                paste(x$group_info$levels, collapse = ", "),
                switch(x$group_effects,
                       both = "prevalences and transitions",
                       initial = "prevalences only",
                       transitions = "transitions only",
                       none = "nothing (fully constrained)")))
  if (!is.null(x$Z_delta) || !is.null(x$Z_tau))
    cat(sprintf("Covariates         : %s initial status, %s transitions\n",
                if (is.null(x$Z_delta)) "no" else
                  as.character(ncol(x$Z_delta) - 1L),
                if (is.null(x$Z_tau)) "no" else
                  as.character(ncol(x$Z_tau) - 1L)))
  cat(sprintf("Converged          : %s (in %d iterations)\n",
              x$converged, x$n_iter))
  # Deleted cases print ahead of the attrition line, which describes only the
  # analysed cases, so the reported n can be reconciled with the input data.
  # How many cases each step used (R/case_counts.R; ?missing_data). A
  # three-step fit's step-1 sample is its measurement model's.
  .print_case_counts(x, s1 = if (.is_threestep_lta(x) && !is.null(x$step1))
                               x$step1 else x)
  if (any(lg$wave_missing))
    cat(sprintf("Wave attrition     : %d case-occasions carried by FIML\n",
                sum(lg$wave_missing)))
  if (isTRUE(x$has_survey_design))
    cat("Survey design      : design-based (linearization) standard errors\n")
  if (identical(x$weight_type, "frequency"))
    cat(sprintf("Case weights       : frequency counts (%s cases in %d rows)\n",
                format(x$n_eff), length(x$weights_vec)))
  cat("---------------------------------------------------------\n")
  # A three-step fit's own metrics are step 3's, the likelihood of the assigned
  # statuses; setting its BIC beside a one-step fit's would compare two scales.
  # The block reads off step 1, the measurement model, and says so, as
  # print.mixture_model() does. Step 3's numbers stay in `x$metrics`.
  s1 <- if (.is_threestep_lta(x) && !is.null(x$step1)) x$step1 else x
  .print_fit_indices(
    s1$metrics,
    suffix = if (identical(s1, x)) "" else " (Step 1)",
    entropy_note = if (is.null(s1$metrics$class_entropy)) "" else " (status)")
  if (!is.null(s1$metrics$class_entropy))
    cat(sprintf("                   %.4f (class)\n", s1$metrics$class_entropy))
  # The quiet channel the mixture models have had all along: how many restarts
  # found this solution. It sits with the other indented metrics rather than in
  # the header block above, which is left-aligned.
  .print_replication_note(s1)
  # The boundary from the other side. The note below already names the cells the
  # data have driven to zero; this names the row the prior is holding off it,
  # and only when the prior is carrying enough of that row to matter.
  sm <- .lta_worst_smoothing_row(x$smoothing_influence)
  if (!is.null(sm) && sm$pull > .lta_smoothing_tol)
    cat(sprintf("  Max prior pull : %.2f on %s (%.1f cases expected)\n",
                sm$pull, sm$where, sm$n_expected))
  cat("---------------------------------------------------------\n")
  if ((x$n_classes %||% 1L) > 1L) {
    cat("Latent class sizes:\n")
    cw <- x$class_weights
    names(cw) <- .lta_class_labels(x)
    print(round(cw, 4))
    .lta_print_chain_distal(x)
    cat("\nLatent status prevalences by occasion (whole sample):\n")
  } else {
    cat("Latent status prevalences by occasion:\n")
  }
  print(round(.lta_mask_padding(x, .lta_bare_prevalences(x$prevalences)), 4),
        na.print = "")
  if (!is.null(x$boundary))
    cat(sprintf("\nNote: %d transition(s) estimated at the zero boundary; ",
                nrow(x$boundary)),
        "see $boundary.\n", sep = "")
  .print_ri_boundary_note(x)
  if ((x$n_classes %||% 1L) > 1L && is.null(x$se))
    cat("\nNote: standard errors are not available for a mixture over chains.\n",
        "      Every parameter here is a point estimate.\n", sep = "")
  cat("=========================================================\n")
  cat("Type summary(model) for transitions, measurement_summary(model) for items.\n")
  invisible(x)
}

#' Summarise a Fitted Latent Transition Model
#'
#' @description
#' Prints the structural part of a [`fit_lta()`] model: the class sizes when
#' there are several classes, the status prevalences at the first occasion,
#' the transition tables, any transition estimated at zero, and the entropy
#' at each occasion, with standard errors where they were computed. For what
#' the statuses mean use [`measurement_summary()`]; for covariate effects,
#' [`lta_covariate_summary()`].
#'
#' @param object An object returned by [`fit_lta()`].
#' @param digits Number of digits to print.
#' @param ... Ignored.
#' @return `object`, invisibly.
#' @examples
#' items <- ecls_reading[1:300, -1]   # five reading skills at four occasions
#' fit <- fit_lta(items, n_statuses = 3, times = 4, measurement = "binary",
#'                n_init = 3, random_state = 1)
#' summary(fit)
#' @export
summary.lta_model <- function(object, digits = 3, ...) {
  K  <- object$n_statuses
  C  <- object$n_classes %||% 1L
  st <- paste0("Status ", seq_len(K))

  cat("\n=========================================================\n")
  cat("     LATENT TRANSITION MODEL - STRUCTURAL PARAMETERS\n")
  cat("=========================================================\n")
  # The replication count print() shows, read off the same fit: step 1's
  # search on a three-step model.
  .print_replication_note(
    if (.is_threestep_lta(object) && !is.null(object$step1)) object$step1
    else object)
  # A stepwise fit's two samples, in print()'s form (R/case_counts.R).
  if (!is.null(object$step3_counts))
    .summary_case_counts(object,
      s1 = if (.is_threestep_lta(object) && !is.null(object$step1))
             object$step1 else object)
  cat("\n")

  if (C > 1L) {
    cat("LATENT CLASS SIZES (pi)\n")
    d <- data.frame(Class = .lta_class_labels(object),
                    Size = round(object$class_weights, digits))
    if (!is.null(object$se$prob_se$class))
      d$SE <- round(object$se$prob_se$class, digits)
    print(d, row.names = FALSE)
    cat("\n")
  }

  cat("INITIAL LATENT STATUS PREVALENCES (delta)\n")
  if (C > 1L) {
    d <- as.data.frame(round(object$delta, digits))
    rownames(d) <- .lta_class_labels(object)
    print(d)
    if (!is.null(object$se$prob_se)) {
      delta_se <- object$se$prob_se[sprintf("delta[class %d]", seq_len(C))]
      if (!any(vapply(delta_se, is.null, logical(1)))) {
        cat("\n  Standard errors\n")
        se_mat <- do.call(rbind, delta_se)
        dimnames(se_mat) <- list(.lta_class_labels(object), st)
        print(round(se_mat, digits))
      }
    }
  } else {
    d <- data.frame(Status = st, Prevalence = round(object$delta, digits))
    if (!is.null(object$se$prob_se$delta))
      d$SE <- round(object$se$prob_se$delta, digits)
    # The statuses of the first occasion (R/lta_unequal.R).
    print(d[seq_len(.lta_k_at(object)[1L]), , drop = FALSE], row.names = FALSE)
  }

  cat("\nTRANSITION PROBABILITIES (tau)\n")
  cat("Rows: status at the earlier occasion. Columns: status at the later one.\n")
  if (length(object$longitudinal$invariant_statuses))
    cat(sprintf(paste0("Staying in a status means the same thing over time\n",
                       "only for %s, %s.\n"),
                .lta_status_list(object$longitudinal$invariant_statuses),
                if (is.null(object$longitudinal$constraints))
                  "held equal across occasions"
                else "between the occasions it is held equal at"))
  if (isTRUE(object$tau_homogeneous))
    cat("A single matrix is shared by every pair of adjacent occasions.\n")

  show_tables <- function(tm, indent = "  ") {
    if (is.matrix(tm)) tm <- list(`all occasions` = tm)
    for (nm in names(tm)) {
      cat(sprintf("\n%s%s\n", indent, nm))
      print(round(tm[[nm]], digits))
    }
  }
  if (C > 1L) {
    labs <- .lta_class_labels(object)
    for (c in seq_len(C)) {
      cat(sprintf("\n%s\n", labs[c]))
      show_tables(transition_matrix(object, class = c), indent = "    ")
    }
  } else {
    show_tables(transition_matrix(object))
  }

  if (!is.null(object$se$prob_se)) {
    tau_se <- object$se$prob_se[grepl("^tau", names(object$se$prob_se))]
    if (length(tau_se)) {
      cat("\n  Standard errors of the transition probabilities\n")
      se_mat <- do.call(rbind, tau_se)
      dimnames(se_mat) <- list(names(tau_se), st)
      # A destination that does not exist at the later occasion is blank.
      if (!is.null(object$n_statuses_by_occasion)) {
        Ks <- object$n_statuses_by_occasion
        i  <- as.integer(sub("^tau\\(([0-9]+)\\).*", "\\1", names(tau_se)))
        for (r in seq_along(i)) if (!is.na(i[r]) && Ks[i[r] + 1L] < ncol(se_mat))
          se_mat[r, (Ks[i[r] + 1L] + 1L):ncol(se_mat)] <- NA
      }
      print(round(se_mat, digits), na.print = "")
      if (isTRUE(object$se$design_based))
        cat("  Design-based (linearization) standard errors.\n")
      if (isTRUE(object$se$robust))
        cat("  Robust (sandwich) standard errors.\n")
      if (isTRUE(object$se$conditional))
        cat("  Conditional on the measurement parameters.\n")
    }
  }

  if (!is.null(object$boundary)) {
    cat("\nBOUNDARY TRANSITIONS (estimated at zero)\n")
    b <- object$boundary
    for (i in seq_len(nrow(b)))
      cat(sprintf("  %soccasion %d: status %d -> status %d\n",
                  if (is.null(b$class)) "" else sprintf("class %d, ", b$class[i]),
                  b$occasion[i], b$from[i], b$to[i]))
    cat("  These cells still consume a degree of freedom in the parameter count.\n")
  }

  eo <- object$metrics$entropy_by_occasion
  if (!is.null(eo)) {
    cat("\nRELATIVE ENTROPY BY OCCASION\n")
    labs <- object$longitudinal$time_labels %||% paste0("T", seq_along(eo))
    print(data.frame(Occasion = labs, Entropy = round(eo, digits)),
          row.names = FALSE)
    cat("See ?fit_lta for how this differs from print(model)'s headline entropy.\n")
  }

  cat("\n=========================================================\n")
  invisible(object)
}

# "status 1" / "statuses 1, 2" for the status-tie lines of the printout.
.lta_status_list <- function(st, capital = FALSE) {
  w <- if (length(st) == 1L) "status" else "statuses"
  if (capital) w <- paste0(toupper(substr(w, 1, 1)), substring(w, 2))
  paste(w, paste(st, collapse = ", "))
}

# The header's item-parameter phrase for a tie by status.
.lta_status_tie_text <- function(lg) {
  what <- if (identical(lg$invariant_params, "means")) "means" else "items"
  items <- if (is.null(lg$status_groups)) lg$n_items else
    sum(!vapply(lg$status_groups, is.null, logical(1))) + length(lg$invariant_items)
  sprintf("%s %s equal over time%s", .lta_status_list(lg$invariant_statuses),
          what, if (items < lg$n_items) sprintf(" (%d of %d items)", items,
                                                lg$n_items) else "")
}

#' @export
measurement_summary.lta_model <- function(object, ...) {
  lg  <- object$longitudinal
  inv <- lg$time_invariance == "full"
  cat("\n=========================================================\n")
  cat("        MEASUREMENT MODEL PARAMETERS (by occasion)\n")
  cat("=========================================================\n")
  if (inv)
    cat("Held equal across occasions; one set shown.\n")
  if (length(lg$invariant_statuses))
    cat(sprintf("%s: the same values at every occasion%s.\n",
                .lta_status_list(lg$invariant_statuses, capital = TRUE),
                if (identical(lg$invariant_params, "means")) " (means)" else ""))
  occasions <- if (inv) 1L else seq_len(lg$n_times)
  for (t in occasions) {
    if (!inv) cat(sprintf("\n--- %s ---\n", lg$time_labels[t]))
    sub <- object$mm$models[[t]]
    # An occasion with fewer statuses shows its own (R/lta_unequal.R).
    k_t <- .lta_k_at(object)[t]
    sub <- .lta_trim_emission(sub, k_t, object$n_statuses)
    tmp <- list(mm = sub, n_components = k_t,
                missing_data = list(any_missing = FALSE),
                # A random intercept's boundary cells get their own note
                # below, once; the per-occasion one would give the plain
                # model's advice about the same cells on the probability scale.
                .ri_fit = !is.null(object$ri))
    # The indicators this occasion's parameters were fitted on, so the table can
    # show the observed marginal beside them. The slice has to be taken and
    # renamed rather than the whole wide matrix passed: the sub-models all carry
    # the *first* occasion's item names, so matching by name against the wide
    # data would report occasion 1's marginals under every occasion's heading.
    slice <- .lta_occasion_indicators(object, lg, sub, t, invariant = inv)
    if (!is.null(slice)) {
      tmp$data           <- slice$data
      tmp$sample_weights <- slice$weights
    }
    # Residual covariances (R/lta_covariances.R): the occasion's means,
    # variances, covariances and implied correlations, as fit_mixture()'s.
    if (!is.null(object$occasion_covariances))
      tmp$residual_covariances <- .lta_cov_report(sub, object$occasion_covariances,
                                                  "Status")
    class(tmp) <- "mixture_model"
    measurement_summary(tmp)
  }
  .print_ri_boundary_note(object)
  invisible(object)
}

# One occasion's columns of the wide indicator matrix, renamed to the names its
# sub-model's parameters carry. Under full time invariance the parameters were
# estimated from every occasion at once, so the marginal they should be read
# against is the one over all of them, and the occasions are stacked rather than
# sliced - one long column per item, with the case weights repeated to match.
#
# The wide layout is time-major and is normalised on input (see
# R/longitudinal_data.R), so occasion t owns columns (t-1)*J + 1 ... t*J. The
# guard on the total width is what makes that arithmetic safe to rely on here;
# anything unexpected returns NULL and the marginal is simply not shown.
.lta_occasion_indicators <- function(object, lg, sub, t, invariant = FALSE) {
  X <- object$data
  if (is.null(X)) return(NULL)
  X <- as.matrix(X)

  # A mixed block's items are its sub-models' items, in order.
  if (inherits(sub, "nested")) {
    nm <- unlist(lapply(sub$models, function(m)
      if (!is.null(m$max_val)) m$item_names
      else colnames(m$parameters$pis %||% m$parameters$means)), use.names = FALSE)
    J  <- sum(sub$columns_per_model)
    if (length(nm) != J) return(NULL)
    sub <- list(item_names = nm, max_val = 1L)
  } else if (inherits(sub, "structured_normal")) {
    # Residual covariances: the items are the design's rows.
    nm <- rownames(sub$design)
    J  <- nrow(sub$design)
  } else {
    pars <- sub$parameters$pis %||% sub$parameters$means
    if (is.null(pars)) return(NULL)
    nm <- colnames(pars)
    J  <- if (!is.null(sub$max_val)) ncol(pars) / sub$max_val else ncol(pars)
  }
  if (J != round(J) || is.null(nm)) return(NULL)

  n_times <- lg$n_times
  if (ncol(X) != n_times * J) return(NULL)

  w  <- object$sample_weights %||% rep(1, nrow(X))
  ts <- if (invariant) seq_len(n_times) else t

  parts <- lapply(ts, function(tt)
    X[, ((tt - 1L) * J + 1L):(tt * J), drop = FALSE])
  out <- do.call(rbind, parts)
  colnames(out) <- if (!is.null(sub$max_val)) sub$item_names else nm
  if (is.null(colnames(out))) return(NULL)

  list(data = out, weights = rep(w, times = length(ts)))
}

#' Plots for a Fitted Latent Transition Model
#'
#' @description
#' Three views, all in base graphics:
#' \describe{
#'   \item{`"prevalence"`}{latent status prevalence across occasions - the
#'     summary of where people are over time;}
#'   \item{`"transitions"`}{a shaded matrix of transition probabilities, one
#'     panel per pair of adjacent occasions, with the values printed in;}
#'   \item{`"profiles"`}{item-response probabilities (or means) by status, which
#'     is what the status labels rest on.}
#' }
#'
#' With more than one latent class, `"prevalence"` draws one panel per class -
#' the classic longitudinal profile plot, in which a stayer class is the
#' flat one - and `"transitions"` one panel per class per pair of occasions.
#' `class` restricts either to a single class.
#'
#' @param x An object returned by [`fit_lta()`].
#' @param type Which view to draw.
#' @param main Plot title.
#' @param status_labels Optional labels for the latent statuses.
#' @param colors Optional colour vector, recycled across statuses.
#' @param class Optional latent class, for a model fitted with `n_classes` > 1
#'   or `mover_stayer = TRUE`.
#' @param ... Ignored.
#' @return `x`, invisibly.
#' @importFrom graphics par matplot axis legend mtext image box text plot.new
#' @export
plot.lta_model <- function(x, type = c("prevalence", "transitions", "profiles"),
                           main = NULL, status_labels = NULL, colors = NULL,
                           class = NULL, ...) {
  type <- match.arg(type)
  K    <- x$n_statuses
  C    <- x$n_classes %||% 1L
  lg   <- x$longitudinal
  cols <- if (is.null(colors)) rep(.okabe_ito, length.out = K)
          else rep(colors, length.out = K)
  labs <- if (is.null(status_labels)) paste("Status", seq_len(K))
          else status_labels
  if (!is.null(class) && C == 1L)
    stop("`class` applies only to a model with more than one latent class.",
         call. = FALSE)

  old_par <- par(no.readonly = TRUE)
  on.exit(par(old_par))

  if (type == "prevalence") {
    # One panel per class, since a mixture's whole point is that the classes
    # move differently; with one class this is the single panel it always was.
    panels <- if (C == 1L)
                list(.lta_mask_padding(x, .lta_bare_prevalences(x$prevalences)))
              else if (!is.null(class))
                attr(x$prevalences, "by_class")[class]
              else attr(x$prevalences, "by_class")
    ptitles <- if (C == 1L) "" else names(panels) %||% ""
    if (C > 1L && is.null(class)) ptitles <- .lta_class_labels(x)

    # Legend in a reserved strip under the axis: placing it beside the plot at a
    # fixed offset in data units puts it half a panel away when there are two
    # occasions and off the device when there are twenty.
    leg_cols <- max(1L, min(K, 4L))
    leg_rows <- ceiling(K / leg_cols)
    np <- length(panels)
    nr <- if (np == 1L) 1L else ceiling(sqrt(np))
    nc <- ceiling(np / nr)
    par(mfrow = c(nr, nc), mar = c(5, 4, 4, 2),
        oma = c(1.4 * leg_rows, 0, if (np > 1L) 2.5 else 0, 0))
    for (i in seq_along(panels)) {
      matplot(seq_len(lg$n_times), panels[[i]], type = "b",
              pch = rep(15:20, length.out = K),
              lty = 1, lwd = 2, col = cols, ylim = c(0, 1), xaxt = "n",
              xlab = "Occasion", ylab = "Prevalence",
              main = if (np > 1L) ptitles[i] else
                main %||% "Latent status prevalence over time",
              bty = "l", las = 1)
      axis(1, at = seq_len(lg$n_times), labels = lg$time_labels)
    }
    if (np > 1L)
      mtext(main %||% "Latent status prevalence over time, by class",
            outer = TRUE, cex = 1.1, font = 2)
    # Drawn over the whole device rather than at an offset from the plot region,
    # so it lands in the reserved strip whatever the margins work out to be.
    par(fig = c(0, 1, 0, 1), oma = c(0, 0, 0, 0), mar = c(0, 0, 0, 0),
        mfrow = c(1, 1), new = TRUE)
    plot.new()
    legend("bottom", legend = labs, col = cols,
           pch = rep(15:20, length.out = K), lty = 1, lwd = 2, bty = "n",
           ncol = leg_cols, cex = 0.9, xpd = TRUE)
    return(invisible(x))
  }

  if (type == "transitions") {
    tm <- if (C == 1L) transition_matrix(x)
          else if (!is.null(class)) transition_matrix(x, class = class)
          else {
            per <- transition_matrix(x)
            stats::setNames(
              unlist(lapply(per, function(z)
                if (is.matrix(z)) list(z) else z), recursive = FALSE),
              unlist(lapply(seq_along(per), function(i) {
                z <- per[[i]]
                nm <- if (is.matrix(z)) "all occasions" else names(z)
                paste0(names(per)[i], ": ", nm)
              })))
          }
    if (is.matrix(tm)) tm <- list(`Shared transition matrix` = tm)
    n_panel <- length(tm)
    nr <- ceiling(sqrt(n_panel)); nc <- ceiling(n_panel / nr)
    par(mfrow = c(nr, nc), mar = c(4, 4, 3, 1), oma = c(0, 0, 3, 0))
    shades <- grDevices::colorRampPalette(c("#FFFFFF", "#0072B2"))(64)
    for (nm in names(tm)) {
      m <- tm[[nm]]
      # Rectangular when the two occasions have different numbers of
      # statuses (R/lta_unequal.R).
      Kr <- nrow(m); Kc <- ncol(m)
      # image() draws the first row at the bottom; reverse so that origin
      # status 1 appears in the top-left, as printed.
      image(seq_len(Kc), seq_len(Kr), t(m[Kr:1, , drop = FALSE]),
            col = shades, zlim = c(0, 1), axes = FALSE,
            xlab = "To", ylab = "From", main = nm)
      axis(1, at = seq_len(Kc), labels = seq_len(Kc), tick = FALSE)
      axis(2, at = seq_len(Kr), labels = rev(seq_len(Kr)), tick = FALSE, las = 1)
      box()
      for (i in seq_len(Kr)) for (j in seq_len(Kc))
        text(j, Kr - i + 1, sprintf("%.2f", m[i, j]),
             col = if (m[i, j] > 0.5) "white" else "grey20", cex = 0.9)
    }
    mtext(main %||% "Transition probabilities", outer = TRUE, line = 1,
          cex = 1.1, font = 2)
    return(invisible(x))
  }

  # type == "profiles"
  # Time 1 status prevalences rather than `delta`, which gains a class index in
  # a mixture; for a single chain the two are the same vector.
  # The first occasion's statuses (R/lta_unequal.R).
  k1  <- .lta_k_at(x)[1L]
  tmp <- list(mm = .lta_trim_emission(x$mm$models[[1]], k1, K), n_components = k1,
              weights = .lta_bare_prevalences(x$prevalences)[1, seq_len(k1)],
              data = NULL)
  class(tmp) <- "mixture_model"
  plot.mixture_model(tmp,
                     main = main %||% "Item responses by latent status",
                     class_labels = labs[seq_len(k1)], colors = cols[seq_len(k1)])
  invisible(x)
}

#' @export
classification_diagnostics.lta_model <- function(object, ...) {
  K <- object$n_statuses
  w <- object$weights_vec
  cat("\n=========================================================\n")
  cat("     AVERAGE POSTERIOR PROBABILITIES, BY OCCASION\n")
  cat("=========================================================\n")
  cat("Rows: modal status assignment | Columns: mean probability\n")
  if ((object$n_classes %||% 1L) > 1L)
    cat("Statuses only: how cleanly the latent *classes* separate is not\n",
        "reported here; see the class entropy in print().\n", sep = "")
  out <- vector("list", object$longitudinal$n_times)
  for (t in seq_len(object$longitudinal$n_times)) {
    # An occasion with fewer statuses shows its own (R/lta_unequal.R).
    Kt <- .lta_k_at(object)[t]
    g <- object$gamma[[t]][, seq_len(Kt), drop = FALSE]
    m <- .ave_pp(g, w, Kt)
    dimnames(m) <- list(paste("Assigned", seq_len(Kt)),
                        paste("Prob", seq_len(Kt)))
    cat(sprintf("\n--- %s ---\n", object$longitudinal$time_labels[t]))
    print(round(m, 3))
    out[[t]] <- list(ave_pp = m, table = .classification_table(g, w, Kt))
  }
  cat("=========================================================\n")

  # A status assignment is made at every occasion, so the classification error
  # is reported per occasion rather than pooled: the measurement model may be
  # invariant, but the status distribution it is applied to is not.
  cat("\nClassification error by occasion:\n")
  for (t in seq_along(out))
    cat(sprintf("  %-12s %.4f\n", object$longitudinal$time_labels[t],
                attr(out[[t]]$table, "error")))
  cat("=========================================================\n")

  # Both blocks below are the cross-sectional ones of
  # classification_diagnostics.default(), applied at each occasion.
  sep <- .lta_separation(object)
  if (!is.null(sep)) {
    cat("
Status separation: Mahalanobis distance between status means,",
        "
against the pooled within-status variance, by occasion
")
    for (t in seq_along(sep)) {
      cat(sprintf("
--- %s ---
", names(sep)[t]))
      shown <- round(sep[[t]], 3)
      attr(shown, "min") <- NULL
      print(shown)
    }
    cat(sprintf("Smallest distance between two statuses: %.3f
",
                attr(sep, "min")))
  }
  shift <- .lta_step3_shift(object)
  if (!is.null(shift)) {
    cat("
Cases whose modal status changed between the measurement model",
        "and step 3:
")
    for (t in seq_along(shift)) {
      cat(sprintf("
--- %s: %s (%.1f%%) ---
", names(shift)[t],
                  format(round(shift[[t]]$n_moved, 2)),
                  100 * shift[[t]]$prop_moved))
      print(shift[[t]]$table)
    }
  }
  for (t in seq_along(out)) {
    out[[t]]["separation"]  <- list(sep[[t]])
    out[[t]]["class_shift"] <- list(shift[[t]])
  }

  names(out) <- object$longitudinal$time_labels
  invisible(out)
}

# Class separation of a continuous LTA, occasion by occasion: each occasion's
# status means and variances (the same at every occasion under full
# invariance), pooled with that occasion's status prevalences, so the distance
# can differ between occasions even then. A three-step fit reads its step-1
# measurement model. NULL unless every occasion is a continuous diagonal
# model with no random intercept and no item covariates, which would make the
# within-status distribution depend on more than the status.
.lta_separation <- function(object) {
  fit <- if (.is_threestep_lta(object)) object$step1 else object
  mm  <- fit$mm
  prev <- fit$prevalences
  if (!inherits(mm, "time_blocks") || !is.null(fit$ri) || !is.null(fit$dif) ||
      !is.matrix(prev) || nrow(prev) != length(mm$models))
    return(NULL)
  out <- lapply(seq_along(mm$models), function(t)
    .separation_matrix(mm$models[[t]], prev[t, ], "Status"))
  if (any(vapply(out, is.null, logical(1)))) return(NULL)
  names(out) <- fit$longitudinal$time_labels
  attr(out, "min") <- min(vapply(out, attr, numeric(1), "min"))
  out
}

# How many cases the ML third step moved at each occasion: the modal status
# under the step-1 posterior against the modal status under step 3's, the
# cross-sectional .step3_class_shift() per occasion. Step 3's posterior is per
# case only when its rows are the cases; otherwise nothing is reported.
.lta_step3_shift <- function(object) {
  if (!.is_threestep_lta(object) ||
      !identical(object$threestep$correction, "ML"))
    return(NULL)
  K <- object$n_statuses
  out <- lapply(seq_along(object$gamma), function(t) {
    g1 <- object$step1$gamma[[t]]
    g3 <- object$gamma[[t]]
    if (!identical(dim(g1), dim(g3))) return(NULL)
    .step3_shift_table(g1, g3, object$weights_vec %||% rep(1, nrow(g3)), K,
                       "Status")
  })
  if (!length(out) || any(vapply(out, is.null, logical(1)))) return(NULL)
  names(out) <- object$longitudinal$time_labels
  out
}

# The outcome on the type of change (fit_lta(distal_on = "chain")): one line
# per outcome with its value in each class, then, for two classes and a
# Gaussian outcome, the difference in a sentence. With `mover_stayer` the
# last class is the stayers. "both" and the three-step's outcome print
# nothing here; their tables are in `$distal`.
.lta_print_chain_distal <- function(x) {
  d <- x$mm$distal
  if (!identical(d$on, "chain") || is.null(x$distal)) return(invisible())
  lab <- .lta_class_labels(x)
  cat("\nOutcome by type of change (see $distal):\n")
  for (p in seq_along(d$type)) {
    gauss <- d$type[p] == "gaussian"
    v <- if (gauss) d$mean[, p] else d$prob[, p]
    cat(sprintf("  %s %s: %s\n", d$names[p], if (gauss) "mean" else "P(1)",
                paste(sprintf("%s %.3f", lab, v), collapse = ", ")))
    if (length(v) != 2L || !gauss) next
    cs <- tryCatch(outcome_contrasts(x, outcome = d$names[p], ref = 1L),
                   error = function(e) NULL)
    se <- if (!is.null(cs)) sprintf(" (SE %.3f)", cs$se[1]) else ""
    who <- if (isTRUE(x$mover_stayer)) "Stayers vs movers" else
      sprintf("%s vs %s", lab[2], lab[1])
    cat(sprintf("  %s: difference in mean of %.3f%s.\n", who, v[2] - v[1], se))
  }
  invisible()
}
