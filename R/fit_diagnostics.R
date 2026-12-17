# ==============================================================================
# Absolute fit and local-fit diagnostics
# ==============================================================================
#
# Three statistics that applied latent class researchers lean on, and that a
# categorical mixture model can produce almost for free:
#
#   absolute_fit()        global fit of the model to the response-pattern table
#   bivariate_residuals() local fit, pair of items by pair of items
#   classification_table() how much a modal assignment costs in accuracy
#
# The first two apply only to fully categorical measurement models, because
# both are statements about a contingency table. The third applies to any
# model, since it only reads the posterior.
#
# None of the three needs the full response-pattern table enumerated. That is
# worth stating explicitly, because the obvious implementation of the Pearson
# X^2 does enumerate it and becomes unusable at a dozen items:
#
#   X^2 = sum_cells (n_c - e_c)^2 / e_c
#       = sum_observed (n_c - e_c)^2 / e_c  +  sum_unobserved e_c
#       = sum_observed (n_c - e_c)^2 / e_c  +  (N - sum_observed e_c),
#
# since an unobserved cell contributes (0 - e_c)^2 / e_c = e_c and the model
# probabilities sum to one over the whole table. G^2 and the Cressie-Read
# statistic weight each cell by its *observed* count, so unobserved cells drop
# out of those two outright. And the bivariate residuals need only the
# two-way margin, which conditional independence gives in closed form:
#
#   P(y_a = r, y_b = s) = sum_k gamma_k p_a(r | k) p_b(s | k).
#
# So every quantity here is computed from the observed patterns and the
# parameters, and none of them scales with the size of the table.

# ------------------------------------------------------------------------------
# Reading category probabilities out of an arbitrary measurement model
# ------------------------------------------------------------------------------

# One entry per column of the model's data matrix, in data-column order; each
# entry holds the K x R matrix of response probabilities for that indicator and
# the category codes those columns correspond to. Returns NULL if any indicator
# is not categorical, which is the signal to the callers that a contingency
# table does not exist for this model.
#
# The category codes matter: Bernoulli indicators are stored as one probability
# per item and are coded 0/1 in the data, whereas multinoulli indicators are
# stored one-hot and coded 1..max_val. Carrying the codes alongside the
# probabilities is what lets the observed table be cross-tabulated against the
# expected one without the caller knowing which family it is looking at.
.categorical_item_probs <- function(mm) {
  if (inherits(mm, c("nested", "blocks"))) {
    subs <- lapply(mm$models, .categorical_item_probs)
    if (any(vapply(subs, is.null, logical(1)))) return(NULL)
    return(unlist(subs, recursive = FALSE, use.names = FALSE))
  }

  # Linked categorical items (R/categorical_associations.R): each item's
  # within-class marginal probabilities.
  if (inherits(mm, "cat_assoc")) {
    codes <- if (mm$ca_scale == "binary") function(l) c(0, 1) else seq_len
    return(Map(function(p, l) list(probs = p, categories = codes(l)),
               .ca_item_probs(mm), mm$ca_levels))
  }
  # Located classes (R/located.R): each item's class probabilities from its
  # intercepts and slopes; no table once an item is continuous.
  if (inherits(mm, "located")) {
    if (length(mm$cont_items)) return(NULL)
    return(lapply(mm$cat_items, function(j) {
      P <- exp(.loc_logp(.loc_eta(mm, j)))
      list(probs = P, categories = if (mm$loc_type[j] == "binary") c(0, 1)
                                   else seq_len(ncol(P)))
    }))
  }
  pis <- mm$parameters$pis
  if (is.null(pis)) return(NULL)      # gaussian, poisson, structured normal, ...

  M <- mm$max_val
  if (is.null(M)) {
    # Bernoulli: the stored parameter is P(y = 1), so the second column of the
    # returned matrix is the stored one and the first is its complement.
    return(lapply(seq_len(ncol(pis)), function(j)
      list(probs = cbind(1 - pis[, j], pis[, j]), categories = c(0, 1))))
  }

  # Each item over its own categories only: the padding up to the block's
  # widest item is no category of this one, and a column of structural zeros
  # would enter every expected table as an empty cell.
  cats <- .multinoulli_cats(mm)
  lapply(seq_len(ncol(pis) %/% M), function(j)
    list(probs = pis[, .multinoulli_item_cols(mm, j), drop = FALSE],
         categories = seq_len(cats[j])))
}

# The categorical items of a fitted model, aligned to its data columns and
# named after them, or NULL. `n_cols` guards against a measurement model whose
# parameter layout has drifted from the data it was fitted to.
.fit_item_probs <- function(mm, n_cols, col_names = NULL) {
  items <- .categorical_item_probs(mm)
  if (is.null(items) || length(items) != n_cols) return(NULL)
  nms <- col_names %||% paste0("Item", seq_len(n_cols))
  for (j in seq_len(n_cols)) items[[j]]$name <- nms[j]
  items
}

# Marginal class proportions. A covariate structural model makes class
# membership case-specific, at which point there is no single gamma to build a
# model-implied table from; the callers refuse those models rather than
# quietly averaging over cases.
.marginal_class_weights <- function(object) {
  if (.supplies_class_probs(object$sm)) return(NULL)
  object$weights
}

# ------------------------------------------------------------------------------
# Multiple-group (group_blocks) fits
# ------------------------------------------------------------------------------
#
# A `group_effects = "measurement"` (or `"both"`) fit's data is padded into a
# J*Q matrix, one J-column block per group, with a case's own group's block
# populated and every other block structurally NA (R/group_blocks.R). Treating
# that padded matrix as one ordinary W-cell table -- which is what happens if
# `absolute_fit()`/`bivariate_residuals()` are handed it unchanged -- is wrong
# twice over: `.categorical_item_probs()` unlists every group's block as if
# they were J*Q distinct items, so the "table" it builds has
# `prod(levels)^Q` cells rather than the `Q * prod(levels)` the fitted model
# (`Q` separate `P(y | group)` tables) actually implies, and the two disagree
# by orders of magnitude once Q > 1. `"both"` additionally attaches a
# structural model for the prevalence effect; when the group is all it
# carries, .group_only_gamma() hands this branch each group's class sizes.
.is_group_blocks <- function(object) inherits(object$mm, "group_blocks")
# Either multiple-group layout: the `group_blocks` engine, or one emission on
# the padded data under a constraint table (R/group_constraints.R).
.is_group_layout <- function(object)
  .is_group_blocks(object) || .is_group_flat(object)
# Items per group and number of groups of either layout.
.group_layout_dims <- function(mm)
  if (!is.null(mm$group_flat)) c(J = mm$group_flat$J, Q = mm$group_flat$G) else
    c(J = mm$n_items, Q = mm$n_blocks)

# A multiple-group fit whose class sizes depend on the group and on nothing
# else (`group_effects = "both"` or `"prevalence"`, no other predictor) still
# implies one table per group: P(y | group q) = sum_k gamma_qk P(y | k, q).
# Returns that fit's G x K matrix of per-group class sizes, or NULL when the
# structural model carries anything besides the group (the case-specific
# refusal then stands).
.group_only_gamma <- function(object) {
  gi <- object$group_info
  sm <- object$sm
  if (is.null(gi) || is.null(sm) || !identical(as.integer(object$n_steps), 1L))
    return(NULL)
  G <- length(gi$levels)
  if (inherits(sm, "group_prevalence")) {
    gm <- sm$parameters$gamma
  } else if (inherits(sm, "covariate") &&
             identical(ncol(sm$parameters$beta), G)) {
    gm <- .group_gamma_matrix(object)
  } else {
    return(NULL)
  }
  if (!is.matrix(gm) || nrow(gm) != G) return(NULL)
  gm
}

# Goodman's count for the measurement model: the response-pattern table has
# W - 1 free cells (Q(W - 1) for Q groups), and a latent class model with more
# free parameters than that cannot be identified however the search goes.
# P is the step-1 count -- item parameters plus K - 1 class weights -- so a
# stepwise fit is judged on the model its step 1 actually fitted. A one-step
# fit whose class weights depend on covariates is skipped: its table is
# conditional on them and the count does not apply as stated. Returns NULL
# unless every indicator is categorical.
.pattern_df <- function(fit) {
  if (is.null(fit$data) || is.null(fit$mm)) return(NULL)
  if (identical(as.integer(fit$n_steps %||% 1L), 1L) &&
      .supplies_class_probs(fit$sm)) return(NULL)
  if (.is_group_layout(fit)) {
    dm     <- .group_layout_dims(fit$mm)
    Q      <- dm[["Q"]]
    levels <- .longitudinal_col_levels(.group_block_slices(fit)[[1L]]$mm,
                                       dm[["J"]])
  } else {
    Q      <- 1L
    levels <- .longitudinal_col_levels(fit$mm, ncol(fit$data))
  }
  if (is.null(levels)) return(NULL)
  W <- prod(levels)
  P <- n_parameters(fit$mm) + (fit$n_components - 1L)
  list(df = Q * (W - 1) - P, cells = Q * (W - 1), n_params = P)
}

# The warning fit_mixture() gives when that count is negative. The estimates
# are still a maximum of the penalised likelihood -- the priors make it
# determinate -- which is why nothing else would show that the data cannot
# decide between them.
.warn_negative_df <- function(fit) {
  pd <- tryCatch(.pattern_df(fit), error = function(e) NULL)
  if (is.null(pd) || pd$df >= 0) return(invisible(FALSE))
  warning(sprintf(paste(
    "This model has %d free parameters, but the table of response patterns",
    "has only %s free cells (df = %s), so the parameters cannot all be",
    "recovered from the data (Goodman, 1974). The estimates returned are",
    "determined by the priors where the data are silent. Fit fewer classes,",
    "or restrict parameters to be equal."),
    as.integer(pd$n_params), format(pd$cells), format(pd$df)), call. = FALSE)
  invisible(TRUE)
}

# One entry per group: that group's own J-column slice of the padded data
# (never NA-padded on its own account, since a case's own block is always
# populated), its case weights, and its own block's measurement sub-model
# (itself `nested` for a mixed-measurement group model).
.group_block_slices <- function(object) {
  mm  <- object$mm
  dm  <- .group_layout_dims(mm)
  J   <- dm[["J"]]
  Q   <- dm[["Q"]]
  g   <- as.integer(object$group_info$factor)
  X   <- object$data
  w   <- object$sample_weights
  lvl <- levels(object$group_info$factor)
  lapply(seq_len(Q), function(q) {
    rows <- which(g == q)
    list(X = .strip_block_prefix(X[rows, .time_block_cols(q, J), drop = FALSE]),
         w = w[rows],
         mm = if (.is_group_flat(mm)) .group_flat_slice_mm(mm, q) else mm$models[[q]],
         label = lvl[q])
  })
}

# ------------------------------------------------------------------------------
# Absolute fit
# ------------------------------------------------------------------------------

#' Absolute Fit of a Categorical Mixture Model
#'
#' @description
#' Does the model reproduce the data as a whole? `absolute_fit()` compares
#' how often each response pattern was observed with how often the model
#' expects it, over the contingency table formed by crossing every
#' categorical indicator. A small p-value says the model misses something.
#' [`bivariate_residuals()`] then says which pairs of items it misses.
#'
#' Three members of the power-divergence family are reported:
#' the likelihood-ratio statistic \eqn{G^2} (also written \eqn{L^2}), the
#' Pearson \eqn{X^2}, and the Cressie-Read statistic (\eqn{\lambda = 2/3}),
#' each on \eqn{df = W - P - 1} degrees of freedom, where \eqn{W} is the number
#' of cells in the table and \eqn{P} the number of free parameters.
#'
#' The statistics require fully categorical indicators. Even then they should
#' be read with care: the table has \eqn{W} cells and is usually extremely
#' sparse, so the chi-square reference distribution is unreliable.
#' `bootstrap = TRUE` gives p-values that do not rely on it (see "Bootstrap
#' p-values"), and [`blrt()`] tests a model against one with fewer classes in
#' the same way.
#'
#' @section Missing data:
#' With one or more missing values (categorical `fit_mixture()` or
#' [`fit_lta()`] models), the statistics are computed under the
#' missing-at-random (MAR)
#' assumption instead: the model is compared not to the raw response table,
#' which no longer exists once cases have different items observed, but to a
#' saturated model fit to the same partition of the data by which items each
#' case observed. `df` is smaller than in the complete-data case
#' (\eqn{df = W - 1 - P}) because the saturated baseline already accounts for
#' the missingness pattern. A short block giving the model's fit jointly with
#' the stronger missing-completely-at-random (MCAR) assumption is printed
#' underneath; use [`mcar_test()`] to test that assumption on its own. This
#' can be slow, or refused outright, once the number of indicator categories
#' crossed together grows large -- the same \eqn{W} that already makes the
#' complete-data table sparse.
#'
#' **Two statistics called \eqn{L^2}.** Two different statistics can be called
#' "the" \eqn{L^2} for a model fitted to incomplete data, and they can differ
#' by a factor of two on the very same fit. `$g2` is the test of the model
#' alone under MAR; `$g2_mcar` is the model tested *jointly* with MCAR, so it
#' also carries every departure from MCAR in the missingness itself. Read
#' `$g2` as the model's fit and `$g2_mcar` as the joint hypothesis, each with
#' its own degrees of freedom (`$df`, `$df_mcar`); `$df_mcar` is reported
#' uncapped. Note also that the \eqn{X^2} and Cressie-Read columns
#' are far less trustworthy than \eqn{L^2} on a sparse table: all three test
#' the same hypothesis and they can return p-values hundreds of orders of
#' magnitude apart.
#'
#' @section Multiple-group fits:
#' A one-step multiple-group fit (\code{group_effects = "measurement"},
#' \code{"prevalence"} or \code{"both"}) is a model for
#' \eqn{P(y \mid \mathrm{group})}{P(y | group)}, so the saturated comparison
#' is one \eqn{W}-cell table \emph{per group}, not one \eqn{W}-cell table for the pooled
#' data: \eqn{df = Q(W - 1) - P} for \eqn{Q} groups, and the statistics are
#' the sum of each group's own. Each group's table is built from its own
#' class sizes when those differ by group. This is the test of Clogg and
#' Goodman's (1985) simultaneous latent class models; the per-group
#' breakdown is returned in `$by_group`. A fit whose class sizes also depend
#' on a predictor other than the group is refused, as any conditional model
#' is. \code{group_effects = "none"} pools the groups into one table.
#'
#' @section Bootstrap p-values:
#' The chi-square p-values assume every cell of the table expects a fair
#' number of cases. With many items, or several occasions, most cells expect
#' almost none, and the chi-square p-value can then be wrong by many orders of
#' magnitude in either direction: a true model rejected, or a poor one passed.
#' `bootstrap = TRUE` replaces the guess with a simulation (Langeheine,
#' Pannekoek & van de Pol, 1996). It treats the fitted model as the truth,
#' draws `reps` data sets of the same size from it, fits the same model to
#' each and computes the same statistics. The bootstrap p-value is the share
#' of those draws that fit at least as badly as the real data did. It needs no
#' degrees of freedom, so it also sidesteps the df problems that empty cells
#' and estimates at 0 or 1 cause. With missing data each simulated case keeps
#' the real case's missing answers, and the statistic compared is the MAR one
#' printed above; the dissimilarity index, which there also measures how far
#' the missing answers are from being missing completely at random, gets no
#' bootstrap p-value. A p-value below \eqn{1/B} prints as `< 1/B`: with \eqn{B}
#' draws, nothing smaller can be measured.
#'
#' Each draw is a model fit, so this takes time: `reps = 500` on a small
#' model is seconds, on a large latent transition model minutes. Spread it over
#' cores with `bootstrap_control = list(n_cores = )`; the p-values do not
#' depend on the number of cores. Interrupting keeps the draws already made
#' and reports p-values from them.
#'
#' Each draw's fit starts from the fitted estimates, since the draw was
#' generated from them, so it starts next to its own maximum; in simulations
#' ten extra random starts never improved a draw, which is why
#' `bootstrap_control`'s `n_init` defaults to `0`. `seed` makes the draws
#' reproducible, and the session's random number state is restored
#' afterwards.
#'
#' With a comparison from [`compare_mixtures()`] or [`compare_longitudinal()`]
#' and `k`, a comparison that ran the BLRT has already drawn data from the
#' \eqn{k}-class model and refitted it, in its test of \eqn{k} against
#' \eqn{k + 1} classes. Those refits are reused as bootstrap draws here (data
#' without missing values only), and only the rest of `reps` is drawn.
#'
#' @param object A model fitted by [`fit_mixture()`], [`fit_rmlca()`] or
#'   [`fit_lta()`], or a comparison of several (see `k`).
#' @param bootstrap Logical; add bootstrap p-values. Default `FALSE`. See
#'   "Bootstrap p-values".
#' @param reps Number of bootstrap draws. Default `500`, which puts the
#'   Monte Carlo error of a p-value near .05 at about .01.
#' @param k With a comparison from [`compare_mixtures()`] or
#'   [`compare_longitudinal()`] as `object`: the number of classes of the
#'   model to assess. A comparison that ran the BLRT lends its draws; see
#'   "Bootstrap p-values".
#' @param bootstrap_control A list of settings for the draws: `n_init`, random
#'   starts per draw besides the one from the fitted estimates (default
#'   `0`); `n_cores` (default `getOption("mixtureEM.n_cores", 1)`); `seed`,
#'   an integer making the draws reproducible; and `verbose` (default
#'   `TRUE`).
#' @return An object of class `absolute_fit` with elements `g2`, `x2`,
#'   `cressie_read`, `df`, the corresponding `p_value`s, `dissimilarity` (the
#'   index of dissimilarity: the share of cases that would have to change
#'   response pattern for the expected table to match the observed one),
#'   `n_cells` and `n_patterns`; or `NULL` (with a message) when the
#'   statistics do not apply. With missing data, also `g2_mcar`, `x2_mcar`,
#'   `cressie_read_mcar`, `df_mcar` and `p_value_mcar` for the block computed
#'   under MCAR, `ll_sat` for the saturated model's log-likelihood, and
#'   `mar = TRUE`. For a multiple-group measurement fit, also `n_groups` and
#'   `by_group`, a data frame of each group's own `g2`/`x2`/`cressie_read`.
#'   With `bootstrap = TRUE`, also `boot`: the bootstrap `p_value`,
#'   `p_value_x2`, `p_value_cressie_read` and `p_value_dissimilarity`, the
#'   `draws` themselves, and `n_draws`, `n_failed` and `n_requested`.
#' @seealso [`bivariate_residuals()`] for the local counterpart,
#'   [`classification_table()`], [`blrt()`], [`mcar_test()`] for testing the
#'   missingness mechanism on its own.
#' @examples
#' set.seed(1)
#' X <- matrix(rbinom(600, 1, 0.5), ncol = 6)
#' fit <- fit_mixture(X, n_classes = 2, measurement = "binary")
#' absolute_fit(fit)   # G2, X2 and Cressie-Read with their p-values
#'
#' @references
#' Clogg, C. C., & Goodman, L. A. (1985). Simultaneous latent structure
#' analysis in several groups. \emph{Sociological Methodology}, \emph{15},
#' 81-110.
#'
#' Langeheine, R., Pannekoek, J., & van de Pol, F. (1996). Bootstrapping
#' goodness-of-fit measures in categorical data analysis. \emph{Sociological
#' Methods & Research}, \emph{24}(4), 492-516.
#' \doi{10.1177/0049124196024004004}
#' @export
absolute_fit <- function(object, bootstrap = FALSE, reps = 500,
                         bootstrap_control = list(), k = NULL) {
  reuse <- NULL
  if (inherits(object, "mixture_comparison")) {
    pick   <- .af_from_comparison(object, k)
    object <- pick$fit
    reuse  <- pick$reuse
  } else if (!is.null(k)) {
    stop("`k` picks a model out of a comparison from compare_mixtures(); ",
         "this is a single fit.", call. = FALSE)
  }
  res <- .absolute_fit_stats(object)
  if (is.null(res) || !isTRUE(bootstrap)) return(res)
  if (inherits(object, "lta_assoc"))
    stop("The bootstrap p-value is not available yet for a model with ",
         "residual associations fitted by fit_lta(), fit_rmlca() or ",
         "fit_joint_classes(); use the asymptotic one.", call. = FALSE)
  .af_bootstrap(object, res, reps, bootstrap_control, env = parent.frame(),
                reuse = reuse)
}

# The statistics themselves; absolute_fit() adds the bootstrap on top, and
# every bootstrap draw is scored by this same function.
.absolute_fit_stats <- function(object) {
  info <- .nested_fit_info(object)
  X    <- info$data
  if (is.null(X)) {
    message("The fitted object does not retain its data.")
    return(NULL)
  }
  group_gamma <- .group_only_gamma(object)
  if (!is.null(group_gamma))
    return(.absolute_fit_grouped(object, info, group_gamma))
  if (isTRUE(info$conditional)) {
    message("Absolute fit is not defined once covariates enter the model: a ",
            "case's implied probability depends on its covariates, so there ",
            "is no single model-implied table to compare with. Refit the ",
            "measurement model on its own, or use `n_steps = 3`.")
    return(NULL)
  }

  if (.is_group_layout(object)) return(.absolute_fit_grouped(object, info))

  levels_per_col <- info$col_levels %||%
    .longitudinal_col_levels(info$mm, ncol(X))
  if (is.null(levels_per_col)) {
    message("Absolute fit requires categorical indicators throughout: there ",
            "is no response-pattern contingency table to compare against ",
            "once an indicator is continuous. See `bivariate_residuals()` ",
            "for a local diagnostic that is defined for continuous ",
            "indicators, or `blrt()` for a global test that does not need ",
            "one.")
    return(NULL)
  }

  if (anyNA(X)) return(.absolute_fit_mar(object, info, X, levels_per_col))

  w   <- info$weights
  key <- .row_keys(X)
  obs <- tapply(w, key, sum)
  # One representative case per pattern carries that pattern's log-likelihood.
  rep_idx <- !duplicated(key)
  p_hat   <- exp(info$ll_case[rep_idx])
  names(p_hat) <- key[rep_idx]
  p_hat   <- p_hat[names(obs)]

  N   <- sum(w)
  exp_counts <- N * p_hat

  g2 <- 2 * sum(obs * log(obs / exp_counts))
  # The cells with no observed case contribute (0 - e)^2 / e = e apiece, and
  # they are exactly the mass the observed cells leave over.
  x2 <- sum((obs - exp_counts)^2 / exp_counts) + max(N - sum(exp_counts), 0)
  # Cressie-Read at lambda = 2/3, the read-across between the other two. Every
  # term carries the observed count as a factor, so unobserved cells vanish.
  lambda <- 2 / 3
  cr <- 2 / (lambda * (lambda + 1)) * sum(obs * ((obs / exp_counts)^lambda - 1))
  # Dissimilarity index: half the total absolute deviation between observed
  # and expected counts, expressed as a share of N. The unobserved cells
  # contribute their expected mass apiece, the same shortcut X^2 uses above.
  di <- (sum(abs(obs - exp_counts)) + max(N - sum(exp_counts), 0)) / (2 * N)

  W  <- prod(levels_per_col)
  df <- W - info$n_params - 1
  p_of <- function(stat)
    if (df > 0) stats::pchisq(stat, df, lower.tail = FALSE) else NA_real_

  structure(
    list(g2 = g2, x2 = x2, cressie_read = cr, df = df,
         p_value = p_of(g2), p_value_x2 = p_of(x2),
         p_value_cressie_read = p_of(cr), dissimilarity = di,
         n_cells = W, n_patterns = length(obs), n_params = info$n_params,
         label = info$label),
    class = "absolute_fit")
}

# ------------------------------------------------------------------------------
# Absolute fit with missing data (MAR)
# ------------------------------------------------------------------------------
#
# Everything here is scored on the missingness-pattern partition: cases are
# grouped by which items they observed, and within each group the cells are
# every combination those observed items can take, not just the ones anyone
# actually gave. Two probability models are scored against that same
# partition -- the fitted mixture, and a saturated model with one free
# probability per cell of the full W-cell table, fit by its own small EM
# (`.saturated_mar()`) so it best explains the missingness-pattern-partitioned
# data without assuming a mixture structure. The mixture-vs-observed row is
# the MCAR statistics (the model tested jointly with MCAR); the
# saturated-vs-observed row is a test of MCAR alone; and the MAR statistics
# this function heads with are the difference of the two, on
# df = W - 1 - n_params, which is the actual test of the model once the
# missingness mechanism is no longer part of what is being judged.

# One string per row of a matrix, equal for equal rows (NA included), built a
# column at a time rather than a row at a time: the tables here are keyed on
# response patterns, and a bootstrap builds them for every draw.
.row_keys <- function(X, sep = "|") {
  if (!nrow(X)) return(character(0))
  do.call(paste, c(lapply(seq_len(ncol(X)), function(j) X[, j]),
                   list(sep = sep)))
}

# The same grouping as .row_keys() where only equality matters (duplicated(),
# match(), unique()): one number per row, each column's values (NA included)
# numbered in order of appearance and combined as the digits of a mixed-radix
# integer. Equal rows get equal numbers and different rows different ones for
# as long as the radix product stays within the doubles' exact integers; past
# that it falls back to the strings. Much cheaper than pasting a string per
# row, which a bootstrap would otherwise do for every draw.
.row_codes <- function(X) {
  n <- nrow(X)
  if (!n) return(numeric(0))
  code <- numeric(n)
  mult <- 1
  for (j in seq_len(ncol(X))) {
    x <- X[, j]
    m <- match(x, unique(x))
    code <- code + (m - 1) * mult
    mult <- mult * max(m)
    if (mult > 2^52) return(.row_keys(X))
  }
  code
}

# Fits the saturated model under MAR: one probability per cell of the full,
# completely-crossed W-cell table, estimated by EM on the (missingness
# pattern, observed responses) partition of the data. Returns NULL, the same
# signal `absolute_fit()` already gives up on, when the full table is too
# large to enumerate.
#
# The log-likelihood is a sum of logs of linear functions of the cell
# probabilities, so it is concave and every maximum gives the same P(pattern)
# at each observed response; the statistics read the saturated model only
# through those (L2 and Cressie-Read directly, X2 because a pattern's empty
# cells take whatever mass its observed cells leave). Several cell
# probabilities can tie at the maximum, but no printed number depends on which.
.saturated_mar <- function(X, levels, w) {
  nl <- lengths(levels)
  W  <- prod(nl)
  J  <- ncol(X)
  n_patterns <- nrow(unique(is.na(X)))
  if (W > 1e5 || W * n_patterns > 2e7) return(NULL)

  # Cells and responses as category positions, first item fastest -- the
  # order expand.grid() lists the cells in, so a fully observed response is
  # the single cell 1 + sum((position - 1) * mult).
  cells <- as.matrix(expand.grid(levels))      # W x J
  pos   <- matrix(vapply(seq_len(J), function(j) match(X[, j], levels[[j]]),
                         integer(nrow(X))), nrow(X))
  key   <- .row_codes(pos)
  first <- !duplicated(key)
  np    <- as.vector(rowsum(w, match(key, key[first]), reorder = TRUE))
  pos   <- pos[first, , drop = FALSE]
  full  <- rowSums(is.na(pos)) == 0L
  mult  <- cumprod(c(1L, nl))[seq_len(J)]
  N     <- sum(np)

  # A fully observed response is compatible with one cell, so its count goes
  # to that cell whole at every step; only the incomplete responses are
  # shared out, through their compatibility matrix.
  n_full <- numeric(W)
  if (any(full))
    n_full[1L + as.vector((pos[full, , drop = FALSE] - 1L) %*% mult)] <-
      np[full]
  has_full <- n_full > 0
  pp   <- pos[!full, , drop = FALSE]
  npp  <- np[!full]
  fpos <- matrix(vapply(seq_len(J), function(j) match(cells[, j], levels[[j]]),
                        integer(W)), W)
  C <- matrix(1, nrow(pp), W)
  for (j in seq_len(J)) {
    o <- !is.na(pp[, j])
    if (any(o)) C[o, ] <- C[o, ] * outer(pp[o, j], fpos[, j], "==")
  }
  tC <- t(C)

  # P(response) for each incomplete response, the log-likelihood given it,
  # and one EM step from it: each cell keeps its own complete count and takes
  # its share of every compatible incomplete response.
  den_of <- function(pi) as.vector(C %*% pi)
  loglik <- function(pi, den)
    sum(npp * log(den)) + sum(n_full[has_full] * log(pi[has_full]))
  em <- function(pi, den) (n_full + pi * as.vector(tC %*% (npp / den))) / N

  # EM accelerated by SQUAREM (Varadhan & Roland, 2008), the same scheme the
  # mixture engine uses: two EM steps set a direction and a step length, and
  # the extrapolated point, stabilised by one more EM step, is kept only if it
  # is a valid table that climbs from where the cycle began; otherwise the
  # cycle ends at the two plain steps. Each cycle can therefore only climb,
  # and the stopping rule is the plain EM's, applied per cycle. Plain EM
  # crawls near cells on the boundary and its stopping rule then fires short
  # of the top; this stops nearer to it.
  pi  <- rep(1 / W, W)
  den <- den_of(pi)
  ll  <- loglik(pi, den)
  for (it in 1:5000) {
    p1 <- em(pi, den)
    p2 <- em(p1, den_of(p1))
    r  <- p1 - pi; v <- p2 - 2 * p1 + pi
    a  <- min(-1, -sqrt(sum(r^2) / max(sum(v^2), 1e-300)))
    pn <- pi - 2 * a * r + a^2 * v
    ok <- FALSE
    if (all(pn >= 0) && sum(pn) > 0) {
      pn <- pn / sum(pn)
      dn <- den_of(pn)
      if (all(dn > 0)) {
        pn  <- em(pn, dn)
        dn  <- den_of(pn)
        lln <- loglik(pn, dn)
        ok  <- is.finite(lln) && lln >= ll
      }
    }
    if (!ok) {
      pn  <- p2
      dn  <- den_of(p2)
      lln <- loglik(p2, dn)
    }
    done <- abs(lln - ll) < 1e-12
    pi <- pn; den <- dn; ll <- lln
    if (done) break
  }
  list(pi = pi, ll = ll, cells = cells)
}

# P(cell) under the fitted mixture, for a subset of columns: conditional
# independence lets the unobserved columns simply not appear in the product,
# which is what makes this well-defined without integrating anything out.
.model_cell_prob <- function(items, gamma, cols, cells) {
  prob_k <- matrix(1, nrow(cells), length(gamma))
  for (jj in seq_along(cols)) {
    j   <- cols[jj]
    rho <- items[[j]]$probs
    ix  <- match(cells[, jj], items[[j]]$categories)
    prob_k <- prob_k * t(rho[, ix, drop = FALSE])
  }
  as.vector(prob_k %*% gamma)
}


# The four statistics, accumulated cell by cell over every missingness
# pattern's own sub-table, for both the model and the saturated baseline.
.mar_partition_stats <- function(X, items, gamma, sat, w) {
  miss   <- is.na(X)
  patkey <- .row_codes(miss)
  upat   <- unique(patkey)
  lambda <- 2 / 3

  g2_m <- x2_m <- cr_m <- di_m <- 0
  g2_s <- x2_s <- cr_s <- 0
  s_terms <- 0L

  # Every cell is addressed by its items' category positions, first item
  # fastest (the order expand.grid() lists cells in), so a case's cell and a
  # full-table cell's image in a sub-table are an integer each, and the
  # observed, model and saturated sub-tables are sums over them.
  cats <- lapply(items, `[[`, "categories")
  pos  <- vapply(seq_len(ncol(X)), function(j) match(X[, j], cats[[j]]),
                 integer(nrow(X)))
  pos  <- matrix(pos, nrow(X))
  fpos <- matrix(vapply(seq_len(ncol(X)), function(j)
    match(sat$cells[, j], cats[[j]]), integer(nrow(sat$cells))),
    nrow(sat$cells))
  # The fitted model's full table, once: a sub-table's model probabilities are
  # its margins, since under conditional independence summing a full-table
  # cell over the items a pattern did not observe drops them from the product.
  # The saturated sub-tables are read off the same way.
  p_both <- cbind(.model_cell_prob(items, gamma, seq_len(ncol(X)), sat$cells),
                  sat$pi)

  for (pk in upat) {
    idx <- which(patkey == pk)
    obs_cols <- which(!miss[idx[1L], ])
    if (length(obs_cols) == 0L) next   # nothing observed, nothing to score
    n_m <- sum(w[idx])

    nl    <- lengths(cats[obs_cols])
    n_sub <- prod(nl)
    mult  <- cumprod(c(1L, nl))[seq_along(nl)]
    cid   <- 1L + as.vector((pos[idx, obs_cols, drop = FALSE] - 1L) %*% mult)
    o     <- numeric(n_sub)
    agg   <- rowsum(w[idx], cid)
    o[as.integer(rownames(agg))] <- agg[, 1L]

    fid     <- 1L + as.vector((fpos[, obs_cols, drop = FALSE] - 1L) %*% mult)
    e_both  <- n_m * rowsum(p_both, fid, reorder = TRUE)
    e_model <- e_both[, 1L]
    e_sat   <- e_both[, 2L]

    # As in the complete-data statistics: a cell no one took (o == 0)
    # contributes to X^2 and DI but not to L2 or Cressie-Read. A cell the
    # saturated model calls impossible (e_sat == 0) is skipped from X^2 rather
    # than counted as an infinite or undefined term -- the saturated model has
    # one free probability per full-table cell, so a cell can end up on the
    # boundary the same way a fitted class probability can.
    nz  <- o > 0
    nzm <- e_model > 0
    nzs <- e_sat > 0
    g2_m <- g2_m + 2 * sum(o[nz] * log(o[nz] / e_model[nz]))
    g2_s <- g2_s + 2 * sum(o[nz] * log(o[nz] / e_sat[nz]))
    x2_m <- x2_m + sum((o[nzm] - e_model[nzm])^2 / e_model[nzm])
    x2_s <- x2_s + sum((o[nzs] - e_sat[nzs])^2 / e_sat[nzs])
    cr_m <- cr_m + 2 / (lambda * (lambda + 1)) *
      sum(o[nz] * ((o[nz] / e_model[nz])^lambda - 1))
    cr_s <- cr_s + 2 / (lambda * (lambda + 1)) *
      sum(o[nz] * ((o[nz] / e_sat[nz])^lambda - 1))
    di_m <- di_m + sum(abs(o - e_model))

    s_terms <- s_terms + (n_sub - 1L)
  }

  list(g2_model = g2_m, x2_model = x2_m, cr_model = cr_m,
       di_model = di_m / (2 * sum(w)),
       g2_sat = g2_s, x2_sat = x2_s, cr_sat = cr_s,
       s_terms = s_terms, n_patterns = length(upat))
}

# absolute_fit()'s branch for incomplete data. `object` is needed (rather than
# just `info`) because the mixture weights are read off it directly -- via
# `.marginal_class_weights()` for a `mixture_model`, the same accessor
# bivariate_residuals() uses, and via `.lta_flat_mixture()` for an
# `lta_model`, whose weights are one per status *path* rather than per class.
.absolute_fit_mar <- function(object, info, X, levels_per_col) {
  if (inherits(object, "lta_assoc")) {
    message("Absolute fit with missing data is not available yet for a ",
            "model with residual associations; compare models with a ",
            "likelihood-ratio test or BIC instead.")
    return(NULL)
  }
  if (!inherits(object, c("mixture_model", "lta_model"))) {
    message("Absolute fit with missing data is available for a plain ",
            "fit_mixture() or fit_lta() model only.")
    return(NULL)
  }

  items <- .fit_item_probs(info$mm, ncol(X), colnames(X))
  w     <- info$weights
  p     <- info$n_params
  W     <- prod(levels_per_col)

  if (inherits(object, "lta_model")) {
    # An LTA is rewritten as the K^T-class mixture over status paths that it
    # exactly is; see `.lta_flat_mixture()`. Everything below is then the
    # ordinary machinery, unchanged. Note this is NOT `object$weights`, which
    # on an `lta_model` is the per-case sampling weight vector rather than a
    # vector of class proportions -- reading it the way the mixture branch
    # does would hand `.model_cell_prob()` an n-vector where it wants mixture
    # weights.
    K <- object$n_statuses; Tn <- object$n_times
    if (W * K^Tn > 2e7) {
      message("Absolute fit with missing data needs the ", W, "-cell table ",
              "scored against all ", format(K^Tn, scientific = FALSE),
              " status paths (K^T = ", K, "^", Tn, "), which is too large ",
              "here. Compare models with BIC or a likelihood-ratio test ",
              "instead.")
      return(NULL)
    }
    flat  <- .lta_flat_mixture(object, items)
    items <- flat$items
    gamma <- flat$gamma
  } else {
    gamma <- .marginal_class_weights(object)
  }

  sat <- .saturated_mar(X, lapply(items, `[[`, "categories"), w)
  if (is.null(sat)) {
    message("Absolute fit with missing data needs the full crossing of ",
            "categories (", W, " cells here), which is too large to ",
            "enumerate. Compare models with BIC or a likelihood-ratio ",
            "test instead.")
    return(NULL)
  }
  st <- .mar_partition_stats(X, items, gamma, sat, w)

  df_mcar <- st$s_terms - p
  df_mar  <- W - 1L - p

  g2 <- st$g2_model - st$g2_sat
  x2 <- st$x2_model - st$x2_sat
  cr <- st$cr_model - st$cr_sat

  p_of <- function(stat, df)
    if (df > 0) stats::pchisq(stat, df, lower.tail = FALSE) else NA_real_

  structure(
    list(g2 = g2, x2 = x2, cressie_read = cr, df = df_mar,
         p_value = p_of(g2, df_mar), p_value_x2 = p_of(x2, df_mar),
         p_value_cressie_read = p_of(cr, df_mar),
         g2_mcar = st$g2_model, x2_mcar = st$x2_model,
         cressie_read_mcar = st$cr_model, df_mcar = df_mcar,
         p_value_mcar = p_of(st$g2_model, df_mcar),
         ll_sat = sat$ll, dissimilarity = st$di_model,
         n_cells = W, n_patterns = st$n_patterns, n_params = p,
         label = info$label, mar = TRUE),
    class = "absolute_fit")
}

# ------------------------------------------------------------------------------
# Absolute fit, group-aware
# ------------------------------------------------------------------------------
#
# The saturated reference for a `group_effects = "measurement"` fit is the
# Q x W table, not the W table: the fitted model is P(y | group), so the
# comparison it implies is one W-cell saturated model per group, not one
# W-cell model for the pooled data. `df = Q(W - 1) - npar` follows the same
# convention `absolute_fit()` already uses (`df = W - npar - 1` there is
# `(W - 1) - npar`, i.e. this formula at Q = 1); every group's own MAR
# partition is scored by exactly the machinery `.absolute_fit_mar()` uses
# (`.saturated_mar()`, `.mar_partition_stats()`), and the four statistics are
# summed across groups because G^2, X^2, Cressie-Read and the saturated-model
# difference are all additive over independent tables. A group with no
# missing values still routes through the same per-pattern machinery (there
# is then exactly one pattern, "everything observed") rather than a separate
# fast path, because with one pattern the saturated model's own EM converges
# to the empirical table and its contribution vanishes -- the same numbers a
# dedicated complete-data path would give, without a second code path to keep
# in sync.
#
# `group_gamma` (a G x K matrix, from .group_only_gamma()) carries each group's
# own class sizes, for a fit whose prevalence varies by group and by nothing
# else; group q's table is then scored at row q instead of the pooled sizes.
# With `group_effects = "prevalence"` the items are pooled, so every group's
# slice uses the one measurement model.
.absolute_fit_grouped <- function(object, info, group_gamma = NULL) {
  mm <- object$mm
  if (.is_group_layout(object)) {
    J      <- .group_layout_dims(mm)[["J"]]
    Q      <- .group_layout_dims(mm)[["Q"]]
    slices <- .group_block_slices(object)
  } else {
    X   <- object$data
    J   <- ncol(X)
    g   <- as.integer(object$group_info$factor)
    lvl <- levels(object$group_info$factor)
    Q   <- length(lvl)
    w   <- object$sample_weights %||% rep(1, nrow(X))
    slices <- lapply(seq_len(Q), function(q) {
      rows <- which(g == q)
      list(X = X[rows, , drop = FALSE], w = w[rows], mm = mm, label = lvl[q])
    })
  }
  levels_per_col <- .longitudinal_col_levels(slices[[1L]]$mm, J)
  if (is.null(levels_per_col)) {
    message("Absolute fit requires categorical indicators throughout: there ",
            "is no response-pattern contingency table to compare against ",
            "once an indicator is continuous. See `bivariate_residuals()` ",
            "for a local diagnostic that is defined for continuous ",
            "indicators, or `blrt()` for a global test that does not need ",
            "one.")
    return(NULL)
  }
  W <- prod(levels_per_col)

  # The guard `.saturated_mar()` applies per call is sized for one group's own
  # table; the total cost here is Q such calls, so check the multiple-group
  # total up front rather than discovering it partway through the loop.
  n_patterns_g <- vapply(slices, function(s) nrow(unique(is.na(s$X))), integer(1))
  if (Q * W > 1e5 || Q * W * max(n_patterns_g) > 2e7) {
    message("Absolute fit needs the full crossing of categories, repeated ",
            "for each of the ", Q, " groups (", W, " cells per group, ",
            Q * W, " in total), which is too large to enumerate. Compare ",
            "models with BIC or a likelihood-ratio test instead.")
    return(NULL)
  }

  gamma <- .marginal_class_weights(object)
  p     <- info$n_params
  any_missing <- FALSE
  totals <- list(g2_model = 0, x2_model = 0, cr_model = 0, di_model = 0,
                 g2_sat = 0, x2_sat = 0, cr_sat = 0, s_terms = 0L,
                 n_patterns = 0L, ll_sat = 0)
  by_group <- vector("list", Q)

  for (q in seq_len(Q)) {
    s     <- slices[[q]]
    items <- .fit_item_probs(s$mm, J, colnames(s$X))
    if (anyNA(s$X)) any_missing <- TRUE

    sat <- .saturated_mar(s$X, lapply(items, `[[`, "categories"), s$w)
    if (is.null(sat)) {
      message("Absolute fit needs the full crossing of categories (", W,
              " cells) for group '", s$label, "', which is too large to ",
              "enumerate. Compare models with BIC or a likelihood-ratio ",
              "test instead.")
      return(NULL)
    }
    gamma_q <- if (is.null(group_gamma)) gamma else as.vector(group_gamma[q, ])
    st <- .mar_partition_stats(s$X, items, gamma_q, sat, s$w)

    # st$n_patterns counts distinct MISSINGNESS patterns (the MCAR partition),
    # not distinct observed response patterns -- with no missing data that is
    # always 1 regardless of how many response patterns actually occurred, so
    # it is the wrong number for the sparsity note the print method gives.
    # Count response patterns directly, the way the ungrouped fast path does.
    n_resp_patterns <- length(unique(.row_codes(s$X)))

    by_group[[q]] <- data.frame(
      group = s$label, g2 = st$g2_model - st$g2_sat,
      x2 = st$x2_model - st$x2_sat, cressie_read = st$cr_model - st$cr_sat,
      n_patterns = n_resp_patterns, stringsAsFactors = FALSE)

    totals$g2_model   <- totals$g2_model + st$g2_model
    totals$x2_model   <- totals$x2_model + st$x2_model
    totals$cr_model   <- totals$cr_model + st$cr_model
    totals$di_model   <- totals$di_model + st$di_model * 2 * sum(s$w)
    totals$g2_sat     <- totals$g2_sat + st$g2_sat
    totals$x2_sat     <- totals$x2_sat + st$x2_sat
    totals$cr_sat     <- totals$cr_sat + st$cr_sat
    totals$s_terms    <- totals$s_terms + st$s_terms
    totals$n_patterns <- totals$n_patterns + n_resp_patterns
    totals$ll_sat     <- totals$ll_sat + sat$ll
  }

  N       <- sum(info$weights)
  df_mar  <- Q * (W - 1L) - p
  g2      <- totals$g2_model - totals$g2_sat
  x2      <- totals$x2_model - totals$x2_sat
  cr      <- totals$cr_model - totals$cr_sat

  p_of <- function(stat, df)
    if (df > 0) stats::pchisq(stat, df, lower.tail = FALSE) else NA_real_

  out <- list(g2 = g2, x2 = x2, cressie_read = cr, df = df_mar,
             p_value = p_of(g2, df_mar), p_value_x2 = p_of(x2, df_mar),
             p_value_cressie_read = p_of(cr, df_mar),
             dissimilarity = totals$di_model / (2 * N),
             n_cells = Q * W, n_patterns = totals$n_patterns, n_params = p,
             label = info$label, n_groups = Q,
             by_group = do.call(rbind, by_group))

  # The MCAR sub-block is only meaningful, and only shown, when some group
  # actually has missing values -- otherwise every group's saturated
  # contribution is ~0 (one pattern, "everything observed") and the block
  # would just repeat the headline numbers under a misleading banner.
  if (any_missing) {
    df_mcar <- totals$s_terms - p
    out$g2_mcar             <- totals$g2_model
    out$x2_mcar             <- totals$x2_model
    out$cressie_read_mcar   <- totals$cr_model
    out$df_mcar             <- df_mcar
    out$p_value_mcar        <- p_of(totals$g2_model, df_mcar)
    out$ll_sat              <- totals$ll_sat
    out$mar                 <- TRUE
  }

  structure(out, class = "absolute_fit")
}

#' @export
print.absolute_fit <- function(x, ...) {
  cat("=========================================================\n")
  cat("                  ABSOLUTE FIT                           \n")
  cat("=========================================================\n")
  if (!is.null(x$n_groups))
    cat(sprintf(paste0(
      "Multiple-group fit: %d groups of %d cells, one table per group,\n",
      "summed (per group in `$by_group`).\n"),
      x$n_groups, x$n_cells / x$n_groups))
  if (isTRUE(x$mar))
    cat("Missing data: statistics computed under MAR, by comparing\n",
        "the model to a saturated baseline on the same partition\n",
        "of the data by missingness pattern. See `mcar_test()` to\n",
        "test the missingness mechanism itself.\n\n")
  cat(sprintf("Table: %d cells, %d observed response patterns\n",
              x$n_cells, x$n_patterns))
  cat(sprintf("Free parameters: %d   df: %d\n\n", x$n_params, x$df))
  bt <- x$boot
  fmt_p <- function(p) if (is.na(p)) "--" else sprintf("%.4f", p)
  fmt_b <- function(p) if (is.null(bt) || is.na(p)) "--" else
    .blrt_p_format(p, bt$n_draws)
  cat(sprintf("%-16s %12s %10s%s\n", "Statistic", "Value", "p-value",
              if (is.null(bt)) "" else sprintf(" %10s", "Boot p")))
  cat(paste0(rep("-", if (is.null(bt)) 40 else 51), collapse = ""), "\n")
  row <- function(lab, v, p, pb)
    cat(sprintf("%-16s %12.4f %10s%s\n", lab, v, p,
                if (is.null(bt)) "" else sprintf(" %10s", fmt_b(pb))))
  row("L-squared", x$g2, fmt_p(x$p_value), bt$p_value)
  row("X-squared", x$x2, fmt_p(x$p_value_x2), bt$p_value_x2)
  row("Cressie-Read", x$cressie_read, fmt_p(x$p_value_cressie_read),
      bt$p_value_cressie_read)
  if (!is.null(x$dissimilarity))
    row("Dissimilarity", x$dissimilarity, "", bt$p_value_dissimilarity)
  cat("=========================================================\n")
  if (!is.null(bt))
    cat(sprintf("Boot p: share of %d draws from the fitted model at least as large%s%s.\n",
                bt$n_draws,
                if (bt$n_draws < bt$n_requested)
                  sprintf(" (%d of %d requested)", bt$n_draws, bt$n_requested)
                else "",
                if (isTRUE(bt$n_reused > 0L))
                  sprintf(", %d reused from the BLRT", bt$n_reused) else ""))
  if (isTRUE(x$mar))
    cat(sprintf(
      "Model tested jointly with MCAR: L2 %.4f  X2 %.4f  CR %.4f  df %d\n",
      x$g2_mcar, x$x2_mcar, x$cressie_read_mcar, x$df_mcar))
  else if (x$n_patterns < x$n_cells / 2 && is.null(bt))
    cat("Note: the table is sparse, so the chi-square p-values are\n",
        "unreliable. absolute_fit(fit, bootstrap = TRUE) gives\n",
        "p-values that do not rely on them.\n")
  invisible(x)
}

#' Test Whether Data Are Missing Completely at Random
#'
#' @description
#' Could the missing answers be missing purely by chance? `mcar_test()` tests
#' whether the pattern of missing values could plausibly be unrelated to the
#' data (missing completely at random, MCAR), rather than depending on it.
#' This is a question about the missingness itself, separate from whether the
#' fitted model fits, and one a reviewer sometimes wants answered on its own.
#' [`absolute_fit()`] already assesses the model under the weaker
#' missing-at-random (MAR) assumption.
#'
#' The test compares the observed response frequencies, partitioned by which
#' items each case answered, against a saturated model fit to that same
#' partition. It does not depend on the mixture model fitting well: the
#' statistic is the difference between [`absolute_fit()`]'s statistic under
#' MCAR and its statistic under MAR, so the model's own log-likelihood cancels
#' out of it, and what remains is a statement about the missingness pattern,
#' not about the number of classes.
#'
#' @param object A model fitted by [`fit_mixture()`], with categorical
#'   indicators and at least one missing value.
#' @return An object of class `mcar_test`, printed as a short report: a list
#'   with `stat`, `df` and `p_value`. `NULL` (with a message) when the data
#'   are complete, since there is then nothing to test.
#' @section Reading the result:
#' A small `p_value` says the missingness is **not** missing completely at
#' random -- whether a value is missing depends on the data in some way. That
#' is a common and often unsurprising finding (people who skip a question
#' about drug use are not a random subset of respondents), and it does **not**
#' by itself mean the weaker, more common missing-at-random assumption fails
#' too; nothing here tests that. It also says nothing about whether the
#' mixture model itself fits; that question belongs to [`absolute_fit()`].
#' @seealso [`absolute_fit()`], whose missing-data branch this function
#'   reuses.
#' @examples
#' set.seed(1)
#' X <- matrix(rbinom(600, 1, 0.5), ncol = 6)
#' X[sample(length(X), 30)] <- NA
#' fit <- fit_mixture(X, n_classes = 2, measurement = "binary")
#' mcar_test(fit)
#' @export
mcar_test <- function(object) {
  info <- .nested_fit_info(object)
  X    <- info$data
  if (is.null(X) || !anyNA(X)) {
    message("The data are complete: there is no missingness to test.")
    return(NULL)
  }

  af <- absolute_fit(object)
  if (is.null(af) || !isTRUE(af$mar)) return(NULL)

  stat <- af$g2_mcar - af$g2
  df   <- af$df_mcar - af$df
  p    <- if (df > 0) stats::pchisq(stat, df, lower.tail = FALSE) else NA_real_

  structure(list(stat = stat, df = df, p_value = p), class = "mcar_test")
}

#' @export
print.mcar_test <- function(x, ...) {
  cat("=========================================================\n")
  cat("               MISSING COMPLETELY AT RANDOM              \n")
  cat("=========================================================\n")
  cat(sprintf("Chi-square: %.4f   df: %d   p-value: %s\n", x$stat, x$df,
              if (is.na(x$p_value)) "--" else sprintf("%.4f", x$p_value)))
  cat("=========================================================\n")
  if (!is.na(x$p_value) && x$p_value < 0.05)
    cat("Rejected: the missingness depends on the data in some way.\n",
        "This says nothing about whether MAR holds, and nothing about\n",
        "whether the mixture model itself fits.\n")
  invisible(x)
}

# ------------------------------------------------------------------------------
# Bivariate residuals
# ------------------------------------------------------------------------------

#' Bivariate Residuals
#'
#' @description
#' Which pairs of items do the classes fail to explain? A latent class model
#' assumes that, inside a class, the items are unrelated (local
#' independence). `bivariate_residuals()` checks that pair by pair: for each
#' pair of categorical indicators it compares the observed two-way table with
#' the table the model implies, as a Pearson chi-square divided by its degrees
#' of freedom \eqn{(R_a - 1)(R_b - 1)}{(R_a - 1)(R_b - 1)}. If the model were
#' true, a bivariate residual should not be substantially larger than 1.
#'
#' Where [`absolute_fit()`] says whether the model fits, this says *where* it
#' fails: a large value flags the specific pair of items whose association the
#' latent classes do not reproduce. This is the classic local-dependence
#' diagnostic (Oberski et al., 2013), and what the usual referee question
#' about local dependence asks for.
#'
#' @details
#' Use `n_reps = 100` or more before drawing any conclusion from the size of
#' a residual: the plain number has no trustworthy reference value (see "How
#' much to trust it"). A pair the bootstrap flags can be given its own
#' association inside the classes with `residual_associations` in
#' [fit_mixture()].
#'
#' Unlike the absolute-fit statistics, bivariate residuals do not require the
#' full response-pattern table and so remain usable with many indicators: the
#' model-implied two-way margin follows in closed form from conditional
#' independence,
#' \eqn{P(y_a = r, y_b = s) = \sum_k \gamma_k\, p_a(r|k)\, p_b(s|k)}{P(y_a = r, y_b = s) = sum_k gamma_k p_a(r|k) p_b(s|k)}.
#'
#' The function covers categorical indicators, plain continuous indicators
#' and mixture regressions with an `id`, each with its own statistic (the
#' sections below). A fit with covariates of class membership has no single
#' model-implied two-way table, so it returns `NULL` with a message: refit
#' the measurement model on its own, or use `n_steps = 3`.
#'
#' @section How much to trust it:
#' The chi-square reference for this statistic does not work, and the evidence
#' is blunt. Over the eight null conditions of Oberski et al. (2013, Table 1)
#' -- loadings of .5 and .8 crossed with n of 200, 500, 1000 and 5000, 200
#' samples each -- a bivariate residual referred to chi-square rejected at a
#' nominal 5 percent level in **zero of 200 samples in every one of the
#' eight**. Its empirical mean ran between 0.25 and 0.36 against the 1 that a
#' \eqn{\chi^2_1}{chi-square(1)} has, and its variance between 0.1 and 0.2
#' against 2. Three consequences follow, and all three matter more than the
#' usual hedging suggests:
#'
#' \itemize{
#'   \item **A low bivariate residual is not evidence of good fit.** A statistic
#'     that never rejects when the model is true also has nothing to say when it
#'     is. This is the authors' own closing point.
#'   \item **The ranking is weaker than it looks.** In their Figure 1 the naive
#'     bivariate residual has uniformly the lowest power of the three methods
#'     compared. It is adequate only against a residual correlation of about
#'     -0.4; it needs n of 5000 or more for correlations of
#'     \eqn{\pm 0.2}{+/- 0.2} and -0.2, and it almost never detects
#'     \eqn{\pm 0.05}{+/- 0.05}. All three methods lose power as the loadings
#'     grow, so well-separated classes hide local dependence rather than
#'     expose it.
#'   \item **With missing data a large value is ambiguous.** Under MAR the
#'     observed side of any residual statistic carries selection bias
#'     (Asparouhov & Muthen, 2015), so a large residual may be reporting the
#'     missingness mechanism rather than local dependence.
#' }
#'
#' `n_reps` replaces the broken reference distribution with a parametric
#' bootstrap, which in the same simulation held between 0.020 and 0.085
#' against a nominal 0.05. `100` draws give a Monte Carlo standard error of
#' about 0.022 at \eqn{p = 0.05}{p = 0.05}, which is adequate for flagging a
#' pair; `500`, the number Oberski et al. used, is the publication-grade
#' setting. Each replicate is fitted with the fitted model's own prior
#' strengths and, for a model with `residual_associations`, its pairs, so a
#' modelled pair is re-estimated in every replicate and scored from its joint
#' table there too. Replicates are refit without the final refinement step,
#' since a replicate needs a residual rather than polished estimates.
#'
#' The statistic bootstrapped is the one this function computes,
#' \eqn{\chi^2}{chi-square} divided by its degrees of freedom, and not a raw
#' Pearson \eqn{\chi^2}{chi-square}. For binary items the degrees of freedom
#' are 1 and the two coincide; for polytomous items they do not, so do not
#' compare the number printed here against a raw chi-square table. The
#' bootstrap is applied to whatever statistic is computed, so it is
#' calibrated either way.
#'
#' The name "bivariate residual" is used for more than one statistic. The one
#' computed here compares the pair's observed two-way table with the table the
#' model implies (the Pearson form Oberski, van Kollenburg and Vermunt, 2013,
#' evaluate). A score-type (Lagrange multiplier) statistic for freeing the
#' pair's association is a different quantity: it adjusts for the model's
#' other parameters and, for two ordinal items, tests a single
#' linear-by-linear association. It usually gives a different value,
#' sometimes a much larger one. Neither is wrong, but the two cannot be
#' compared value for value, and a p-value or cut-off taken from one does not
#' apply to the other.
#'
#' @section Missing data:
#' With missing data each pair is computed on the cases observing both items,
#' and the expected counts are evaluated at those cases' own posterior class
#' membership rather than at the class proportions for the whole sample. This
#' matters whenever the two subsets differ -- an item that is missing more
#' often for one class than another otherwise makes an unrelated pair of items
#' look locally dependent, when what actually happened is that missingness
#' changed who is left in the comparison. This is a pairwise-complete
#' statistic rather than a full-information one, so still read it as
#' descriptive when missingness is heavy.
#'
#' Each bootstrap replicate is blanked out in the same cells as the real
#' data, so a p-value from missing data is exact when the data are missing
#' completely at random and an approximation otherwise -- the replicate's
#' missingness cannot reproduce a dependence on class or response that the
#' real gaps might carry.
#'
#' @section Multiple-group fits:
#' For a `group_effects = "measurement"` fit, each pair's residual is the sum
#' of that pair's own chi-square in every group, divided by the number of
#' groups contributing a value times \eqn{(R_a - 1)(R_b - 1)}{(R_a - 1)(R_b - 1)}
#' -- the group analogue of what [`absolute_fit()`] does for the global
#' statistic. Every group's own matrix, in the item's own names, is attached
#' as `attr(x, "by_group")`. Bootstrap calibration (`n_reps`) is not available
#' for this case, nor for a multiple-group model with `residual_associations`;
#' the uncalibrated residuals are returned with a message saying so.
#'
#' @section Continuous indicators:
#' For a plain continuous (Gaussian) measurement model with no missing data, a
#' different statistic is returned instead: for each item pair and class, the
#' modification index (Sorbom, 1989) for freeing the within-class residual
#' covariance of that pair, with its variance adjusted for the model's other
#' parameters, following Oberski, van Kollenburg and Vermunt (2013). It is
#' computed separately in each class, because a residual dependence can run
#' in opposite directions in different classes and a pooled statistic would
#' average it away. `n_reps` is ignored here, because the modification index
#' already follows its nominal chi-square distribution.
#'
#' The unadjusted bivariate residual, which ignores the model's other
#' parameters, is a different statistic and does not agree numerically; the
#' modification index is preferred here on the evidence of Oberski et al.'s
#' simulation, in which the unadjusted bivariate residual referred to
#' chi-square gave below-nominal size and inadequate power, while the
#' modification index reproduced its nominal distribution and was the more
#' powerful of the two adequate methods. Detection is reliable only when the
#' offending effects are few and the measurement model is strong (Janssen,
#' van Laar, de Rooij, Kuha & Bakk, 2019); unmodelled within-class dependence
#' is worth taking seriously mainly because it can manufacture spurious
#' classes (Bauer & Curran, 2004).
#'
#' @section Mixture regressions:
#' For a [`fit_mixture_regression()`] fit with an `id`, five statistics are
#' returned per outcome instead, each asking whether something the classes
#' were meant to explain is left over. **Case**: do people still differ from
#' each other beyond their class? (the person treated as a category).
#' **Pairs**: are two records of the same person more alike than their class
#' predicts? (Nagelkerke, Oberski & Vermunt, 2016). **Time**: does the
#' occasion (the record's position in the person's rows, missing outcome
#' values included) still shift the outcome? **Lag1** and **Lag2**: are
#' records one or two positions apart more alike than their class predicts?
#'
#' Case and Pairs weight each person's classes by the posterior; Time and the
#' lags by the prior class probabilities. For a categorical (binary or
#' nominal) outcome each is a Pearson chi-square divided by its degrees of
#' freedom, the expected table adjusted to the observed margins. For a
#' continuous or count outcome Case and Time are between-group variances of
#' the residuals relative to the outcome's variance, and Pairs and the lags
#' squared differences between the observed and the model-implied
#' correlation. For an ordinal outcome each observed table is first smoothed
#' so that higher categories go with a column (a person, an occasion) or with
#' the other record in one direction only, the categories scored by their
#' codes; the Pearson chi-square then counts one parameter per column, or one
#' for a table of the outcome against itself. The smoothing runs ten fixed
#' cycles, which keeps the statistic finite for a person whose records all
#' sit in an extreme category. Fits with sampling weights are not covered.
#'
#' @param object A model fitted by [`fit_mixture()`] or [`fit_rmlca()`] with
#'   categorical indicators, or with a plain continuous measurement model, or
#'   by [`fit_mixture_regression()`] with an `id`.
#' @param n_reps Number of parametric bootstrap draws used to calibrate the
#'   residuals. The default, `0`, computes the residuals alone, which is
#'   cheap but uncalibrated; `100` is the working value and `500` the
#'   publication-grade one. Ignored for a continuous measurement model. See
#'   "How much to trust it".
#' @param n_init_boot Random starts per bootstrap draw. Default `10`.
#' @param n_cores Number of processes to spread the bootstrap draws over.
#'   Default `1`, or `options(mixtureEM.n_cores = )` where set; an argument
#'   given here overrides the option.
#' @param verbose Report bootstrap progress.
#' @return For categorical indicators, an object of class
#'   `bivariate_residuals`: a lower-triangular indicator-by-indicator matrix,
#'   `NA` on and above the diagonal. When `n_reps > 0` a matrix of bootstrap
#'   p-values, laid out the same way, is attached as the `"p"` attribute and
#'   printed beside each residual. The sum of all pairwise residuals is
#'   attached as the `"total"` attribute and printed as "Total BVR", a single
#'   headline number for how much local dependence the model as a whole is
#'   carrying. For a multiple-group measurement fit, `"n_groups"` and
#'   `"by_group"` (a named list of each group's own matrix) are attached as
#'   well.
#'
#'   For a continuous measurement model, an object of class
#'   `bivariate_residuals_gaussian` holding the modification index and
#'   expected parameter change per pair per class, the model-implied residual
#'   covariance and correlation, and a count of pairs where the information
#'   matrix had to be approximated from the scores.
#'
#'   For a mixture regression, an object of class `bivariate_residuals_long`:
#'   a data frame with one row per outcome and columns `Case`, `Pairs`,
#'   `Time`, `Lag1` and `Lag2` (`NA` where a statistic has no data, such as
#'   Lag2 with two records per person).
#'
#'   `NULL` (with a message) when none of these applies.
#' @seealso [`absolute_fit()`], [`classification_table()`].
#' @examples
#' set.seed(1)
#' X <- matrix(rbinom(600, 1, 0.5), ncol = 6)
#' fit <- fit_mixture(X, n_classes = 2, measurement = "binary")
#' bivariate_residuals(fit)   # one value per pair of items; near 1 or below
#'
#' \dontrun{
#' # Calibrated: a bootstrap p-value beside each residual.
#' bivariate_residuals(fit, n_reps = 100)
#' }
#'
#' @references
#' Oberski, D. L., van Kollenburg, G. H., & Vermunt, J. K. (2013). A Monte
#' Carlo evaluation of three methods to detect local dependence in binary
#' data latent class models. \emph{Advances in Data Analysis and
#' Classification}, \emph{7}(3), 267-279. \doi{10.1007/s11634-013-0146-2}
#'
#' Sorbom, D. (1989). Model modification. \emph{Psychometrika}, \emph{54},
#' 371-384.
#'
#' Janssen, J. H. M., van Laar, S., de Rooij, M., Kuha, J., & Bakk, Z. (2019).
#' The detection of local dependence in the presence of one continuous latent
#' variable: A comparison of different statistics. \emph{Structural Equation
#' Modeling}, \emph{26}(2), 280-290.
#'
#' Bauer, D. J., & Curran, P. J. (2004). The integration of continuous and
#' discrete latent variable models: Potential problems and promising
#' opportunities. \emph{Psychological Methods}, \emph{9}(1), 3-29.
#'
#' van Kollenburg, G. H., Mulder, J., & Vermunt, J. K. (2015). Assessing model
#' fit in latent class analysis when asymptotics do not hold.
#' \emph{Methodology}, \emph{11}(2), 65-79.
#'
#' Nagelkerke, E., Oberski, D. L., & Vermunt, J. K. (2016). Goodness-of-fit
#' of multilevel latent class models for categorical data.
#' \emph{Sociological Methodology}, \emph{46}(1), 252-282.
#' \doi{10.1177/0081175015581379}
#'
#' Asparouhov, T., & Muthen, B. (2015). Residual associations in latent class
#' and latent transition analysis. \emph{Structural Equation Modeling},
#' \emph{22}(2), 169-177.
#' @export
bivariate_residuals <- function(object, n_reps = 0, n_init_boot = 10,
                                n_cores = .default_n_cores(),
                                verbose = FALSE) {
  n_reps <- as.integer(n_reps)
  if (is.na(n_reps) || n_reps < 0L)
    stop("`n_reps` must be a non-negative number of bootstrap draws.",
         call. = FALSE)

  if (inherits(object, "mixture_regression")) {
    if (n_reps > 0L)
      message("`n_reps` is ignored for a mixture regression.")
    return(.mr_bivariate_residuals(object))
  }
  if (inherits(object, "lta_model")) {
    message("Bivariate residuals are not available for latent transition ",
            "models: the two-way margin of a pair of items at different ",
            "occasions runs through the transition matrices rather than a ",
            "single class distribution. Use `fit_rmlca()` for a ",
            "repeated-measures model whose residuals are defined.")
    return(NULL)
  }
  if (!inherits(object, "mixture_model"))
    stop("`object` must be a fitted mixture model.", call. = FALSE)

  X <- object$data
  if (is.null(X)) {
    message("The fitted object does not retain its data.")
    return(NULL)
  }
  gamma <- .marginal_class_weights(object)
  if (is.null(gamma)) {
    message("Bivariate residuals are not defined once covariates enter the ",
            "model: class membership is case-specific, so there is no single ",
            "model-implied two-way table. Refit the measurement model on its ",
            "own, or use `n_steps = 3`.")
    return(NULL)
  }

  if (.is_group_layout(object)) {
    if (n_reps > 0L)
      message("`n_reps` bootstrap calibration is not yet available for a ",
              "multiple-group measurement model; returning the ",
              "uncalibrated residuals.")
    return(.bivariate_residuals_grouped(object))
  }

  items <- .fit_item_probs(object$mm, ncol(X), colnames(X))
  if (is.null(items)) {
    if (identical(class(object$mm)[1], "gaussian_diag") ||
        .is_lpa_cov(object$mm)) {
      # The continuous branch returns a modification index, which already has a
      # usable reference distribution and needs no bootstrap.
      if (n_reps > 0L)
        message("`n_reps` is ignored for a continuous measurement model: the ",
                "modification index returned there reproduces its nominal ",
                "chi-square distribution, which is the reason the bootstrap ",
                "exists for the categorical statistic.")
      return(.bivariate_mi_gaussian(object))
    }
    message("Bivariate residuals require categorical indicators throughout, ",
            "or a plain continuous (Gaussian) measurement model with no ",
            "missing data, mixing with categorical items, or repeated-",
            "measures / growth structure.")
    return(NULL)
  }

  resp <- exp(object$log_resp)
  # Linked items (R/categorical_associations.R): two items of one component
  # are expected from their joint table, not the product of their margins.
  # Each bootstrap replicate is refitted with the same pairs and scored the
  # same way, from its own fit's joint tables.
  if (.is_cat_assoc(object$mm) && !is.null(object$mm$ca_group) && n_reps > 0L) {
    message("`n_reps` bootstrap calibration is not yet available for a ",
            "multiple-group model with `residual_associations`; returning ",
            "the uncalibrated residuals.")
    n_reps <- 0L
  }
  bvr <- .bvr_matrix(items, X, object$sample_weights, resp, .bvr_joint(object$mm))
  if (.is_cat_assoc(object$mm))
    attr(bvr, "freed") <- matrix(colnames(X)[object$mm$ca_pairs], ncol = 2L)
  # A single-type categorical model can free the pair in fit_mixture().
  if (.is_cat_assoc(object$mm) ||
      class(object$mm)[1] %in% c("bernoulli", "bernoulli_nan", "multinoulli",
                                 "multinoulli_nan", "ordinal", "ordinal_nan"))
    attr(bvr, "remedy") <- "residual_associations"

  if (n_reps > 0L)
    attr(bvr, "p") <- .bvr_bootstrap(object, bvr, n_reps, n_init_boot, verbose,
                                     n_cores = n_cores)

  attr(bvr, "total") <- sum(bvr, na.rm = TRUE)
  class(bvr) <- c("bivariate_residuals", "matrix", "array")
  bvr
}

# The joint within-class table of a pair whose items are linked in the model
# (R/categorical_associations.R), as a function of the two item indices; NULL
# for a pair or a model without one, which is then the product of margins.
.bvr_joint <- function(mm) {
  if (!.is_cat_assoc(mm)) return(NULL)
  function(a, b) if (mm$item_comp[a] == mm$item_comp[b]) .ca_pair_probs(mm, a, b)
}

# The residual matrix itself, given the pieces the caller has already resolved.
# Split out of bivariate_residuals() so that a bootstrap replicate is scored by
# exactly the same code as the observed data rather than by a copy of it.
#
# resp: n x K posterior class probabilities. The expected two-way margin is
# evaluated at the posterior composition of the cases actually retained for
# each pair, not at the marginal class weights gamma -- the two agree only
# when the retained subset is the whole sample, i.e. when neither item has
# missing data.
.bvr_matrix <- function(items, X, w, resp, joint = NULL) {
  J   <- length(items)
  nms <- vapply(items, `[[`, character(1), "name")
  bvr <- matrix(NA_real_, J, J, dimnames = list(nms, nms))

  for (b in seq_len(J)) for (a in seq_len(b - 1L)) {
    ia <- items[[a]]; ib <- items[[b]]
    keep <- !is.na(X[, a]) & !is.na(X[, b])
    if (!any(keep)) next

    # Observed weighted two-way table, laid out over the model's own category
    # codes so that a category no case happens to take still gets a cell.
    fa <- factor(X[keep, a], levels = ia$categories)
    fb <- factor(X[keep, b], levels = ib$categories)
    obs <- tapply(w[keep], list(fa, fb), sum)
    obs[is.na(obs)] <- 0

    # Model-implied margin over the retained cases: t(P_a) diag(gk) P_b, where
    # gk = sum_i w_i P(class = k | y_i) is the posterior-weighted class total
    # among cases with both items observed.
    gk <- colSums(resp[keep, , drop = FALSE] * w[keep])
    jt <- if (!is.null(joint)) joint(a, b)
    expected <- if (is.null(jt)) crossprod(ia$probs * gk, ib$probs) else
      Reduce(`+`, Map(`*`, jt, gk))

    # A cell the model calls impossible contributes nothing if no case took it,
    # and an infinite chi-square if one did. Both are the right answer; what is
    # not is the NaN that 0/0 would otherwise put in place of the first, taking
    # the whole residual with it.
    zero <- expected == 0
    chisq <- sum((obs[!zero] - expected[!zero])^2 / expected[!zero]) +
      if (any(zero & obs > 0)) Inf else 0
    bvr[b, a] <- chisq / ((length(ia$categories) - 1L) *
                            (length(ib$categories) - 1L))
  }

  bvr
}

# Bivariate residuals for a group_blocks fit: each group's own pair-by-pair
# chi-square (`.bvr_matrix()` on that group's own slice, own item
# probabilities, and its own cases' posteriors), summed across groups the
# same way `.absolute_fit_grouped()` sums G^2 -- the divisor grows with the
# number of groups actually contributing a value for that pair (ordinarily
# every group, but a pair neither item of which any case in some group
# observed is possible under heavy missingness). This gives one J x J matrix
# in the item's own names, not the J*Q one `.fit_item_probs()` would build
# from the padded block layout, with the per-group matrices attached
# separately for the "where does it come from" question.
.bivariate_residuals_grouped <- function(object) {
  mm <- object$mm
  J  <- .group_layout_dims(mm)[["J"]]
  Q  <- .group_layout_dims(mm)[["Q"]]
  g  <- as.integer(object$group_info$factor)
  lvl <- levels(object$group_info$factor)

  slices <- .group_block_slices(object)
  resp_all <- exp(object$log_resp)

  items1  <- .fit_item_probs(slices[[1L]]$mm, J, colnames(slices[[1L]]$X))
  nms     <- vapply(items1, `[[`, character(1), "name")
  df_pair <- outer(vapply(items1, function(it) length(it$categories) - 1L, integer(1)),
                   vapply(items1, function(it) length(it$categories) - 1L, integer(1)))

  chisq_total <- matrix(0, J, J)
  n_contrib   <- matrix(0L, J, J)
  by_group    <- vector("list", Q)
  names(by_group) <- lvl

  for (q in seq_len(Q)) {
    s     <- slices[[q]]
    items <- .fit_item_probs(s$mm, J, colnames(s$X))
    rows  <- which(g == q)
    bvr_q <- .bvr_matrix(items, s$X, s$w, resp_all[rows, , drop = FALSE])
    dimnames(bvr_q) <- list(nms, nms)
    by_group[[q]] <- bvr_q

    ok <- !is.na(bvr_q)
    chisq_total[ok] <- chisq_total[ok] + bvr_q[ok] * df_pair[ok]
    n_contrib[ok]    <- n_contrib[ok] + 1L
  }

  bvr <- matrix(NA_real_, J, J, dimnames = list(nms, nms))
  ok  <- n_contrib > 0L
  bvr[ok] <- chisq_total[ok] / (n_contrib[ok] * df_pair[ok])

  attr(bvr, "total")    <- sum(bvr, na.rm = TRUE)
  attr(bvr, "n_groups") <- Q
  attr(bvr, "by_group") <- by_group
  class(bvr) <- c("bivariate_residuals", "matrix", "array")
  bvr
}

# Parametric bootstrap p-values for the residual matrix. The reference
# distribution is generated the way blrt() generates its own: draw class
# memberships from the fitted class weights, generate responses from the fitted
# measurement model, refit, and score the replicate. The classes of a replicate
# need no alignment to the classes of the observed fit -- the residual is a
# function of the two-way margins, which are invariant to relabelling the
# classes, so align_classes() would only cost time.
.bvr_bootstrap <- function(object, obs, n_reps, n_init_boot, verbose,
                          n_cores = 1L) {
  K <- object$n_components
  N <- nrow(object$data)
  J <- nrow(obs)

  ge <- matrix(0L, J, J)   # replicates at least as extreme as the observed
  ok <- matrix(0L, J, J)   # replicates that produced a residual at all

  if (verbose)
    message(sprintf("Bivariate residuals: %d bootstrap draws...", n_reps))

  # One seed per draw, fixed before any fitting, so the reference distribution
  # does not depend on `n_cores`.
  seeds <- sample.int(.Machine$integer.max, n_reps)

  one_rep <- function(i) {
    set.seed(seeds[i])
    classes <- sample(seq_len(K), size = N, replace = TRUE,
                      prob = object$weights)
    X_gen   <- generate_synthetic_data(object$mm, classes, N)
    colnames(X_gen) <- colnames(object$data)
    # Match the observed missingness pattern, cell for cell, so the replicate
    # is scored on data shaped the same way as the observed fit. Exact under
    # MCAR; under MAR or MNAR this only approximates the true reference
    # distribution, since the replicate's missingness carries none of the
    # dependence on class or response that generated the real gaps.
    X_gen[is.na(object$data)] <- NA

    # refine = FALSE: a replicate needs a residual, not polished estimates, and
    # the refinement is the expensive part.
    rep_fit <- try(do.call(fit_mixture_internal, c(list(
      X = X_gen, n_components = K,
      measurement = object$measurement_descriptor,
      n_init = n_init_boot, refine = FALSE,
      # Not the caller's `n_cores`: this body is what the workers run, so a
      # fit that spread its own restarts would nest one cluster in another.
      n_cores = 1L,
      # The fit's own prior strengths, so a plain-ML fit's residuals are
      # referred to plain-ML replicates.
      bayes_constants = object$bayes_constants), .refit_cat_args(object$mm))),
      silent = TRUE)
    if (inherits(rep_fit, "try-error")) return(NULL)

    items_r <- .fit_item_probs(rep_fit$mm, ncol(X_gen), colnames(X_gen))
    gamma_r <- .marginal_class_weights(rep_fit)
    if (is.null(items_r) || is.null(gamma_r)) return(NULL)

    .bvr_matrix(items_r, X_gen, rep_fit$sample_weights,
                exp(rep_fit$log_resp), .bvr_joint(rep_fit$mm))
  }

  draws <- if (n_cores > 1L) {
    .par_lapply(seq_len(n_reps), one_rep, n_cores = n_cores)
  } else {
    lapply(seq_len(n_reps), function(i) {
      b <- one_rep(i)
      if (verbose && (i %% max(1L, n_reps %/% 10L) == 0L))
        message(sprintf("  %d / %d draws complete", i, n_reps))
      b
    })
  }

  for (boot in draws) {
    if (is.null(boot)) next
    good <- !is.na(boot) & !is.na(obs)
    ok[good] <- ok[good] + 1L
    ge[good] <- ge[good] + (boot[good] >= obs[good])
  }

  p <- ifelse(ok > 0L, ge / ok, NA_real_)
  dimnames(p) <- dimnames(obs)
  p
}

#' @export
print.bivariate_residuals <- function(x, digits = 4, ...) {
  p <- attr(x, "p")
  m <- unclass(x)
  attr(m, "p") <- NULL
  J <- nrow(m)
  cat("=========================================================\n")
  cat("               BIVARIATE RESIDUALS                       \n")
  cat("=========================================================\n")
  cat("Pearson chi-square per item pair, divided by its df.\n")
  if (!is.null(attr(x, "n_groups")))
    cat(sprintf(paste0("Multiple-group fit: %d groups, summed per pair -- ",
                       "see `attr(x, \"by_group\")` for each group's own ",
                       "matrix.\n"),
               attr(x, "n_groups")))
  if (is.null(p)) {
    cat("Ranks which pairs strain the model. NOT a calibrated\n")
    cat("test: referred to chi-square this statistic almost\n")
    cat("never rejects, so a low value is not evidence of fit.\n")
    cat("Use n_reps for bootstrap p-values.\n\n")
  } else {
    cat("Bootstrap p-value in brackets (proportion of replicates\n")
    cat("at least as extreme). Small p flags local dependence.\n\n")
  }

  if (J < 2L) {
    cat("A single indicator: no pairs.\n")
    cat("=========================================================\n")
    return(invisible(x))
  }

  # Lower triangle only: the matrix is symmetric by
  # construction and the diagonal is not a residual.
  cell <- function(i, j) {
    v <- formatC(m[i, j], format = "f", digits = digits)
    if (is.null(p) || is.na(p[i, j])) v
    else sprintf("%s [%.2f]", v, p[i, j])
  }

  lab_w <- max(nchar(rownames(m)))
  col_w <- max(9L, max(nchar(colnames(m)[-J])) + 1L)
  if (!is.null(p)) col_w <- col_w + 7L   # room for the bracketed p-value
  cat(sprintf("%-*s", lab_w, ""))
  for (j in seq_len(J - 1L)) cat(sprintf("%*s", col_w, colnames(m)[j]))
  cat("\n")
  for (i in 2:J) {
    cat(sprintf("%-*s", lab_w, rownames(m)[i]))
    for (j in seq_len(i - 1L)) cat(sprintf("%*s", col_w, cell(i, j)))
    cat("\n")
  }

  worst <- which(m == max(m, na.rm = TRUE), arr.ind = TRUE)[1, ]
  cat(sprintf("\nLargest: %s x %s = %.4f\n",
              rownames(m)[worst[1]], colnames(m)[worst[2]],
              m[worst[1], worst[2]]))
  total <- attr(x, "total")
  if (!is.null(total)) cat(sprintf("Total BVR: %.4f\n", total))
  # The remedy, never applied for the user (Okkaoglu et al. 2026): name the
  # pair, say how to free it, and which pairs already are.
  fr <- attr(x, "freed")
  if (!is.null(fr))
    cat(sprintf("Modelled pairs: %s\n",
                paste(fr[, 1L], fr[, 2L], sep = "-", collapse = ", ")))
  if (identical(attr(x, "remedy"), "residual_associations") &&
      is.finite(m[worst[1], worst[2]]) && m[worst[1], worst[2]] > 1)
    cat(sprintf("To model the largest, refit with\n  residual_associations = c(\"%s\", \"%s\")\n",
                colnames(m)[worst[2]], rownames(m)[worst[1]]))
  cat("=========================================================\n")
  invisible(x)
}

#' Plot Bivariate Residuals as a Heat Table
#'
#' @description
#' The same lower triangle the print method shows, shaded so that the pairs
#' needing attention are visible at a glance rather than read off a table.
#'
#' The colour scale is anchored at 1, the value a residual should not much
#' exceed if the model is true, rather than at the largest residual present: a
#' scale stretched to fit the data would make a well-fitting model look exactly
#' like a badly fitting one. Cells at or below 1 are pale, cells above it
#' redden, and everything past `max_shade` shares the deepest colour so that a
#' single extreme pair cannot flatten the rest.
#'
#' @param x An object returned by [`bivariate_residuals()`].
#' @param max_shade Value at which the colour scale saturates.
#' @param main Plot title.
#' @param ... Ignored.
#' @return `x`, invisibly.
#' @examples
#' set.seed(1)
#' X <- matrix(rbinom(600, 1, 0.5), ncol = 6)
#' fit <- fit_mixture(X, n_classes = 2, measurement = "binary")
#' plot(bivariate_residuals(fit))
#' @export
plot.bivariate_residuals <- function(x, max_shade = 4, main = NULL, ...) {
  m <- unclass(x)
  J <- nrow(m)
  if (J < 2L) {
    message("A single indicator: no pairs to plot.")
    return(invisible(x))
  }

  op <- graphics::par(no.readonly = TRUE)
  on.exit(graphics::par(op), add = TRUE)
  graphics::par(mar = c(2, max(4, 0.55 * max(nchar(rownames(m))) + 1), 5, 2))

  # Drop the empty first column and last row so the triangle fills the panel.
  tri <- m[-1L, -J, drop = FALSE]
  nr  <- nrow(tri); nc <- ncol(tri)

  shades <- grDevices::colorRampPalette(c("#F7F7F7", "#FDDBC7", "#D6604D",
                                          "#67001F"))(64)
  # image() draws the first row at the bottom, so reverse to make the table
  # read in the same order as it prints; and clamp rather than rely on zlim,
  # which drops out-of-range cells entirely and would leave the worst pair in
  # the figure blank.
  shown <- pmin(tri, max_shade)
  graphics::image(seq_len(nc), seq_len(nr), t(shown[nr:1, , drop = FALSE]),
                  col = shades, zlim = c(0, max_shade), axes = FALSE,
                  xlab = "", ylab = "",
                  main = main %||% "Bivariate residuals")
  graphics::axis(3, at = seq_len(nc), labels = colnames(tri), tick = FALSE,
                 line = -0.5, cex.axis = 0.9)
  graphics::axis(2, at = seq_len(nr), labels = rev(rownames(tri)),
                 tick = FALSE, las = 1, line = -0.5, cex.axis = 0.9)

  for (i in seq_len(nr)) for (j in seq_len(nc)) {
    v <- tri[i, j]
    if (is.na(v)) next
    graphics::text(j, nr - i + 1, formatC(v, format = "f", digits = 2),
                   col = if (v > max_shade / 2) "white" else "grey20",
                   cex = 0.9)
  }
  graphics::box()
  graphics::mtext(sprintf("shaded from 0 to %g; values above 1 flag local dependence",
                          max_shade),
                  side = 1, line = 0.5, cex = 0.8, col = "grey35")
  invisible(x)
}

# ------------------------------------------------------------------------------
# Classification table
# ------------------------------------------------------------------------------

#' Classification Table and Classification Error
#'
#' @description
#' How many cases would be put in the wrong class if each were assigned to
#' its most likely class? `classification_table()` answers with the
#' classification error, and with the table behind it.
#'
#' The table cross-classifies the probabilistic class memberships against the
#' modal assignment, which is what quantifies the cost of treating a fitted
#' class as though it were an observed group. Entry \eqn{(k, m)} is
#' \eqn{\sum_{i:\,\mathrm{modal}(i) = m} w_i P(k \mid y_i)}{sum over cases i modally assigned to m of w_i P(k | y_i)}, so the rows sum to
#' the model-expected class sizes and the columns to the modal counts. The two
#' sets of totals disagree by exactly the amount modal assignment distorts the
#' class proportions.
#'
#' The classification error is \eqn{1 - \mathrm{trace}/N}{1 - trace / N}: the proportion of
#' cases the modal rule is expected to place in the wrong class. It is the
#' quantity that motivates the bias-adjusted 3-step estimators, since it is
#' the error those corrections exist to undo — see [`fit_mixture()`]'s
#' `n_steps` and `correction` arguments.
#'
#' @param object A model fitted by [`fit_mixture()`], or by [`fit_lta()`], in
#'   which case one table per occasion is returned.
#' @return An object of class `classification_table`: the K x K matrix, with
#'   the classification `error`, `n` and expected/modal class sizes attached as
#'   attributes. For a latent transition model, a list of such tables.
#' @seealso [`classification_diagnostics()`], which prints this alongside the
#'   average posterior probabilities; [`class_assignments()`] for the per-case
#'   assignment this table aggregates.
#' @examples
#' set.seed(1)
#' X <- matrix(rbinom(600, 1, 0.5), ncol = 6)
#' fit <- fit_mixture(X, n_classes = 2, measurement = "binary")
#' classification_table(fit)
#' @export
classification_table <- function(object) {
  if (inherits(object, "lta_model")) {
    tabs <- lapply(seq_len(object$longitudinal$n_times), function(t)
      .classification_table(object$gamma[[t]], object$weights_vec,
                            object$n_statuses))
    names(tabs) <- object$longitudinal$time_labels
    return(tabs)
  }
  if (!inherits(object, "mixture_model"))
    stop("`object` must be a fitted mixture model.", call. = FALSE)
  .classification_table(exp(object$log_resp), object$sample_weights,
                        object$n_components)
}

# resp: n x K posterior probabilities; w: case weights.
.classification_table <- function(resp, w, K) {
  modal <- max.col(resp, ties.method = "first")
  tab   <- matrix(0, K, K)
  for (m in seq_len(K)) {
    idx <- modal == m
    if (any(idx)) tab[, m] <- colSums(resp[idx, , drop = FALSE] * w[idx])
  }
  dimnames(tab) <- list(paste("Class", seq_len(K)),
                        paste("Modal", seq_len(K)))
  N <- sum(w)
  structure(tab, class = c("classification_table", "matrix", "array"),
            error = 1 - sum(diag(tab)) / N, n = N,
            expected_size = rowSums(tab), modal_size = colSums(tab))
}

#' @export
print.classification_table <- function(x, ...) {
  tab <- unclass(x)
  attr(tab, "error") <- attr(tab, "n") <- NULL
  attr(tab, "expected_size") <- attr(tab, "modal_size") <- NULL
  N <- attr(x, "n")

  cat("=========================================================\n")
  cat("               CLASSIFICATION TABLE                      \n")
  cat("=========================================================\n")
  cat("Rows: model-expected membership | Columns: modal assignment\n\n")
  full <- cbind(tab, Total = attr(x, "expected_size"))
  full <- rbind(full, Total = c(attr(x, "modal_size"), N))
  print(round(full, 4))
  cat(sprintf("\nClassification error: %.4f (%.2f%% of %.4g cases)\n",
              attr(x, "error"), 100 * attr(x, "error"), N))
  cat("=========================================================\n")
  invisible(x)
}
