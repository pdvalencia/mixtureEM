# ==============================================================================
# Residual covariances between continuous items in fit_lta() and fit_rmlca()
# ==============================================================================
#
# A latent profile transition model whose occasion model lets some pairs of
# items stay correlated within a status. A covariance inside one occasion
# links no two occasions, so the statuses still form a chain given the data
# and the forward-backward recursion is unchanged: each occasion's emission is
# the structured-normal one fit_mixture(residual_covariances =) already uses
# (R/lpa_covariances.R), with an identity design, no random effect and the
# pairs as the free cells of every status's covariance matrix. The pairs are
# named on the item base names and repeated at every occasion.
#
# Measurement invariance ties a status's whole covariance matrix and its
# means across the occasions (one stacked M-step, m_step.blocks()), or ties
# nothing; ties by item or by status are not offered here, since a pair
# links two items' parameters through one matrix.
#
# The prior is the matrix one (.sn_theta_prior()): alpha / K pseudo-cases per
# status at the items' marginal variances, one measurement equation per
# occasion, each centred on its own occasion's marginal variances; an
# invariant model's shared matrix carries all of them
# (.lta_cov_mean_marginal()). The diagonal model prices an invariant item the
# same way (.marginal_var_stacked(), R/gaussian.R), so a covariance model
# with no pair and the diagonal model carry one prior.

# What `fit_lta()`/`fit_rmlca()` were asked for, as the arguments the occasion
# model is built from, or NULL when no covariance was named. `refused` is a
# named logical vector of the settings this route does not carry.
.lta_cov_setup <- function(residual_covariances, covariances_equal,
                           measurement, item_names, refused, fn = "fit_lta",
                           unit = "status") {
  if (is.null(residual_covariances)) {
    if (!is.null(covariances_equal))
      stop("`covariances_equal` says how the residual covariances are shared ",
           sprintf("by the %ses; name them with `residual_covariances` first.",
                   unit), call. = FALSE)
    return(NULL)
  }
  if (!(is.character(measurement) && length(measurement) == 1L &&
        measurement %in% .lpa_cov_cont))
    stop("`residual_covariances` frees within-", unit, " covariances between ",
         "continuous items, so it needs `measurement = \"continuous\"`.",
         call. = FALSE)
  if (any(refused))
    stop(sprintf(paste0("`residual_covariances` is not available yet in ",
                        "`%s()` together with %s."), fn,
                 paste(names(refused)[refused], collapse = ", ")),
         call. = FALSE)
  pairs <- .lpa_residual_pairs(residual_covariances, item_names)
  # Each status's variances are its own in these models, so by the rule
  # fit_mixture() follows (the covariances shared as the variances are) the
  # default is one set of covariances per status.
  ce <- if (is.null(covariances_equal)) FALSE else {
    if (!is.logical(covariances_equal) || length(covariances_equal) != 1L ||
        is.na(covariances_equal))
      stop("`covariances_equal` must be TRUE or FALSE.", call. = FALSE)
    covariances_equal
  }
  D <- diag(length(item_names)); dimnames(D) <- list(item_names, item_names)
  list(items = item_names, pairs = pairs, covariances_equal = ce,
       args = list(design = D, random_effects = "none", residual = "occasion",
                   residual_equal = FALSE, theta_cov_equal = ce,
                   theta_pairs = pairs, theta_prior = TRUE))
}

# Invariance for a covariance fit: all of the items held equal or none of
# them, with no tie by status.
.lta_cov_check_invariance <- function(spec, J, fn = "fit_lta") {
  inv <- spec$invariant_items
  if (length(spec$status_groups) ||
      !(length(inv) == 0L || length(inv) == J))
    stop(sprintf(paste0("With `residual_covariances`, `%s()` holds every ",
                        "item equal across occasions or none: use ",
                        "`measurement_invariance = \"full\"` or \"none\". A ",
                        "pair links two items through one covariance matrix, ",
                        "so a tie by item or by status is not available."),
                 fn), call. = FALSE)
  invisible(TRUE)
}

# The invariant model's prior centre: each occasion's equation centred on
# that occasion's marginal variances, Bn of them on one shared matrix, which
# is one term of Bn times the mass at their average. Each occasion is its own
# measurement equation, priced on its own data exactly as a free occasion is,
# so holding the parameters equal changes the likelihood and not the prior's
# centre. Pooling the occasions into one column instead would add the spread
# of the occasion means to the centre.
.lta_cov_mean_marginal <- function(X, J, Bn, w = NULL)
  Reduce(`+`, lapply(seq_len(Bn), function(b) .marginal_var(
    .strip_block_prefix(X[, .time_block_cols(b, J), drop = FALSE]), w))) / Bn

# Centre and mass of each occasion model's prior (see the header): the
# occasions stacked with all their mass when the items are held equal, else
# each occasion on its own data.
.lta_cov_prior_fill <- function(mm, X, w) {
  J  <- mm$n_items
  Bn <- mm$n_blocks
  if (length(mm$invariant_items) == J && Bn > 1L) {
    s2 <- .lta_cov_mean_marginal(X, J, Bn, w)
    for (b in seq_len(Bn)) {
      mm$models[[b]]$theta_prior_s2    <- s2
      mm$models[[b]]$theta_prior_scale <- Bn
    }
  } else {
    for (b in seq_len(Bn)) {
      mm$models[[b]]$theta_prior_s2 <- .marginal_var(
        .strip_block_prefix(X[, .time_block_cols(b, J), drop = FALSE]), w)
      mm$models[[b]]$theta_prior_scale <- 1
    }
  }
  mm
}

# The occasion model's prior, as .em_blocks_family_log_prior() prices a
# `blocks` model: once for the shared matrix of an invariant model (its mass
# already counts the occasions), once per occasion otherwise.
.lta_cov_log_prior <- function(mm, X = NULL, wt = NULL) {
  J  <- mm$n_items
  inv <- length(mm$invariant_items) == J
  bs <- if (inv) 1L else seq_along(mm$models)
  # A centre not set on the sub-model (fit_rmlca()'s free occasions) is the
  # one its M-step uses: the block's own marginal variances.
  s2_of <- function(m, b) m$theta_prior_s2 %||% .marginal_var(
    .strip_block_prefix(X[, .time_block_cols(b, J), drop = FALSE]), wt)
  sum(vapply(bs, function(b) .sn_theta_log_prior(mm$models[[b]],
                                                 s2_of(mm$models[[b]], b)),
             numeric(1)))
}

# Whether the occasion model is the covariance one.
.lta_is_cov <- function(state)
  inherits(state$mm, "blocks") &&
  inherits(state$mm$models[[1]], "structured_normal")

# A status permutation applied to the structured-normal parameters: rows
# indexed by status move, a row shared by every status (equal covariances)
# stays.
.lta_cov_permute <- function(sub, ord) {
  K <- length(ord)
  for (nm in c("alpha", "theta", "theta_cov"))
    if (is.matrix(sub$parameters[[nm]]) && nrow(sub$parameters[[nm]]) == K)
      sub$parameters[[nm]] <- sub$parameters[[nm]][ord, , drop = FALSE]
  sub
}

# What an occasion model reports (.lpa_cov_report()), its rows named by the
# model's own word for a class.
.lta_cov_report <- function(sub, spec, unit = "Status") {
  rc <- .lpa_cov_report(sub, c(spec, list(variances_equal = FALSE)))
  rn <- paste(unit, seq_len(sub$n_components))
  for (nm in c("means", "variances", "covariances", "correlations"))
    rownames(rc[[nm]]) <- rn
  rc
}

# One line for print(): which pairs are free and how the statuses share them.
.lta_cov_line <- function(spec, unit = "status") {
  lab <- paste(spec$items[spec$pairs[, 1L]], spec$items[spec$pairs[, 2L]],
               sep = " with ")
  n <- length(lab)
  shown <- paste(utils::head(lab, 3L), collapse = ", ")
  if (n > 3L) shown <- paste0(shown, ", ...")
  sprintf("%d residual covariance%s, %s (%s)", n, if (n == 1L) "" else "s",
          if (isTRUE(spec$covariances_equal)) sprintf("equal across %ses", unit)
          else sprintf("%s-varying", unit), shown)
}
