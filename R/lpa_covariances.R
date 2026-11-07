# ==============================================================================
# Latent profile models with within-class residual covariances
# ==============================================================================
#
# The latent profile model holds a class's items independent: its covariance
# is diagonal. Masyn (2013) enumerates the class count under four within-class
# structures (Johnson, 2021, Table 2; Pastor, Barron, Miller & Davis, 2007):
#
#   Type 1  variances equal across classes, no covariances   (the default)
#   Type 2  variances class-varying, no covariances
#   Type 3  variances and covariances equal across classes
#   Type 4  variances and covariances class-varying
#
# plus the form most users mean by "correlated residuals": a few named pairs,
# everything else diagonal. Freeing a pair is the remedy for the within-class
# dependence the continuous score test names (R/local_dependence_continuous.R);
# the other remedy, another class, measurably miscounts the classes (Bowers &
# Culpepper, 2025; Asparouhov & Muthen, 2015).
#
# The model is the structured-normal emission (R/structured_normal.R) with an
# identity design and no random effect: the class means are its growth-factor
# means, Theta is the class's covariance, and the free residual covariances
# are Theta's free off-diagonal cells, shared by the classes or not. Missing
# items are handled by full-information ML, one Cholesky per pattern. The
# variance prior of the diagonal model is carried to the matrix
# (.sn_theta_prior()); a fit asking for no covariance never comes here.

# The pairs `spec` names, as a two-column matrix of column indices (smaller
# first, each pair once), or an error naming what could not be matched.
.lpa_residual_pairs <- function(spec, items) {
  J <- length(items)
  if (J < 2L)
    stop("Residual covariances need at least two indicators.", call. = FALSE)
  bad <- function(what)
    stop(sprintf(paste0("`residual_covariances` names %s. Give \"all\", a pair ",
                        "of indicator names such as c(\"%s\", \"%s\"), a string ",
                        "\"%s with %s\", or a list of pairs."),
                 what, items[1L], items[2L], items[1L], items[2L]),
         call. = FALSE)
  one <- function(s) {
    s <- as.character(s)
    if (length(s) == 1L) s <- trimws(strsplit(s, "\\s+with\\s+", perl = TRUE)[[1L]])
    if (length(s) != 2L) bad(paste(sQuote(s, FALSE), collapse = ", "))
    ij <- match(s, items)
    if (anyNA(ij)) bad(paste(sQuote(s[is.na(ij)], FALSE), collapse = " and "))
    if (ij[1L] == ij[2L]) bad(sprintf("%s with itself", sQuote(s[1L], FALSE)))
    sort(ij)
  }
  if (is.character(spec) && length(spec) == 1L && identical(tolower(spec), "all"))
    return(t(utils::combn(J, 2L)))
  # Two names with no "with" in either are one pair, even if one is misspelt,
  # so the error names the misspelt one.
  if (is.character(spec) && length(spec) == 2L &&
      !any(grepl("\\swith\\s", spec)))
    spec <- list(spec)
  if (is.character(spec)) spec <- as.list(spec)
  if (!is.list(spec) || !length(spec)) bad("nothing usable")
  P <- do.call(rbind, lapply(spec, one))
  P <- P[!duplicated(P), , drop = FALSE]
  P[order(P[, 1L], P[, 2L]), , drop = FALSE]
}

# Check what fit_mixture() was asked for and return what the emission needs.
.lpa_cov_cont <- c("continuous", "continuous_nan", "gaussian_diag",
                   "gaussian_diag_nan")

.lpa_cov_setup <- function(spec, covariances_equal, variances_equal,
                           measurement, indicators, unsupported) {
  # A mixed measurement model (a named list) frees covariances inside its one
  # continuous block, which becomes a structured-normal sub-model.
  mixed <- is.list(measurement)
  block <- NULL
  if (mixed) {
    cont <- which(names(measurement) %in% .lpa_cov_cont)
    if (length(cont) != 1L)
      stop(paste0("`residual_covariances` frees within-class covariances ",
                  "between continuous indicators; a mixed `measurement` needs ",
                  "exactly one continuous block for them."), call. = FALSE)
    block <- make.unique(names(measurement), sep = "_")[cont]
    sel <- measurement[[cont]]
    cn  <- colnames(indicators)
    items <- if (is.character(sel)) sel else cn[as.integer(sel)]
    if (is.null(items) || anyNA(items))
      stop("Name the continuous block's indicators so their pairs can be named.",
           call. = FALSE)
  } else if (!(is.character(measurement) && length(measurement) == 1L &&
               measurement %in% .lpa_cov_cont))
    stop(paste0("`residual_covariances` frees within-class covariances ",
                "between continuous indicators, so it needs `measurement = ",
                "\"continuous\"`, or a mixed `measurement` with a continuous ",
                "block."), call. = FALSE)
  used <- names(unsupported)[vapply(unsupported, isTRUE, logical(1))]
  if (length(used))
    stop(sprintf(paste0("`residual_covariances` is not available yet together ",
                        "with %s."),
                 paste(sprintf("`%s`", used), collapse = ", ")), call. = FALSE)
  if (!mixed) {
    items <- colnames(indicators)
    if (is.null(items)) items <- paste0("Item", seq_len(NCOL(indicators)))
  }
  pairs <- .lpa_residual_pairs(spec, items)
  ce <- if (is.null(covariances_equal)) isTRUE(variances_equal) else {
    if (!is.logical(covariances_equal) || length(covariances_equal) != 1L ||
        is.na(covariances_equal))
      stop("`covariances_equal` must be TRUE or FALSE.", call. = FALSE)
    covariances_equal
  }
  D <- diag(length(items)); dimnames(D) <- list(items, items)
  list(items = items, pairs = pairs, variances_equal = isTRUE(variances_equal),
       covariances_equal = ce, block = block,
       args = list(design = D, random_effects = "none", residual = "occasion",
                   residual_equal = isTRUE(variances_equal),
                   theta_cov_equal = ce, theta_pairs = pairs,
                   theta_prior = TRUE))
}

# compare_mixtures() and blrt() call the engine directly, not fit_mixture(),
# so the two residual-covariance arguments have to be resolved here too: left
# in `...`, the engine has no use for them and would fit the diagonal model
# without a word. Returns the engine's arguments, the measurement to give it
# and the specification the fits report (`spec`, NULL when no covariance was
# asked for). `dots$variances_equal` must already hold its resolved default.
.lpa_cov_dots <- function(dots, measurement, X) {
  # A factor mixture (R/factor_mixture.R) is not swept or bootstrapped yet;
  # left in `...` it would be dropped and the profile model fitted instead.
  if (!is.null(dots$factors) || !is.null(dots$intercepts_equal) ||
      !is.null(dots$factor_variances_equal))
    stop("`factors` (a factor mixture) is not available yet in ",
         "compare_mixtures() or blrt(); fit each model with fit_mixture().",
         call. = FALSE)
  if (is.null(dots$residual_covariances)) {
    if (!is.null(dots$covariances_equal))
      stop("`covariances_equal` says how the residual covariances are shared ",
           "by the classes; name them with `residual_covariances` first.",
           call. = FALSE)
    return(list(dots = dots, measurement = measurement, spec = NULL))
  }
  spec <- .lpa_cov_setup(
    dots$residual_covariances, dots$covariances_equal, dots$variances_equal,
    measurement, X,
    list(group = !is.null(dots$group), constraints = !is.null(dots$constraints),
         predictors_items = !is.null(dots$predictors_items),
         `a mixed measurement in compare_mixtures() or blrt()` = is.list(measurement)))
  dots[c("residual_covariances", "covariances_equal")] <- NULL
  dots <- utils::modifyList(dots, spec$args)
  dots$variances_equal <- FALSE
  list(dots = dots, measurement = "structured_normal", spec = spec)
}

# The engine arguments that rebuild a fitted latent profile model with
# residual covariances, for the routes that refit a model from its object
# (bootstrap replicates) rather than from fit_mixture()'s arguments. NULL for
# any other model.
.lpa_cov_refit_args <- function(mm) {
  if (!.is_lpa_cov(mm)) return(NULL)
  list(design = mm$design, random_effects = "none", residual = "occasion",
       residual_equal = isTRUE(mm$theta_equal),
       theta_cov_equal = isTRUE(mm$theta_cov_equal),
       theta_pairs = mm$theta_pairs, theta_prior = TRUE)
}

# What the fitted model reports: the class means, variances, free residual
# covariances and the within-class correlations they imply, named.
.lpa_cov_report <- function(mm, spec) {
  K <- mm$n_components; items <- spec$items; pr <- spec$pairs
  rn <- paste0("Class ", seq_len(K))
  lab <- paste(items[pr[, 1L]], items[pr[, 2L]], sep = " with ")
  means <- matrix(mm$parameters$alpha, K, dimnames = list(rn, items))
  vars  <- matrix(mm$parameters$theta, K, dimnames = list(rn, items))
  covs  <- matrix(mm$parameters$theta_cov, K, dimnames = list(rn, lab))
  cors  <- covs / sqrt(vars[, pr[, 1L], drop = FALSE] * vars[, pr[, 2L], drop = FALSE])
  type <- if (nrow(pr) == length(items) * (length(items) - 1L) / 2L &&
              spec$variances_equal == spec$covariances_equal)
    if (spec$variances_equal) 3L else 4L else NA_integer_
  list(items = items, pairs = lab, type = type,
       variances_equal = spec$variances_equal,
       covariances_equal = spec$covariances_equal,
       means = means, variances = vars, covariances = covs, correlations = cors)
}

# One line for print(): the within-class structure in words.
.lpa_cov_label <- function(rc) {
  n <- length(rc$pairs)
  v <- if (rc$variances_equal) "variances equal across classes" else
    "variances class-varying"
  c_ <- if (rc$covariances_equal) "equal across classes" else "class-varying"
  if (!is.na(rc$type))
    return(sprintf("Type %d: %s; all %d residual covariances %s", rc$type, v,
                   n, c_))
  shown <- paste(utils::head(rc$pairs, 3L), collapse = ", ")
  if (n > 3L) shown <- paste0(shown, ", ...")
  sprintf("%s; %d residual covariance%s %s (%s)", v, n,
          if (n == 1L) "" else "s", c_, shown)
}

# Is `mm` a latent profile model with residual covariances, i.e. the
# structured-normal emission on fit_mixture()'s route: an identity design, no
# random effect, the covariance prior's flag set?
.is_lpa_cov <- function(mm)
  inherits(mm, "structured_normal") && isTRUE(mm$theta_prior) &&
    !length(mm$r_cols)

# The same model seen as a diagonal latent profile model: its class means and
# variances, named by item, in the slots a `gaussian_diag` emission keeps them.
# For the methods that read only those (the profile plots); NULL for any other
# emission.
.lpa_cov_view <- function(mm) {
  # A factor mixture's profile is its implied class means and variances.
  if (.is_fmm(mm)) {
    K <- mm$n_components
    nm <- rownames(mm$design)
    v <- t(vapply(seq_len(K), function(k) diag(.sn_sigma(mm, k)), numeric(length(nm))))
    return(structure(list(n_components = K, variances_equal = FALSE,
      parameters = list(means = matrix(.sn_fitted(mm), K, dimnames = list(NULL, nm)),
                        covariances = matrix(v, K, dimnames = list(NULL, nm)))),
      class = "gaussian_diag"))
  }
  if (!.is_lpa_cov(mm)) return(NULL)
  K  <- mm$n_components
  nm <- rownames(mm$design) %||% paste0("Cont_", seq_len(nrow(mm$design)))
  J  <- length(nm)
  structure(list(n_components = K, variances_equal = isTRUE(mm$theta_equal),
                 parameters = list(
                   means = matrix(mm$parameters$alpha, K, J,
                                  dimnames = list(NULL, nm)),
                   covariances = matrix(mm$parameters$theta, K, J,
                                        dimnames = list(NULL, nm)))),
            class = "gaussian_diag")
}

# One sentence for report_methods(): which residuals covary and how the
# classes share them.
.lpa_cov_sentence <- function(rc) {
  n <- length(rc$pairs)
  who <- if (!is.na(rc$type)) sprintf("all %d pairs of indicators", n) else {
    shown <- rc$pairs[seq_len(min(n, 6L))]
    txt <- if (length(shown) > 1L)
      paste(paste(shown[-length(shown)], collapse = ", "), "and",
            shown[length(shown)]) else shown
    if (n > 6L) paste0(txt, sprintf(" (and %d more pairs)", n - 6L)) else txt
  }
  sprintf(paste0("Within each class, the residuals of %s were allowed to ",
                 "covary, with %s and %s%s."),
          who,
          if (rc$covariances_equal) "covariances equal across classes"
          else "class-specific covariances",
          if (rc$variances_equal) "variances equal across classes"
          else "class-specific variances",
          if (!is.na(rc$type)) sprintf(" (Masyn's, 2013, Type %d)", rc$type)
          else "")
}

# ------------------------------------------------------------------------------
# Multiple groups
# ------------------------------------------------------------------------------
#
# A multiple-group profile model with residual covariances is one structured-
# normal emission on the group-padded data (.pad_group_blocks(),
# R/group_blocks.R): J columns per group, a case's own group's columns filled
# and the others empty, each freed pair repeated inside every group's columns.
# A case observes only its own group's items, so full-information ML ignores
# the rest and each class's covariance matrix is block diagonal by group: the
# likelihood is the groups' likelihoods side by side, which is the
# configural model. A parameter held equal across groups is then a tie of the
# same cell across the groups' columns (R/sn_constraints.R); the class-equality
# switches keep their meaning inside every group.
#
# The covariance prior follows the multiple-group profile model's: each
# group's matrix carries 1 / G of the constant, centred on every group's data
# (.group_prior_centre(), R/group_blocks.R), so the configural model stays
# separable by group and a model invariant across groups carries the single-
# group prior exactly.

# The padded data and the specification the emission and the report need.
# `inv_items` are indicator names or positions held equal across groups (a
# whole item: its mean, its variance and every freed pair both of whose items
# are held); `inv_params` the kinds held equal for every item ("means": the
# class means; "covariances": each class's whole covariance matrix).
.lpa_cov_group_setup <- function(spec, X, gfac, inv_items, inv_params, weights, K) {
  G  <- nlevels(gfac)
  items <- spec$items; J <- length(items)
  pr <- spec$pairs; P <- nrow(pr)
  inv_params <- inv_params %||% character(0)
  bad <- setdiff(inv_params, c("means", "covariances"))
  if (length(bad))
    stop(sprintf(paste0("`group_invariant_params` takes \"means\" and/or ",
                        "\"covariances\" (each class's whole covariance matrix); ",
                        "not %s."), paste0("\"", bad, "\"", collapse = ", ")),
         call. = FALSE)
  inv_j <- integer(0)
  if (length(inv_items)) {
    if (length(inv_params))
      stop("Use either `group_invariant_items` (whole items held equal across ",
           "groups) or `group_invariant_params` (one kind of parameter held ",
           "equal, for every item), not both.", call. = FALSE)
    inv_j <- if (is.character(inv_items)) match(inv_items, items) else
      as.integer(inv_items)
    if (anyNA(inv_j) || any(inv_j < 1L | inv_j > J))
      stop("`group_invariant_items` names an item that is not an indicator.",
           call. = FALSE)
  }
  Xp <- .pad_group_blocks(X, gfac)
  nm <- colnames(Xp)
  pairs <- do.call(rbind, lapply(seq_len(G), function(g) pr + (g - 1L) * J))
  lab <- list(alpha = matrix(NA_character_, K, J * G),
              theta = matrix(NA_character_, K, J * G),
              theta_cov = matrix(NA_character_, K, P * G))
  m_inv <- "means" %in% inv_params; c_inv <- "covariances" %in% inv_params
  for (g in seq_len(G)) for (k in seq_len(K)) {
    for (j in seq_len(J)) {
      col <- (g - 1L) * J + j
      if (m_inv || j %in% inv_j) lab$alpha[k, col] <- sprintf("m%d.%d", k, j)
      if (c_inv || j %in% inv_j) lab$theta[k, col] <- sprintf("v%d.%d", k, j)
    }
    for (p in seq_len(P))
      if (c_inv || all(pr[p, ] %in% inv_j))
        lab$theta_cov[k, (g - 1L) * P + p] <- sprintf("c%d.%d", k, p)
  }
  D <- diag(J * G); dimnames(D) <- list(nm, nm)
  s2 <- .marginal_var(as.matrix(X), weights)
  out <- spec
  out$args <- utils::modifyList(spec$args, list(
    design = D, theta_pairs = pairs, ties = lab,
    prior_s2 = rep(s2, G), prior_scale = 1 / G))
  out$items <- nm; out$pairs <- pairs
  out$groups <- list(levels = levels(gfac), J = J, P = P, items = items,
                     pairs = pr, invariant_items = items[inv_j],
                     invariant_params = inv_params)
  # One group's own fit under the configural model's prior: its share of
  # the constant, centred on every group's data. Used for the warm start.
  out$group_args <- utils::modifyList(spec$args, list(prior_s2 = s2,
                                                      prior_scale = 1 / G))
  list(X = Xp, spec = out)
}

# The warm start (the reasoning is .group_blocks_warm_start()'s, R/group_blocks.R):
# the pooled fit replicated into every group's columns, each group's own fit
# put in its columns where there is one, its classes matched to the pooled
# fit's, and the cells held equal across groups levelled. One restart among
# the random ones.
.lpa_cov_group_warm <- function(pooled, group_mms, G, J, P) {
  force(pooled); force(group_mms)
  function(model_state, X, Y) {
    if (is.null(pooled$mm)) return(NULL)
    mm <- init_params(model_state$mm, X, NULL)
    ref <- pooled$mm$parameters
    for (g in seq_len(G)) {
      src <- ref
      one <- group_mms[[g]]
      if (!is.null(one)) {
        perm <- try(align_classes(ref$alpha, one$parameters$alpha), silent = TRUE)
        if (!inherits(perm, "try-error"))
          src <- lapply(one$parameters[c("alpha", "theta", "theta_cov")],
                        function(M) M[perm, , drop = FALSE])
      }
      a <- (g - 1L) * J + seq_len(J)
      mm$parameters$alpha[, a] <- src$alpha
      mm$parameters$theta[, a] <- src$theta
      if (P) mm$parameters$theta_cov[, (g - 1L) * P + seq_len(P)] <- src$theta_cov
    }
    list(weights = pooled$weights, mm = .sn_cons_enforce(mm))
  }
}

# The report, group by group: each group's class means, variances, covariances
# and implied correlations named by the indicators, as a single-group fit
# reports them.
.lpa_cov_group_report <- function(rc, gs) {
  J <- gs$J; P <- gs$P
  lab <- paste(gs$items[gs$pairs[, 1L]], gs$items[gs$pairs[, 2L]], sep = " with ")
  rc$groups <- lapply(seq_along(gs$levels), function(g) {
    a <- (g - 1L) * J + seq_len(J); c_ <- (g - 1L) * P + seq_len(P)
    nm <- function(M, cn) { colnames(M) <- cn; M }
    list(means = nm(rc$means[, a, drop = FALSE], gs$items),
         variances = nm(rc$variances[, a, drop = FALSE], gs$items),
         covariances = nm(rc$covariances[, c_, drop = FALSE], lab),
         correlations = nm(rc$correlations[, c_, drop = FALSE], lab))
  })
  names(rc$groups) <- gs$levels
  rc$pairs <- lab
  rc$group_invariant <- c(gs$invariant_params,
                          if (length(gs$invariant_items))
                            paste("items", paste(gs$invariant_items, collapse = ", ")))
  # Masyn's type, read within a group.
  rc$type <- if (P == J * (J - 1L) / 2L && rc$variances_equal == rc$covariances_equal)
    if (rc$variances_equal) 3L else 4L else NA_integer_
  rc
}
