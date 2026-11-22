# ==============================================================================
# Collapsed-variance detection for continuous indicators
# ==============================================================================
#
# A mixture of normals with free variances has an unbounded likelihood: drive one
# class's variance on one item towards zero with its mean sitting on a handful of
# near-identical cases, and the density at those cases grows without limit. The
# prior in m_step.gaussian_diag() and in refine_lbfgs() bounds the objective, so
# the estimator no longer runs off to infinity — but at the default prior
# strength the collapsed path remains a *finite* spurious optimum, and a spurious
# optimum that wins on the objective is reported like any other solution.
#
# That is the reason detection is not optional. The choice made here is to
# default to a weak prior, whose failure mode is loud and recognisable, rather
# than a strong one, which would suppress this particular failure at the cost of
# quietly shifting perfectly healthy small-sample fits. A default that fails
# loudly is worth more than one that fails silently — but only if something is
# listening, which is what this file is.
#
# The signature is unmistakable once looked for: a variance orders of magnitude
# below the item's own marginal, usually with the class mean pinned exactly at
# the smallest or largest observed value of that item.

# Every class-by-item variance in a measurement model, mapped back to the data
# column it belongs to.
#
# Walks the three shapes a Gaussian emission can arrive in: flat, a `blocks`
# model (repeated measures or multiple groups, one sub-model per block), and a
# `nested` model (one sub-model per column range, of which only some are
# continuous). Anything that is not a `gaussian_diag` family contributes
# nothing, which is also how a mixed measurement model gets handled: its binary
# and count blocks are simply skipped.
.gaussian_variance_cells <- function(mm, offset = 0L) {
  if (is.null(mm)) return(NULL)

  if (inherits(mm, "blocks")) {
    J <- mm$n_items
    return(do.call(rbind, lapply(seq_len(mm$n_blocks), function(b)
      .gaussian_variance_cells(mm$models[[b]], offset + (b - 1L) * J))))
  }

  if (inherits(mm, "nested")) {
    off <- offset
    out <- vector("list", length(mm$models))
    for (i in seq_along(mm$models)) {
      out[[i]] <- .gaussian_variance_cells(mm$models[[i]], off)
      off <- off + as.integer(mm$columns_per_model[[i]])
    }
    return(do.call(rbind, out))
  }

  if (!class(mm)[1] %in% c("gaussian_diag", "gaussian_diag_nan")) return(NULL)
  V <- mm$parameters$covariances
  M <- mm$parameters$means
  if (is.null(V) || !length(V)) return(NULL)

  data.frame(class    = as.vector(row(V)),
             col      = offset + as.vector(col(V)),
             variance = as.vector(V),
             mean     = as.vector(M))
}

# Flag the classes that sit on one value of an item whose variance they own --
# the package's one definition of a collapsed fit (.one_score_cells(),
# R/one_score.R), the same one every search uses to set such a start aside. A
# fit reaches this check flagged only when no start ended anywhere else, or
# when it continued a single start (`refine_from`).
#
# Each flagged class is reported with the variance it has been left with, set
# against the item's observed marginal, and with whether its mean sits on the
# smallest or largest observed value: a collapsed class is usually a clump of
# cases at a scale endpoint, which is the case a reader recognises.
#
# `post` is the posterior matrix, or a list of them per block (a transition
# model's per-occasion status posteriors). Returns NULL when nothing is flagged,
# so callers can test with length().
.gaussian_boundary <- function(mm, X, post, weights = NULL) {
  if (!is.null(weights) && length(weights) != nrow(X)) weights <- NULL
  hits <- .one_score_cells(mm, X, post, weights)
  if (is.null(hits)) return(NULL)

  # A class collapsed along a direction (.one_score_directions()) has no
  # single item or value; it is reported by the direction and its spread.
  dir <- if (is.null(hits$direction)) rep(FALSE, nrow(hits))
         else !is.na(hits$direction)
  dir_rows <- if (any(dir)) {
    d <- hits[dir, , drop = FALSE]
    data.frame(class = d$class, col = NA_integer_, item = d$direction,
               value = NA_real_, share = NA_real_, variance = NA_real_,
               marginal = NA_real_, ratio = d$ratio, mean = NA_real_,
               pinned = FALSE, kind = "direction", stringsAsFactors = FALSE)
  }
  hits <- hits[!dir, c("class", "col", "value", "share"), drop = FALSE]
  if (!nrow(hits)) return(dir_rows)

  # The same weighted marginal the prior is centred on.
  s2 <- .marginal_var(X, weights)
  cells <- .gaussian_variance_cells(.lpa_cov_view(mm) %||% mm)
  m <- if (is.null(cells)) rep(NA_integer_, nrow(hits))
       else match(paste(hits$class, hits$col), paste(cells$class, cells$col))
  hits$variance <- if (is.null(cells)) NA_real_ else cells$variance[m]
  hits$mean     <- if (is.null(cells)) NA_real_ else cells$mean[m]
  hits$marginal <- s2[hits$col]
  hits$ratio    <- hits$variance / hits$marginal

  rng <- apply(X, 2, range, na.rm = TRUE)
  tol <- pmax((rng[2, ] - rng[1, ]) * 1e-4, 1e-8)
  hits$pinned <-
    abs(hits$value - rng[1, hits$col]) <= tol[hits$col] |
    abs(hits$value - rng[2, hits$col]) <= tol[hits$col]

  nms <- colnames(X) %||% paste0("column ", seq_len(ncol(X)))
  hits$item <- nms[hits$col]
  hits$kind <- "variance"
  rbind(hits[, c("class", "col", "item", "value", "share", "variance",
                 "marginal", "ratio", "mean", "pinned", "kind")], dir_rows)
}

# Dispatches each flagged row to its own formatter by `kind`. Only collapsed
# variances reach fit$degenerate now (a random intercept's boundary cells are
# kept apart, see .check_gaussian_degeneracy()), but a fit saved by an earlier
# version can still carry "probability" rows, and it should still print.
.degeneracy_lines <- function(flagged, max_show = 5L) {
  var_rows  <- flagged[flagged$kind == "variance", , drop = FALSE]
  prob_rows <- flagged[flagged$kind == "probability", , drop = FALSE]
  dir_rows  <- flagged[flagged$kind == "direction", , drop = FALSE]
  c(if (nrow(dir_rows))
      sprintf(paste0("class %d is flat along %s (its spread there is %.1f%% ",
                     "of the sample's)"), dir_rows$class, dir_rows$item,
              100 * sqrt(dir_rows$ratio))[seq_len(min(nrow(dir_rows), max_show))],
    if (nrow(var_rows))  .gaussian_boundary_lines(var_rows, max_show),
    if (nrow(prob_rows)) .categorical_boundary_lines(prob_rows, max_show))
}

# Format the flagged cells for a warning or for print().
.gaussian_boundary_lines <- function(flagged, max_show = 5L) {
  n <- nrow(flagged)
  show <- flagged[seq_len(min(n, max_show)), , drop = FALSE]
  # A fit saved before the one-score definition has no `share` column.
  lines <- if (is.null(show$share))
    sprintf("%s in class %d (variance %.3g vs %.3g for the item overall%s)",
            show$item, show$class, show$variance, show$marginal,
            ifelse(show$pinned, "; class mean at a data boundary", ""))
  else
    sprintf("%s in class %d (%.0f%% at %s%s; variance %.3g vs %.3g overall)",
            show$item, show$class, 100 * show$share, format(show$value),
            ifelse(show$pinned, ", a data boundary", ""),
            show$variance, show$marginal)
  if (n > max_show)
    lines <- c(lines, sprintf("and %d more", n - max_show))
  lines
}

# Repeat the flag in print()/summary(). No-op for a clean fit.
.print_degenerate_note <- function(x) {
  flagged <- x$degenerate
  if (is.null(flagged) || !nrow(flagged)) return(invisible(NULL))
  has_var  <- any(flagged$kind %in% c("variance", "direction"))
  has_prob <- any(flagged$kind == "probability")   # saved by an older version
  header <- if (any(flagged$kind == "direction") && !has_prob)
    "WARNING - collapsed class covariance:"
  else if (has_var && has_prob)
    "WARNING - collapsed class variance and boundary response probability:"
  else if (has_prob) "WARNING - boundary response probability:"
  else "WARNING - collapsed class variance:"
  cat("\n", header, "\n", sep = "")
  for (line in .degeneracy_lines(flagged)) cat("  ", line, "\n", sep = "")
  cat("  These estimates are not interpretable, and this fit's BIC cannot be\n")
  cat("  compared with a clean one's. See ?fit_mixture for what to do.\n\n")
  invisible(NULL)
}

# A fit whose variances collapsed (fit$degenerate) or whose growth factors sit
# on a boundary (fit$growth$boundary). A three-step fit is judged by its step 1,
# the measurement model the sweeps choose K on.
.fit_collapsed <- function(fit) {
  if (is.null(fit)) return(FALSE)
  one <- function(f) !is.null(f$degenerate) || length(f$growth$boundary) > 0L
  one(fit) || (!is.null(fit$step1) && one(fit$step1))
}

# The sweeps' column. Such a row's log-likelihood sits on a spike rather than
# on a maximum, so its BIC is not comparable with a clean row's (the fit's own
# warning says so) and it is not a candidate for the best K.
.sweep_flag_collapsed <- function(tab, models) {
  tab$Collapsed <- vapply(tab$Classes, function(k)
    .fit_collapsed(models[[paste0("K", paste(k, collapse = "-"))]]), NA)
  tab
}

# The lowest BIC among the rows that are a K-class solution at all: not
# collapsed, not a copied or empty class. When every row is one or the other
# the lowest BIC is still named, so the line is never empty.
.sweep_best_row <- function(tab) {
  flag <- function(v) if (is.null(v)) rep(FALSE, nrow(tab)) else v %in% TRUE
  ok <- which(!flag(tab$Collapsed) & !flag(tab$NoGain) & is.finite(tab$BIC))
  if (!length(ok)) ok <- seq_len(nrow(tab))
  ok[which.min(tab$BIC[ok])]
}

# The number of classes the fit estimated, used to state the prior remedy in the
# user's own K rather than as a bare constant. `n_components` on a
# mixture_model, `n_statuses` on an lta_model.
.degeneracy_n_classes <- function(fit) {
  k <- fit$n_components %||% fit$n_statuses
  if (is.numeric(k) && length(k) == 1L && is.finite(k) && k >= 1) as.integer(k)
  else NA_integer_
}

# Run the check on a fitted model, store the result, and warn.
#
# Called from both fitting paths -- fit_mixture_internal() and fit_lta(), which
# has its own EM driver -- so a continuous or categorical indicator is checked
# wherever it is estimated. Silent for every model with neither.
#
# A random intercept's item logits past the boundary are stored apart, on
# fit$ri_boundary, and are not a warning. On simulated data with a planted true
# zero every flagged fit was fully usable -- the same log-likelihood the model
# reaches without the flag, unbiased transitions, nominal coverage -- and the
# flag marks a cell that is empty in the population and one this sample left
# empty in exactly the same way, so it cannot say which. What is true of every
# such cell is narrower: its logit is on its way to infinity, so the logit and
# its standard error mean nothing, while the probability, the fit and its BIC
# do. That is a note on print(), .print_ri_boundary_note(), not a warning, and
# it does not mark the fit degenerate for lr_test() or the BIC line.
.check_gaussian_degeneracy <- function(fit, X, quiet = FALSE) {
  # `sample_weights` on a mixture_model, `weights_vec` on an lta_model; the
  # posteriors are the transition model's per-occasion status posteriors there,
  # the class posteriors everywhere else. A growth mixture model reports the
  # same test through its own boundary warning (.gmm_boundary()), worded for
  # its parameters, so it is not checked twice.
  w <- fit$sample_weights %||% fit$weights_vec
  post <- if (inherits(fit, "lta_model") || is.list(fit$gamma)) fit$gamma
          else if (!is.null(fit$log_resp)) exp(fit$log_resp)
  flagged <- if (inherits(fit$mm, "structured_normal") &&
                  !.is_lpa_cov(fit$mm)) NULL
             else tryCatch(.gaussian_boundary(fit$mm, X, post, weights = w),
                           error = function(e) NULL)
  fit$ri_boundary <- tryCatch(.categorical_boundary(fit, X),
                              error = function(e) NULL)
  fit$degenerate <- flagged
  if (is.null(flagged) || isTRUE(quiet)) return(fit)

  # The prior remedy is stated as one artificial observation per class, and
  # printed as the number that means for *this* model. A bare constant does not
  # transfer: the constant is spread over the classes, so the same value is a
  # different amount of prior at every K. See the `bayes_constants` section of
  # ?fit_mixture.
  K <- .degeneracy_n_classes(fit)
  var_hint <- if (is.na(K)) "bayes_constants = list(variances = <n_classes>)"
              else sprintf("bayes_constants = list(variances = %d)", K)
  remedies <- c(if (.is_lpa_cov(fit$mm))
                  c("variances_equal = TRUE, covariances_equal = TRUE",
                    "fewer residual covariances")
                else "variances_equal = TRUE",
                "fewer classes",
                sprintf("a stronger variance prior, %s", var_hint))
  remedies <- sprintf("(%d) %s", seq_along(remedies), remedies)
  remedies[length(remedies)] <- paste("or", remedies[length(remedies)])
  remedies <- paste(remedies, collapse = "; ")

  # R truncates a condition message at getOption("warning.length"), which
  # defaults to 1000 bytes and which RStudio does not raise -- so a warning
  # written to full length loses its tail in the console most applied users are
  # in, and the tail is where the remedies are. This message is therefore kept
  # under that limit at the worst case .degeneracy_lines() can produce, and
  # the reasoning it used to carry lives in ?fit_mixture instead. The
  # asymmetry with .print_degenerate_note() is deliberate: cat() has no limit, so
  # the printed note and the help file are the long form and this is the short
  # one. The flagged cells come first because they are the only content the user
  # cannot get anywhere else, and so must never be what gets cut.
  warning(sprintf(
    paste0("A class %s has collapsed towards the boundary: %s. ",
           "Every start ended on a class sitting on one value%s, so there was ",
           "no other solution to report. These estimates are not ",
           "interpretable, and this fit's BIC cannot be compared with a clean ",
           "fit's. Ways out, to choose between on substantive grounds: %s. ",
           "See ?fit_mixture for why, and what to check afterwards."),
    if (any(flagged$kind == "direction")) "covariance" else "variance",
    paste(.degeneracy_lines(flagged, max_show = 3L), collapse = "; "),
    if (any(flagged$kind == "direction")) " or on a flat slice of the data" else "",
    remedies),
    call. = FALSE)
  fit
}
