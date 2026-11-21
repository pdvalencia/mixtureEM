# ==============================================================================
# Does the data identify the model? A check on the fitted solution
# ==============================================================================
#
# Under the default prior (`bayes_constants`) a model the data cannot identify
# still converges and still prints estimates and standard errors: where the
# likelihood is flat the prior supplies the curvature, and nothing downstream
# reveals that some values were chosen by the prior rather than by the data.
# The classic case is three classes on four binary items, which has a spare
# degree of freedom and is still not identified (Goodman, 1974);
# .warn_negative_df() (R/fit_diagnostics.R) catches only the counting version,
# more parameters than response-pattern cells.
#
# The test is Goodman's: a model is locally identified at a point when the
# response-pattern probabilities change in every direction of the parameter
# space, i.e. when their Jacobian has full column rank. A direction they do
# not change in leaves every case's log-likelihood unchanged, so every case's
# score is orthogonal to it, and the score cross-product sum_i s_i s_i' has an
# exact zero eigenvalue there: zero up to rounding, at any sample size. A
# parameter that is merely weakly identified gives an eigenvalue that shrinks
# with the sample but stays many orders above rounding. On nine simulated
# sets built to be identified or not (three classes on four items, tied
# classes, a two-item transition model, up to 50,000 cases) the
# non-identified models gave 1e-15 relative to the largest eigenvalue and the
# smallest identified one 3e-3; over every fit the test suites make, the
# smallest identified one was 6e-7. The cut at 1e-9 sits well clear of both.
#
# The scores are the analytic ones the Newton finish and the standard errors
# use (.qn_mixture_scores(), R/qn_scores.R), taken on the likelihood alone.
# They are evaluated once per distinct response pattern and weighted by its
# count, which is the same cross-product: a 50,000-case fit on eight binary
# items has at most 256 patterns. The cross-product is scaled to unit
# diagonal first, so that the cut does not depend on the parameters' units.
#
# Coordinates the finish holds at its wall (a probability run to 0 or 1) are
# left out, as the standard errors leave them out (.reported_vcov(),
# R/gmm_se.R): there the likelihood is flat for another reason, which the
# boundary note already reports. For the same reason a direction that sits
# for 90% or more on probabilities within 0.001 of 0 or 1, or on a class with
# under one case, is not reported: one cause, one message.

# The measurement families the check covers: the categorical ones, where the
# classic non-identified models live and whose scores are analytic.
.ident_families <- c("bernoulli", "bernoulli_nan", "multinoulli",
                     "multinoulli_nan", "ordinal", "ordinal_nan")

# Relative eigenvalue below which a direction counts as unidentified.
.ident_cut <- 1e-9

# The distinct response patterns of integer-coded categorical data, as
# .pattern_index() returns them (first-appearance order), from one number per
# row: the row's codes read as digits in base (largest code + 2), a missing
# cell its own digit. Exact while that base to the number of columns stays
# below 2^53; wider data takes .pattern_index(). On 50,000 rows of eight
# binary items, 1 ms against 16.
.ident_patterns <- function(X) {
  if (!is.numeric(X) || !length(X) || all(is.na(X))) return(.pattern_index(X))
  r <- range(X, na.rm = TRUE)
  b <- r[2L] - r[1L] + 2
  if (b^ncol(X) >= 2^53 ||
      (!is.integer(X) && any(X != round(X), na.rm = TRUE)))
    return(.pattern_index(X))
  V <- X - r[1L]
  if (anyNA(V)) V[is.na(V)] <- b - 1
  key <- drop(V %*% b^(seq_len(ncol(X)) - 1))
  g <- match(key, unique(key))
  list(rep_row = !duplicated(g), idx = g)
}

# The check on a fit_mixture() model. Returns NULL where it does not apply,
# else list(identified, smallest, parameters), `parameters` the reported rows
# (measurement_estimates()'s `parameter`, `item`, `class`) that load on the
# unidentified directions, with their `share` of the loading.
.identification_check <- function(fit, X = fit$data) {
  mm <- fit$mm
  K  <- fit$n_components
  if (is.null(mm) || is.null(X) || is.null(K) || K < 2L ||
      !class(mm)[1] %in% .ident_families)
    return(NULL)
  st <- fit
  st$frozen <- NULL
  st$sm <- NULL
  lay <- tryCatch(.qn_mixture_layout(st, NULL), error = function(e) NULL)
  if (is.null(lay) || length(lay$par) > 2000L) return(NULL)
  par <- lay$par
  p   <- length(par)

  # The fit's own pattern table where its search ran on one (kept by
  # fit_mixture_internal()), else one built here.
  pt <- fit[["pattern_table"]]
  if (!is.null(pt) && identical(ncol(pt$X), ncol(X)) &&
      sum(pt$count) == nrow(X)) {
    Xu  <- pt$X
    cnt <- pt$count
  } else {
    pat <- .ident_patterns(X)
    Xu  <- X[pat$rep_row, , drop = FALSE]
    cnt <- tabulate(pat$idx, nbins = nrow(Xu))
  }
  sc  <- tryCatch(.qn_mixture_scores(.qn_mixture_unpack(st, lay, par), lay,
                                     Xu, NULL), error = function(e) NULL)
  S <- sc$S
  if (is.null(S) || !identical(dim(S), c(nrow(Xu), p)) || !all(is.finite(S)))
    return(NULL)

  keep <- !.qn_wall_hit(par, lay$kind)
  M <- crossprod(sqrt(cnt) * S)
  d <- sqrt(pmax(diag(M), 0))
  keep <- keep & d > 1e-12 * max(d)
  if (sum(keep) < 2L) return(NULL)
  dk <- d[keep]
  e  <- eigen(M[keep, keep] / outer(dk, dk), symmetric = TRUE)
  rel <- e$values / e$values[1L]
  out <- list(identified = TRUE, smallest = min(rel))
  null <- which(rel < .ident_cut)
  if (!length(null)) return(out)

  # The unidentified directions on the packed scale, and each coordinate's
  # share of them.
  V <- matrix(0, p, length(null))
  V[keep, ] <- e$vectors[, null, drop = FALSE] / dk
  V <- sweep(V, 2L, sqrt(colSums(V^2)), "/")
  share <- rowSums(V^2) / length(null)

  # Which reported rows each coordinate moves: the delta-method Jacobian of
  # measurement_estimates()'s table, by central differences.
  logits <- !is.null(lay$idx$weights)
  rep_at <- function(x)
    .measurement_reported(fit, .qn_mixture_unpack(st, lay, x), logits)$estimate
  tab <- .measurement_reported(fit, .qn_mixture_unpack(st, lay, par), logits)
  h <- 1e-4 * pmax(1, abs(par))
  J <- vapply(seq_len(p), function(j) {
    a <- par; a[j] <- a[j] + h[j]
    b <- par; b[j] <- b[j] - h[j]
    (rep_at(a) - rep_at(b)) / (2 * h[j])
  }, numeric(nrow(tab)))
  J <- matrix(J, nrow(tab))
  row_of <- lapply(seq_len(p), function(j) {
    a <- abs(J[, j])
    if (max(a) > 0) which(a > 0.1 * max(a)) else integer()
  })

  # Excused: probabilities at the edge, and classes with under one case.
  n   <- sum(cnt)
  est <- tab$estimate
  edge <- tab$parameter %in% c("probability", "inflation") &
    (est <= 1e-3 | est >= 1 - 1e-3)
  empty <- which(st$weights * n < 1)
  excused_row <- edge | (tab$class %in% empty & tab$parameter != "class_logit")
  excused <- vapply(row_of, function(r) length(r) > 0L && all(excused_row[r]),
                    logical(1))
  if (sum(share[excused]) >= 0.9) {
    out$excused <- TRUE
    return(out)
  }

  # The rows behind the coordinates that carry the directions, largest first,
  # down to 95% of the loading.
  ord  <- order(share, decreasing = TRUE)
  ord  <- ord[seq_len(which(cumsum(share[ord]) >= 0.95)[1L])]
  rows <- do.call(rbind, lapply(ord, function(j) {
    r <- row_of[[j]]
    if (!length(r)) return(NULL)
    data.frame(parameter = tab$parameter[r], item = tab$item[r],
               class = tab$class[r], share = share[j] / length(r),
               stringsAsFactors = FALSE)
  }))
  out$identified <- FALSE
  out$n_directions <- length(null)
  out$parameters <- rows
  out$item_order <- unique(tab$item)
  out
}

# The same check on a fit_lta() model with categorical items: the scores are
# .lta_score_matrix()'s (R/lta.R), on the packing the standard errors use, one
# row per distinct response pattern where the fit itself may collapse them
# (.lta_collapse()). Coordinates at an edge or carrying almost no
# information are held out first, as below.
.lta_identification_check <- function(fit, X = fit$data) {
  sub <- fit$mm$models[[1L]]
  if (is.null(X) || is.null(sub) || !class(sub)[1] %in% .ident_families ||
      !is.null(fit$ri) || !.lta_scores_supported(fit))
    return(NULL)
  # Not with covariates on the initial status, the transitions or the items:
  # a covariate that separates its groups runs a cell to 0 along a
  # combination of coefficients (the intercept and the slope together), a
  # boundary no single coordinate shows, and the check cannot tell that from
  # a model the data do not identify (the gate's one false alarm, a
  # transition regression on a covariate built from the first occasion's
  # answers).
  if (!is.null(fit$Z_delta) || !is.null(fit$Z_tau) || !is.null(fit$Z_ri) ||
      !is.null(fit$dif))
    return(NULL)
  st <- fit
  st$frozen <- NULL
  # One row per pattern wherever a case's likelihood is a function of its
  # responses alone: .lta_collapse()'s conditions, without its payoff gate.
  per_case <- !is.null(st$group_info) || !is.null(st$mm$distal)
  if (!per_case) {
    pat <- .ident_patterns(X)
    X   <- X[pat$rep_row, , drop = FALSE]
    cnt <- tabulate(pat$idx, nbins = nrow(X))
  } else cnt <- rep(1, nrow(X))
  st$weights_vec <- rep(1, nrow(X))
  sm <- tryCatch(.lta_score_matrix(st, X), error = function(e) NULL)
  S  <- sm$S
  if (is.null(S) || nrow(S) != nrow(X) || !all(is.finite(S)) ||
      ncol(S) > 2000L)
    return(NULL)
  p <- ncol(S)
  par <- tryCatch(.lta_par_pack(fit, .lta_par_layout(fit)),
                  error = function(e) NULL)
  if (length(par) != p) return(NULL)

  # Each column's meaning, from the blocks: what it is, which item, which
  # status.
  kind <- rep(NA_character_, p); item <- rep(NA_character_, p)
  status <- rep(NA_integer_, p)
  inames <- fit$longitudinal$item_names
  for (b in sm$blocks) {
    nm <- b$name
    if (startsWith(nm, "delta")) kind[b$cols] <- "initial"
    else if (startsWith(nm, "tau")) kind[b$cols] <- "transition"
    else if (startsWith(nm, "rho[item ")) {
      j <- suppressWarnings(as.integer(sub("^rho\\[item ([0-9]+)\\].*$",
                                           "\\1", nm)))
      kind[b$cols] <- "probability"
      item[b$cols] <- if (!is.na(j) && j <= length(inames)) inames[j]
                      else sub("^rho\\[(.*)\\].*$", "\\1", nm)
      if (length(b$cols) == fit$n_statuses)
        status[b$cols] <- seq_len(fit$n_statuses)
    } else kind[b$cols] <- "other"
  }
  # Held out before the eigen step: every logit within 0.001 of its edge
  # (an item probability, a transition or an initial share at 0 or 1), and
  # every coordinate carrying under a tenth of one case's information (a
  # transition out of a status almost nobody occupies; the 0.1-case rule of
  # .lcga_runaway(), R/gmm_se.R). Each is flat for its own reason, and held
  # where it stopped, the rest is checked as it stands.
  M <- crossprod(sqrt(cnt) * S)
  d <- sqrt(pmax(diag(M), 0))
  keep <- abs(par) <= log(999) & d^2 >= 0.1 & d > 1e-12 * max(d)
  if (sum(keep) < 2L) return(NULL)
  dk <- d[keep]
  e  <- eigen(M[keep, keep] / outer(dk, dk), symmetric = TRUE)
  rel <- e$values / e$values[1L]
  out <- list(identified = TRUE, smallest = min(rel), unit = "status")
  null <- which(rel < .ident_cut)
  if (!length(null)) return(out)

  V <- matrix(0, p, length(null))
  V[keep, ] <- e$vectors[, null, drop = FALSE] / dk
  V <- sweep(V, 2L, sqrt(colSums(V^2)), "/")
  share <- rowSums(V^2) / length(null)
  ord <- order(share, decreasing = TRUE)
  ord <- ord[seq_len(which(cumsum(share[ord]) >= 0.95)[1L])]
  out$identified <- FALSE
  out$n_directions <- length(null)
  out$parameters <- data.frame(parameter = kind[ord], item = item[ord],
                               class = status[ord], share = share[ord],
                               stringsAsFactors = FALSE)
  out$item_order <- inames
  out
}

# The one warning, under ~300 characters, naming the items and classes
# involved in words.
.identification_message <- function(chk, prior_on) {
  pr <- chk$parameters
  unit <- chk$unit %||% "class"
  it <- pr$parameter == "probability"
  items <- unique(pr$item[it])
  items <- items[order(match(items, chk$item_order %||% items))]
  cls   <- sort(unique(pr$class[it]))
  what <- character()
  if (length(items)) {
    shown <- if (length(items) > 4L)
      paste0(paste(items[1:3], collapse = ", "), " and ", length(items) - 3L,
             " more")
    else .ident_and(items)
    what <- sprintf("the values of %s %s in %s %s",
                    if (length(items) == 1L) "item" else "items", shown,
                    if (length(cls) == 1L) unit
                    else if (unit == "class") "classes" else "statuses",
                    .ident_and(cls))
  }
  if (any(pr$parameter == "class_logit")) what <- c(what, "the class sizes")
  if (any(pr$parameter == "initial"))
    what <- c(what, "the initial status shares")
  if (any(pr$parameter == "transition"))
    what <- c(what, "the transition probabilities")
  sprintf(paste0(
    "The data cannot pin down %s: other values fit exactly as well, %s ",
    "Fewer %s or more items usually fixes this. See ?identification."),
    paste(what, collapse = ", or "),
    if (prior_on) "and the default prior chose these."
    else "so these estimates are arbitrary.",
    if (unit == "class") "classes" else "statuses")
}

.ident_and <- function(x) {
  x <- as.character(x)
  if (length(x) <= 1L) return(x)
  paste(paste(x[-length(x)], collapse = ", "), "and", x[length(x)])
}

# Run the check on a finished fit_mixture() model, store it on the fit, and
# warn when it finds a direction the data do not inform. `quiet` when another
# warning has already named the same cause (a negative df, a copied class).
.attach_identification <- function(fit, quiet = FALSE) {
  chk <- tryCatch(if (inherits(fit, "lta_model")) .lta_identification_check(fit)
                  else .identification_check(fit), error = function(e) NULL)
  if (is.null(chk)) return(fit)
  fit$identification <- chk
  if (!isFALSE(chk$identified) || quiet) return(fit)
  prior_on <- .bayes_alpha(fit, "categorical") > 0 ||
    .bayes_alpha(fit, "latent") > 0 ||
    (inherits(fit, "lta_model") && isTRUE(fit$prior_smoothing > 0))
  warning(structure(class = c("mixtureEM_not_identified", "warning",
                              "condition"),
                    list(message = .identification_message(chk, prior_on),
                         call = NULL)))
  fit
}

# summary()'s one line, only when the check fired.
.print_identification_note <- function(x) {
  chk <- x$identification
  if (is.null(chk) || !isFALSE(chk$identified)) return(invisible(NULL))
  cat(sprintf(paste0("\nNote: %d direction%s of the parameter space %s not ",
                     "identified by the data; see `$identification`.\n"),
              chk$n_directions, if (chk$n_directions == 1L) "" else "s",
              if (chk$n_directions == 1L) "is" else "are"))
  invisible(NULL)
}

#' Can the Data Pin Down Every Parameter?
#'
#' @description
#' A latent class model can converge, and print estimates and standard
#' errors, even when the data cannot tell some of its parameter values apart:
#' several different sets of values give every possible response pattern
#' exactly the same probability. The classic example is three classes on four
#' binary items, which leaves one degree of freedom and is still not
#' identified (Goodman, 1974). With the default prior (`bayes_constants` in
#' [fit_mixture()]) such a fit looks normal, because the prior picks one of
#' the equally good answers.
#'
#' [fit_mixture()] checks every categorical latent class model it fits for
#' this and warns when it finds it, naming the items and classes involved.
#' Nothing is printed when the model is identified. The result is stored on
#' the fit as `$identification`.
#'
#' @details
#' A model is locally identified when the response-pattern probabilities
#' change in every direction of the parameter space: when their Jacobian has
#' full rank (Goodman, 1974). In a direction where they do not change, every
#' case's contribution to the log-likelihood is flat, so the cross-product of
#' the case scores has a zero eigenvalue there, exactly and at any sample
#' size. The check computes that cross-product at the solution, scaled to unit
#' diagonal, and reports a direction whose eigenvalue is below 1e-9 of the
#' largest. A parameter that is only weakly identified, from a small sample
#' or a small class, gives an eigenvalue that is small but many orders of
#' magnitude above that, and is not reported: its standard error already
#' says how imprecise it is.
#'
#' Probabilities at 0 or 1, and classes with almost no cases, also make the
#' likelihood flat, for a different reason that has its own message, so a
#' direction carried by those is not reported here. A model with more
#' parameters than response-pattern cells, and one with two copies of the
#' same class, get their own warnings instead.
#'
#' [fit_lta()] models are checked the same way, with the initial-status and
#' transition probabilities included, except those with covariates on the
#' initial status, the transitions or the items: there a covariate that
#' separates its groups perfectly makes the likelihood flat in a way the
#' check cannot tell apart from a model the data do not identify. Models
#' with a random intercept are not checked either. A mixture over chains
#' (`n_classes = 2` or more) observed at too few occasions is a common case
#' the check does catch: with two statuses and three occasions the eight
#' possible status paths (seven free probabilities) cannot identify the
#' eleven class, initial and transition parameters of two classes.
#'
#' What to do: fit fewer classes, add items, or hold parameters equal with
#' `constraints` in [fit_mixture()]. The usual fit indices of a
#' non-identified model are still valid for comparing class counts; its
#' parameter estimates and standard errors are not interpretable along the
#' named directions.
#'
#' `$identification` is a list with `identified` (logical), `smallest` (the
#' smallest relative eigenvalue), and when not identified `n_directions` and
#' `parameters`: the rows of [measurement_estimates()] that load on the
#' unidentified directions (`parameter`, `item`, `class`) with their `share`
#' of the loading.
#'
#' @references
#' Goodman, L. A. (1974). Exploratory latent structure analysis using both
#' identifiable and unidentifiable models. *Biometrika*, *61*(2), 215-231.
#' \doi{10.1093/biomet/61.2.215}
#'
#' @examples
#' set.seed(1)
#' X <- matrix(rbinom(2000, 1, 0.5), 500)
#' fit <- suppressWarnings(fit_mixture(X, n_classes = 3,
#'                                     measurement = "binary", n_init = 5))
#' fit$identification$identified
#' @name identification
NULL
