# ------------------------------------------------------------------------------
# measurement_estimates() on a latent transition model
# ------------------------------------------------------------------------------
#
# The item parameters of a fit_lta() model -- response probabilities, means and
# variances -- by occasion and status, each with a standard error. The
# covariance is the fit's own (.lta_standard_errors(), R/lta.R) on the packed
# vector .lta_par_layout() describes, where probabilities are logits and
# standard deviations logs; it is carried to the reported scale by the delta
# method, with the Jacobian taken by central differences of
# .lta_par_unpack(). That one route serves every family the packing knows
# (binary, ordinal and categorical, continuous, and a random intercept's
# node-integrated probabilities) without a derivative written per family.
#
# A parameter held equal over occasions is one parameter, so it is reported
# once. Which rows are one parameter is read off the packing rather than the
# invariance settings: every measurement coordinate is moved to an arbitrary
# interior value at once, and rows that read the same coordinates move to the
# same number. That covers full and partial invariance, ties by status and
# constraint tables alike, and it cannot be fooled by two free parameters that
# both sit at the same boundary.
.lta_measurement_estimates <- function(fit, se, quiet = FALSE) {
  if (!is.null(fit$dif))
    stop("Items with covariate effects (`predictors_items`) have no single ",
         "response probability per status; their coefficients and standard ",
         "errors are in coef() and confint().", call. = FALSE)
  n_steps <- as.integer(fit$n_steps %||% 1L)
  if (n_steps > 1L) {
    # A stepwise fit estimates the measurement model in step 1 and holds it
    # there, so its standard errors are step 1's.
    s1 <- fit$step1
    if (!inherits(s1, "lta_model") || is.null(s1$data) ||
        !.lta_par_packable(s1))
      stop("The measurement model of this stepwise fit is step 1's, and step ",
           "1 carries no standard errors for it. See ",
           "measurement_summary(fit$step1).", call. = FALSE)
    return(.lta_measurement_estimates(s1, se, quiet))
  }
  X <- fit$data
  if (is.null(X))
    stop("Raw indicators are not stored on this fit, so the likelihood ",
         "cannot be differentiated. Refit with the current version.",
         call. = FALSE)
  se <- .route_design_se(se, .fit_has_design(fit))

  K  <- fit$n_statuses
  Tn <- fit$n_times %||% fit$longitudinal$n_times
  Ks <- .lta_k_at(fit)
  labs <- fit$longitudinal$time_labels %||% paste0("T", seq_len(Tn))
  # The item names without an occasion: a row can stand for several.
  nm <- fit$longitudinal$item_names
  relabel <- function(e) {
    if (is.null(nm)) return(e)
    if (!is.null(e$cats) || !is.null(e$max_val)) {
      if (length(e$cats %||% nm) == length(nm)) e$item_names <- nm
      return(e)
    }
    for (q in c("pis", "means", "covariances", "rates", "inflation"))
      if (is.matrix(e$parameters[[q]]) && ncol(e$parameters[[q]]) == length(nm))
        colnames(e$parameters[[q]]) <- nm
    e
  }
  rows_at <- function(st) do.call(rbind, lapply(seq_len(Tn), function(t) {
    sub <- .lta_trim_emission(st$mm$models[[t]], Ks[t], K)
    if (!inherits(sub, c("nested", "blocks"))) sub <- relabel(sub)
    r <- if (inherits(sub, c("nested", "blocks")))
      do.call(rbind, lapply(names(sub$models), function(nm)
        .measurement_rows(sub$models[[nm]], Ks[t], nm)))
    else .measurement_rows(sub, Ks[t], NA_character_)
    cbind(occ = t, r)
  }))
  tab <- rows_at(fit)
  est <- tab$estimate

  # A transition-free fit packs on the ordinary layout with its tie off: the
  # layout its standard errors are expanded onto (.qn_lta_reduction()).
  pk <- fit
  if (isTRUE(fit$tau_independent) && is.null(fit$tau_beta))
    pk$tau_independent <- FALSE
  packable <- .lta_par_packable(pk) && !isTRUE(fit$se$conditional)
  if (!packable) {
    # No packing (count items, or a nominal fit made before nominal items
    # were packed): the estimates alone, and rows that are exactly the same
    # number at every occasion read as one.
    if (inherits(fit$mm$models[[1]], c("multinoulli", "multinoulli_nan")) &&
        is.null(fit$ri))
      message("Standard errors are not available for measurement = ",
              "\"categorical\"; the estimates are shown without them. ",
              "Refit with measurement = \"ordinal\": with a free threshold ",
              "per status it is the same model, and it has them.")
    else
      message("Standard errors for the item parameters are not available for ",
              "this measurement model; the estimates are shown without them.")
    key <- do.call(paste, c(tab[c("block", "parameter", "item", "category",
                                  "class")], list(sprintf("%.17g", est))))
    G <- NULL; V <- NULL; method <- NA_character_
  } else {
    layout <- .lta_par_layout(pk)
    par    <- .lta_par_pack(pk, layout)
    mcols  <- .lta_par_split(layout)$measurement
    unpack <- function(p) .lta_par_unpack(p, pk, layout, average = FALSE)
    # The tie signature: every measurement coordinate at a distinct interior
    # value (deterministic, so the table is reproducible).
    pr <- par
    pr[mcols] <- 1.5 * sin(12.9898 * seq_along(mcols) + 0.5)
    sig <- rows_at(unpack(pr))$estimate
    key <- do.call(paste, c(tab[c("block", "parameter", "item", "category",
                                  "class")], list(sprintf("%.10g", sig))))
    # Jacobian of the reported rows in the measurement coordinates.
    G <- matrix(0, nrow(tab), length(mcols))
    for (i in seq_along(mcols)) {
      j <- mcols[i]
      h <- 1e-5 * max(1, abs(par[j]))
      a <- par; a[j] <- a[j] + h
      b <- par; b[j] <- b[j] - h
      G[, i] <- (rows_at(unpack(a))$estimate - rows_at(unpack(b))$estimate) /
        (2 * h)
    }
    v <- .lta_measurement_vcov(fit, X, se, length(par))
    V <- v$V[mcols, mcols, drop = FALSE]
    method <- v$method
    # A probability whose logit has run past the wall is held where it
    # stopped: the likelihood is flat along it, so any standard error would
    # measure where the climb stopped. Rows reading it get none.
    wall <- abs(par[mcols]) > 15 & vapply(mcols, function(j) {
      k <- Find(function(b) j %in% b$cols, .lta_layout_cols(layout))$kind
      k %in% c("rho", "alpha", "theta")
    }, logical(1))
    G_wall <- if (any(wall)) rowSums(abs(G[, wall, drop = FALSE])) > 0 else
      rep(FALSE, nrow(tab))
  }

  # One row per parameter: the first occurrence of each key, labelled with
  # the occasions that share it.
  first <- !duplicated(key)
  occ_of <- split(tab$occ, factor(key, levels = unique(key)))
  occ_lab <- vapply(occ_of, function(o) {
    o <- sort(unique(o))
    if (length(o) == Tn && Tn > 1L) "all" else paste(labs[o], collapse = ", ")
  }, character(1))
  out <- data.frame(
    block = tab$block[first], occasion = unname(occ_lab),
    parameter = tab$parameter[first], item = tab$item[first],
    category = tab$category[first], status = tab$class[first],
    estimate = est[first], stringsAsFactors = FALSE)
  if (all(is.na(out$block))) out$block <- NULL

  if (is.null(G)) {
    Vr <- NULL
    s  <- rep(NA_real_, nrow(out))
  } else {
    Gf <- G[first, , drop = FALSE]
    Vr <- Gf %*% V %*% t(Gf)
    Vr <- (Vr + t(Vr)) / 2
    s  <- sqrt(pmax(diag(Vr), 0))
    s[G_wall[first]] <- NA_real_
    s[!is.na(s) & s < 1e-12 * pmax(1, abs(out$estimate))] <- NA_real_
  }
  out$se       <- s
  out$z        <- out$estimate / s
  out$p_value  <- 2 * stats::pnorm(-abs(out$z))
  out$boundary <- out$parameter %in% c("probability", "inflation") &
    (out$estimate <= 1e-3 | out$estimate >= 1 - 1e-3)
  # A value fixed by `constraints` (R/lta_fixed.R) was set, not estimated at
  # the edge: no coordinate moves it, so its Jacobian row is zero.
  if (!is.null(fit$mm$fixed_cells) && !is.null(G))
    out$boundary[rowSums(abs(Gf)) == 0] <- FALSE
  rownames(out) <- NULL
  if (!isTRUE(quiet)) .boundary_note(sum(out$boundary))
  attr(out, "vcov")   <- Vr
  attr(out, "method") <- method
  out
}

# The note measurement_estimates() prints when `n` probabilities sit at 0 or 1.
.boundary_note <- function(n) {
  if (n < 1L) return(invisible())
  message(sprintf(paste0(
    "%d probabilit%s sit%s at the boundary (column `boundary`); %s ",
    "standard error%s not interpretable. See ?measurement_estimates."),
    n, if (n == 1L) "y" else "ies", if (n == 1L) "s" else "",
    if (n == 1L) "its" else "their", if (n == 1L) " is" else "s are"))
}

# The layout's blocks with their column ranges in the packed vector.
.lta_layout_cols <- function(layout) {
  pos <- 0L
  lapply(layout, function(b) {
    b$cols <- pos + seq_len(b$len)
    pos <<- pos + b$len
    b
  })
}

# The covariance of the packed vector for the requested estimator: the fit's
# own when it is the one asked for, otherwise formed again from the stored
# data under the prior the fit maximised.
.lta_measurement_vcov <- function(fit, X, se, p) {
  carried <- if (isTRUE(fit$se$robust) || isTRUE(fit$se$design_based)) "robust"
    else if (identical(fit$se$method, "Observed information")) "hessian"
    else NA_character_
  V <- fit$se$vcov
  if (identical(se, carried) && !is.null(V) && ncol(V) == p)
    return(list(V = V, method = fit$se$method))
  alpha <- fit[["prior_smoothing"]]
  if (is.null(alpha)) {
    if (!is.null(fit$call$smoothing))
      stop("This fit predates the stored prior, so its variance cannot be ",
           "formed again for another estimator. Refit with the current ",
           "version.", call. = FALSE)
    alpha <- 1
  }
  # A transition-free fit (fit_higher_order(), fit_joint_classes()) has its
  # variance on the reduced vector, expanded onto the ordinary packing.
  shared <- isTRUE(fit$tau_independent) && is.null(fit$tau_beta)
  if (shared && identical(se, "opg"))
    stop("`se = \"opg\"` is not available for this model; use \"robust\" or ",
         "\"hessian\".", call. = FALSE)
  v <- if (shared)
    .lta_shared_standard_errors(fit, X, robust = identical(se, "robust"),
                                alpha = alpha)
  else .lta_standard_errors(fit, X, robust = identical(se, "robust"),
                            opg = identical(se, "opg"), alpha = alpha,
                            n_cores = 1L)
  if (is.null(v) || is.null(v$vcov) || ncol(v$vcov) != p)
    stop("The information matrix of this model could not be formed, so its ",
         "item parameters have no standard errors.", call. = FALSE)
  list(V = v$vcov, method = v$method)
}
