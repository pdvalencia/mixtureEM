# ==============================================================================
# The average effect of latent class membership on a distal outcome
# ==============================================================================
#
# add_outcome() with BCH answers "do the classes differ on this outcome?" When
# something that pushes people into a class also moves the outcome (a
# confounder), that difference mixes the class's own effect with the
# confounder's. The question these estimators answer is the causal one: how
# would the outcome differ had everyone been in class t rather than in class 1
# -- the average treatment effect (ATE) of a latent, imperfectly measured
# exposure.
#
# All three share the same pieces. Step 1's posteriors `resp`; the BCH rows
# `B = A %*% t(C^-1)` (R/corrections.R, .bch_weights()), which turn a weighted
# sum over cases into a sum over the TRUE classes; and the propensities
# `P[i, t] = P(X = t | C_i)` from an ML-corrected step 3 of class on the
# confounders with proportional assignment (Le, Clouth & Vermunt, 2025, their
# change to Bray et al.'s recipe), which is add_covariates(correction = "ML").
#
#   bray          modal B, each case's row times w_i = 1 / sum_t P[i,t] resp[i,t]:
#                 the generalized propensity score of Bray, Dziak, Patrick &
#                 Lanza (2019), the propensity of the class the case is in,
#                 averaged over the posterior because that class is not known.
#   class_ipw     proportional B, cell (i, t) times 1 / P[i, t] (Le et al.):
#                 a weight per case and class. Unbiased, but its weights and
#                 the BCH weights' extremes multiply, so its intervals are wide
#                 and small classes can make it fail.
#   ps_covariate  proportional B, the outcome regressed on class plus the
#                 propensities, their squares and pairwise products (pooled
#                 slopes); the ATE is the average marginal effect over the
#                 sample (Le et al.'s third estimator).
#
# THE ONE RULE. The propensity weights multiply the BCH rows AFTER the
# classification-error matrix is inverted. They never enter that matrix: the
# correction is a property of the measurement model, the weights belong to the
# outcome analysis. Folding them into the table instead gives a plausible,
# wrong number and no warning.
#
# Standard errors are the case-clustered sandwich of the weighted estimating
# equations, with the BCH weights and the propensity weights treated as known
# -- the convention of both papers. Step 1's and the propensity model's own
# uncertainty is left out, so the intervals run slightly narrow.
#
# References
#   Bray, B. C., Dziak, J. J., Patrick, M. E., & Lanza, S. T. (2019). Inverse
#     propensity score weighting with a latent class exposure: Estimating the
#     causal effect of reported reasons for alcohol use on problem alcohol use
#     16 years later. Prevention Science, 20(3), 394-406.
#   Le, T. T., Clouth, F. J., & Vermunt, J. K. (2025). Causal latent class
#     analysis with distal outcomes: A modified three-step method using
#     inverse propensity weighting. Multivariate Behavioral Research, 60(1),
#     30-60.

.causal_methods <- c("bray", "ps_covariate", "class_ipw")

# The checks on add_outcome()'s other arguments, before anything is fitted.
.check_causal_args <- function(fit, causal, confounders, set) {
  if (is.null(confounders))
    stop("`causal` adjusts for confounders; name them in `confounders`.",
         call. = FALSE)
  if (!is.character(causal) || length(causal) != 1L ||
      !causal %in% .causal_methods)
    stop("`causal` must be one of \"bray\", \"ps_covariate\" or \"class_ipw\".",
         call. = FALSE)
  clash <- names(set)[unlist(set)]
  if (length(clash))
    stop(sprintf(paste0("`causal` is not available together with %s yet: the ",
                        "causal effect is estimated from a BCH step 3 of one ",
                        "outcome with no other structural parts."),
                 paste0("`", clash, "`", collapse = ", ")), call. = FALSE)
  if (inherits(fit, c("lta_model", "higher_order_model")) ||
      !is.null(fit$statuses))
    stop("`causal` is available on a model fitted by fit_mixture() so far.",
         call. = FALSE)
  if (.fit_has_design(fit))
    stop("`causal` is not available yet on a fit with sampling weights or a ",
         "survey design.", call. = FALSE)
  # A multiple-group fit whose group predicts the classes (R/group_step3.R)
  # is taken: the group joins the confounders and each group gets its own
  # classification table (.add_causal_outcome()).
  if ((!is.null(fit$group_effects) || !is.null(fit$group)) &&
      !(!is.null(fit$step1_sm) && .group_predicts_class(fit)))
    stop(paste0("`causal` on a multiple-group model needs the classes to ",
                "differ in size by group: `group_effects = \"both\"` or ",
                "\"prevalence\"."), call. = FALSE)
  invisible(causal)
}

# The confounders as a numeric matrix with one row per case of `fit`. Factors
# are dummy coded the way add_covariates() codes them. A missing value is
# refused: the propensity model would have to complete it, and whether that is
# legitimate inside a propensity model is not settled (Bray et al. used
# listwise deletion and called it a limitation).
.causal_confounders <- function(confounders, data, fit) {
  .check_data_form(confounders, data, "confounders")
  if (!is.null(data) && inherits(confounders, "formula") &&
      .formula_has_interaction(confounders)) {
    confounders <- .covariate_matrix_from_formula(confounders, data,
                                                  "confounders")
  } else if (!is.null(data) &&
             (inherits(confounders, "formula") || is.character(confounders))) {
    confounders <- .columns_from_data(confounders, data, "confounders")
  }
  if (is.null(dim(confounders))) {
    confounders <- data.frame(confounder = confounders)
  }
  Z <- prepare_covariates(as.data.frame(confounders))
  Z <- .align_structural_rows(Z, fit, "confounders")
  n_miss <- sum(!stats::complete.cases(Z))
  if (n_miss > 0L)
    stop(sprintf(paste0("%d case%s miss%s a confounder. The propensities need ",
                        "complete confounders: drop %s first, or impute ",
                        "the confounders."), n_miss,
                 if (n_miss == 1L) "" else "s",
                 if (n_miss == 1L) "es" else "",
                 if (n_miss == 1L) "it" else "them"), call. = FALSE)
  Z
}

# The outcome as a numeric vector, and whether it is binary. A binary outcome
# (two values, or a two-level factor) is modelled as the probability of its
# second value; one with more categories is refused.
.causal_outcome_vector <- function(outcome, data, fit, outcome_type) {
  .check_data_form(outcome, data, "outcome")
  if (!is.null(data) && (inherits(outcome, "formula") || is.character(outcome) &&
                         length(outcome) == 1L && outcome %in% names(data)))
    outcome <- .columns_from_data(outcome, data, "outcome")
  if (!is.null(dim(outcome))) {
    if (ncol(outcome) != 1L)
      stop("`causal` takes one outcome at a time.", call. = FALSE)
    nm <- colnames(outcome)[1L]
    outcome <- outcome[[1L]] %||% outcome[, 1L]
  } else nm <- NULL
  y <- .align_structural_rows(data.frame(y = outcome), fit, "outcome")$y
  if (is.factor(y) || is.character(y) || is.logical(y)) {
    lv <- if (is.factor(y)) levels(droplevels(y)) else sort(unique(y[!is.na(y)]))
    if (length(lv) != 2L)
      stop(sprintf(paste0("`causal` takes a continuous or a binary outcome; ",
                          "this one has %d categories."), length(lv)),
           call. = FALSE)
    return(list(y = as.numeric(as.character(y) == as.character(lv[2L])),
                binary = TRUE, name = nm, level = as.character(lv[2L])))
  }
  vals <- sort(unique(y[!is.na(y)]))
  binary <- switch(outcome_type,
                   continuous = FALSE,
                   categorical = TRUE,
                   auto = length(vals) == 2L)
  if (binary) {
    if (length(vals) != 2L)
      stop(sprintf(paste0("`causal` takes a continuous or a binary outcome; ",
                          "this one has %d categories."), length(vals)),
           call. = FALSE)
    return(list(y = as.numeric(y == vals[2L]), binary = TRUE, name = nm,
                level = format(vals[2L])))
  }
  list(y = as.numeric(y), binary = FALSE, name = nm, level = NULL)
}

# P[i, t] = P(X = t | C_i): an ML-corrected step 3 of class on the confounders,
# proportional assignment, in the fit's class order.
.causal_propensities <- function(fit, Z) {
  g <- suppressMessages(add_covariates(fit, as.data.frame(Z), correction = "ML",
                                       assignment = "proportional",
                                       se = "robust"))
  P <- exp(log_likelihood(g$sm, g$Y))
  list(P = P, fit = g)
}

# The class means of the outcome under BCH rows `W` (already carrying any
# propensity weight), and their case-clustered sandwich: the influence of case
# i on mean t is W[i, t] (y_i - mu_t) / N_t, and a case's influences on the K
# means are summed before squaring, because one case enters every class.
.causal_weighted_means <- function(W, y) {
  N  <- colSums(W)
  mu <- colSums(W * y) / N
  psi <- sweep(W * outer(y, mu, "-"), 2, N, "/")
  list(means = mu, vcov = crossprod(psi))
}

# The propensity-as-covariate step 3: stacked rows (case i, class t) with
# weight W[i, t], regressors the class dummies and the propensity terms;
# least squares for a continuous outcome, the logit for a binary one. The
# class marginal mean averages the prediction over the cases at class t, and
# the ATE is a difference of those. Variance: the case-clustered sandwich of
# the weighted score equations, then the delta method through the averages.
.causal_ps_covariate <- function(W, y, P, binary) {
  n <- length(y); K <- ncol(W)
  Pk <- P[, -K, drop = FALSE]
  terms <- list(Pk, Pk^2)
  if (ncol(Pk) > 1L) {
    pr <- utils::combn(ncol(Pk), 2L)
    terms <- c(terms, list(Pk[, pr[1, ], drop = FALSE] * Pk[, pr[2, ], drop = FALSE]))
  }
  Xc <- do.call(cbind, terms)
  R  <- cbind(kronecker(diag(K), matrix(1, n, 1)), Xc[rep(seq_len(n), K), , drop = FALSE])
  w  <- as.vector(W); yy <- rep(y, K)
  if (!binary) {
    A <- crossprod(R, R * w)
    b <- drop(solve(A, crossprod(R, w * yy)))
    res <- w * (yy - drop(R %*% b))
    converged <- TRUE
  } else {
    # The confounders often take few distinct values, so the propensity terms
    # can nearly reproduce every (pattern, class) cell, and a cell whose
    # outcome is all 0 or all 1 sends its logit to infinity (separation):
    # the log-likelihood settles while the coefficients run off. One
    # pseudo-case per class, half a 1 and half a 0 spread over the sample
    # (`a` per stacked row), keeps every probability inside (0, 1). Against
    # hundreds of cases per class it moves a well-posed fit in the third or
    # fourth decimal. It enters the estimate and the bread, not the meat.
    # BCH weights can be negative, and where classes overlap a class's
    # corrected share of 1s can leave the unit interval. The logit then has
    # no maximum at all (no prior this small bounds it), so say so and point
    # to the linear-probability reading Le et al. use for exactly this.
    sh <- colSums(W * y) / colSums(W)
    if (any(sh <= 0 | sh >= 1)) {
      k <- which(sh <= 0 | sh >= 1)[1L]
      stop(sprintf(paste0("In class %d the corrected share of the outcome's ",
                          "second value is %.3f, outside 0-1 (BCH weights do ",
                          "this when classes overlap), so the logit has no ",
                          "estimate. Use outcome_type = \"continuous\" (a ",
                          "linear probability model)."), k, sh[k]),
           call. = FALSE)
    }
    a  <- 1 / (2 * n)
    pll <- function(b) {
      e <- drop(R %*% b)
      sum(w * (yy * e - log1p(exp(e)))) +
        a * sum(e - 2 * log1p(exp(e)))
    }
    b <- c(stats::qlogis(pmin(pmax(colSums(W * y) / colSums(W), 1e-4), 1 - 1e-4)),
           rep(0, ncol(Xc)))
    cur <- pll(b)
    for (it in seq_len(200L)) {
      p <- stats::plogis(drop(R %*% b))
      g <- crossprod(R, w * (yy - p) + a * (1 - 2 * p))
      A <- crossprod(R, R * ((w + 2 * a) * p * (1 - p)))
      step <- drop(tryCatch(solve(A, g), error = function(e) pinv(A) %*% g))
      # Step-halving: BCH weights can be negative, so the objective need not
      # be concave and a full Newton step need not go uphill.
      h <- 1
      repeat {
        nb <- b + h * step; nv <- pll(nb)
        if (is.finite(nv) && nv >= cur - 1e-10 * abs(cur) || h < 1e-8) break
        h <- h / 2
      }
      b <- nb; done <- abs(nv - cur) < 1e-12 * max(1, abs(cur)) &&
        max(abs(h * step)) < 1e-8
      cur <- nv
      if (done) break
    }
    converged <- done
    p <- stats::plogis(drop(R %*% b))
    A <- crossprod(R, R * ((w + 2 * a) * p * (1 - p)))
    res <- w * (yy - p)
  }
  # Scores summed within a case across its K stacked rows.
  S <- rowsum(R * res, rep(seq_len(n), K), reorder = TRUE)
  Ai <- tryCatch(solve(A), error = function(e) NULL)
  if (is.null(Ai) || !converged)
    stop(paste0("The outcome model with the propensity terms has no stable ",
                "estimate here (its fit did not settle). Try ",
                "causal = \"bray\", or outcome_type = \"continuous\"."),
         call. = FALSE)
  V  <- Ai %*% crossprod(S) %*% Ai
  # Class marginal means: average over the sample of the prediction at class t.
  lin <- drop(Xc %*% b[-seq_len(K)])
  means <- numeric(K); G <- matrix(0, K, length(b))
  for (t in seq_len(K)) {
    if (binary) {
      pt <- stats::plogis(b[t] + lin); d <- pt * (1 - pt)
      means[t] <- mean(pt)
      G[t, t] <- mean(d); G[t, -seq_len(K)] <- colMeans(Xc * d)
    } else {
      means[t] <- b[t] + mean(lin)
      G[t, t] <- 1; G[t, -seq_len(K)] <- colMeans(Xc)
    }
  }
  list(means = means, vcov = G %*% V %*% t(G), coef = b)
}

# Standardized differences of each confounder between each class and class 1,
# on the TRUE class: BCH-weighted class means of the confounder, so balance is
# judged on the class and not on a modal assignment (Le et al.). Scaled by the
# confounder's standard deviation in the whole sample.
.causal_balance <- function(Z, B, W) {
  K <- ncol(B)
  sds <- apply(Z, 2, stats::sd)
  sds[!is.finite(sds) | sds == 0] <- 1
  smd <- function(Wm) {
    m <- crossprod(Wm, Z) / colSums(Wm)
    sweep(sweep(m[-1, , drop = FALSE], 2, m[1, ], "-"), 2, sds, "/")
  }
  before <- smd(B); after <- if (is.null(W)) NULL else smd(W)
  out <- data.frame(
    confounder = rep(colnames(Z), each = K - 1L),
    contrast   = rep(sprintf("%d vs 1", seq_len(K)[-1L]), times = ncol(Z)),
    before     = as.vector(before),
    after      = if (is.null(W)) NA_real_ else as.vector(after),
    stringsAsFactors = FALSE)
  out
}

# The causal path of add_outcome().
.add_causal_outcome <- function(fit, outcome, confounders, causal, data,
                                outcome_type, assignment, assignment_set,
                                call) {
  K <- fit$n_components
  need <- if (causal == "bray") "modal" else "proportional"
  if (assignment_set && !identical(assignment, need))
    stop(sprintf(paste0("`causal = \"%s\"` uses %s assignment; drop ",
                        "`assignment`."), causal, need), call. = FALSE)

  Z   <- .causal_confounders(confounders, data, fit)
  out <- .causal_outcome_vector(outcome, data, fit, outcome_type)
  if (is.null(out$name) && is.name(call$outcome))
    out$name <- as.character(call$outcome)
  y   <- out$y
  ok  <- !is.na(y)
  if (sum(ok) < 2L * K)
    stop("Too few cases with an observed outcome.", call. = FALSE)

  # A multiple-group fit (R/group_step3.R): step 1's posteriors condition on
  # the group, the group pushes people into classes and may move the outcome,
  # so it is a confounder: add_covariates() puts it in the propensity model
  # by itself, and the BCH rows come from one classification table per group,
  # as the classification error differs by group.
  grp_fit <- !is.null(fit$step1_sm) && .group_predicts_class(fit)
  groups  <- if (grp_fit) .group_index_from_dummies(fit$step1_Y)
  resp <- exp(if (grp_fit) .step1_e(fit, fit$data)$log_resp else fit$log_resp)
  n    <- nrow(resp)
  ps   <- .causal_propensities(fit, Z)
  P    <- ps$P
  A    <- if (need == "modal") get_modal_resp(resp) else resp
  if (grp_fit && need == "modal") {
    # A class no case of some group is assigned to leaves that group's modal
    # table singular: the correction has nothing to invert there.
    empty <- which(rowsum(A, groups) == 0, arr.ind = TRUE)
    if (nrow(empty))
      stop(sprintf(paste0("No case in %s is assigned to class %d, so that ",
                          "group's classification table cannot be inverted. ",
                          "Use causal = \"ps_covariate\" or \"class_ipw\" ",
                          "(proportional assignment)."),
                   c("the reference group", sub("^group:", "group ",
                     colnames(fit$step1_Y)))[empty[1L, 1L]], empty[1L, 2L]),
           call. = FALSE)
  }
  # The classification table from step 1 alone, over every case: a case with a
  # missing outcome still tells how well the classes are measured.
  B    <- .bch_weights(resp, A, rep(1, n), groups)

  # The propensity weights, applied AFTER the BCH inversion (see the header).
  wts <- switch(causal,
                bray         = 1 / rowSums(P * resp),
                class_ipw    = 1 / P,
                ps_covariate = NULL)
  W <- if (is.null(wts)) B else B * wts

  est <- if (causal == "ps_covariate")
    .causal_ps_covariate(B[ok, , drop = FALSE], y[ok], P[ok, , drop = FALSE],
                         out$binary)
  else .causal_weighted_means(W[ok, , drop = FALSE], y[ok])

  mu <- est$means; V <- est$vcov
  L  <- cbind(-1, diag(K - 1L))
  ate <- drop(L %*% mu)
  se  <- sqrt(pmax(diag(L %*% V %*% t(L)), 0))
  z   <- ate / se
  ate_tab <- data.frame(
    contrast = sprintf("%d vs 1", seq_len(K)[-1L]),
    estimate = ate, se = se, z = z,
    p = 2 * stats::pnorm(-abs(z)), stringsAsFactors = FALSE)
  names(mu) <- seq_len(K)
  dimnames(V) <- list(seq_len(K), seq_len(K))

  wmat <- if (is.null(wts)) NULL else if (is.matrix(wts)) wts else
    matrix(wts, n, K)
  overlap <- data.frame(
    class = seq_len(K),
    min = apply(P, 2, min), q01 = apply(P, 2, stats::quantile, 0.01),
    median = apply(P, 2, stats::median),
    q99 = apply(P, 2, stats::quantile, 0.99), max = apply(P, 2, max))
  weight_summary <- if (is.null(wmat)) NULL else
    stats::quantile(wmat, c(0, 0.01, 0.5, 0.99, 1))

  res <- list(
    method     = causal,
    outcome    = out$name,
    binary     = out$binary,
    level      = out$level,
    ate        = ate_tab,
    means      = mu,
    vcov_means = V,
    propensities = P,
    weights    = wts,
    weight_summary = weight_summary,
    overlap    = overlap,
    balance    = .causal_balance(if (grp_fit) cbind(Z, as.matrix(fit$step1_Y))
                                 else Z, B, if (is.null(wts)) NULL else W),
    tables     = if (grp_fit) "per group" else "pooled",
    propensity_fit = ps$fit,
    coef       = est$coef,
    n          = n,
    n_used     = sum(ok),
    n_classes  = K,
    fit        = fit,
    call       = call)
  class(res) <- "causal_outcome"
  res
}

#' @export
coef.causal_outcome <- function(object, ...)
  stats::setNames(object$ate$estimate, object$ate$contrast)

#' @export
vcov.causal_outcome <- function(object, ...) {
  K <- object$n_classes
  L <- cbind(-1, diag(K - 1L))
  V <- L %*% object$vcov_means %*% t(L)
  dimnames(V) <- list(object$ate$contrast, object$ate$contrast)
  V
}

#' @export
print.causal_outcome <- function(x, digits = 3, ...) {
  lab <- c(bray = "Bray et al. propensity weights",
           ps_covariate = "propensity score as covariate",
           class_ipw = "class-specific propensity weights")[[x$method]]
  what <- if (x$binary) sprintf("P(%s = %s)", x$outcome %||% "outcome", x$level)
          else (x$outcome %||% "the outcome")
  cat(sprintf("Average effect of class membership on %s (%s, BCH)\n",
              what, lab))
  cat(sprintf("Had everyone been in class t rather than class 1; %d cases%s.\n",
              x$n_used, if (x$n_used < x$n)
                sprintf(", %d without the outcome", x$n - x$n_used) else ""))
  if (identical(x$tables, "per group"))
    cat("The group is among the confounders; a classification table per group.\n")
  cat("Assumes no unmeasured confounding and overlap.\n\n")
  tab <- x$ate
  tab$estimate <- round(tab$estimate, digits); tab$se <- round(tab$se, digits)
  tab$z <- round(tab$z, 2); tab$p <- format.pval(tab$p, digits = 2, eps = 1e-3)
  print(tab, row.names = FALSE)
  flags <- character()
  if (min(x$overlap$min) < 0.01)
    flags <- c(flags, sprintf("a class's propensity reaches %.3f (overlap)",
                              min(x$overlap$min)))
  if (!is.null(x$weight_summary) && max(abs(x$weight_summary)) > 20)
    flags <- c(flags, sprintf("weights reach %.0f", max(abs(x$weight_summary))))
  if (x$binary && any(x$means < 0 | x$means > 1))
    flags <- c(flags, "a class's probability falls outside 0-1 (BCH)")
  bal <- if (x$method == "ps_covariate") NULL else x$balance$after
  if (length(bal) && max(abs(bal)) > 0.1)
    flags <- c(flags, sprintf("a confounder stays %.2f SD apart", max(abs(bal))))
  if (x$method == "ps_covariate")
    cat(paste0("\nThis method assumes the class's effect is the same for ",
               "people with different confounders; causal = \"bray\" ",
               "checks that.\n"))
  cat(if (length(flags)) sprintf("\nCheck: %s. ", paste(flags, collapse = "; "))
      else "\n",
      "Diagnostics: $overlap, $balance.\n", sep = "")
  invisible(x)
}
