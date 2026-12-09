# ==============================================================================
# The average effect of an observed treatment on latent class membership
# ==============================================================================
#
# add_covariates() answers "do people with this value of the predictor tend to
# be in other classes?" When something that decides who gets a treatment also
# pushes people into a class (a confounder), the treated and the untreated
# differ in class membership partly because they differed to begin with. The
# question answered here is the causal one: how would the class proportions
# differ had everyone been treated rather than no one -- the average treatment
# effect (ATE) on a latent, imperfectly measured outcome.
#
# The estimator is Clouth, Pauws, Mols & Vermunt's (2022) three-step with
# inverse propensity weighting:
#   1. each case's propensity, its probability of the treatment level it got
#      given the confounders, from a (multinomial) logit of the treatment on
#      the confounders; its weight is 1 / that probability, rescaled to mean 1;
#   2. the ML-corrected step 3 of class on the treatment alone (Vermunt,
#      2010), each case's pseudo-likelihood contribution times its weight
#      (their eq. 8);
#   3. the effect is the difference between the class proportions the step 3
#      implies for each treatment level and for the reference level.
#
# THE ONE RULE (as in R/causal_outcome.R). The weights multiply step 3's
# contributions only. The classification-error table is built from step 1
# alone: it is a property of the measurement model, the weights belong to the
# structural analysis. fit_ml() keeps the two apart (`w_clean` builds the
# table, `w_s` weighs step 3); the weights here enter through
# `model_state$step3_weights`, which only `w_s` reads.
#
# Standard errors are the case-clustered sandwich of the weighted step 3 (or
# the corrected one, which adds step 1's uncertainty), with the weights and
# the table treated as known; the propensity model's own uncertainty is left
# out, so the intervals run slightly narrow (Clouth et al., 2022, sec. 2.2).
#
# References
#   Clouth, F. J., Pauws, S., Mols, F., & Vermunt, J. K. (2022). A new
#     three-step method for using inverse propensity weighting with latent
#     class analysis. Advances in Data Analysis and Classification, 16,
#     351-371.
#   Lanza, S. T., Coffman, D. L., & Xu, S. (2013). Causal inference in latent
#     class analysis. Structural Equation Modeling, 20(3), 361-383.

# The checks on add_covariates()'s other arguments, before anything is fitted.
.check_class_causal_args <- function(fit, steps, correction, corr_set,
                                     target_class, missing_set) {
  if (steps != 3L)
    stop("`confounders` is available with the three-step (`n_steps = 3`) ",
         "only so far.", call. = FALSE)
  if (corr_set && !identical(correction, "ML"))
    stop("`confounders` weights the ML-corrected step 3 (Clouth et al., ",
         "2022); drop `correction` or set it to \"ML\".", call. = FALSE)
  if (!is.null(target_class))
    stop("`confounders` is not available together with `target_class`.",
         call. = FALSE)
  if (missing_set)
    stop("`confounders` needs an observed treatment for every case; drop ",
         "`missing_predictors`.", call. = FALSE)
  if (inherits(fit, c("lta_model", "higher_order_model")) ||
      !is.null(fit$statuses))
    stop("`confounders` is available on a model fitted by fit_mixture() so ",
         "far.", call. = FALSE)
  if (.fit_has_design(fit))
    stop("`confounders` is not available yet on a fit with sampling weights ",
         "or a survey design.", call. = FALSE)
  # A multiple-group fit is taken when its step 1 regresses the classes on
  # the group (R/group_step3.R); the group then stays in step 3 beside the
  # treatment, with a table per group (.class_causal_group_design()).
  if ((!is.null(fit$group_effects) || !is.null(fit$group)) &&
      !(!is.null(fit$step1_sm) && .group_predicts_class(fit)))
    stop(paste0("`confounders` on a multiple-group model needs the classes ",
                "to differ in size by group (`group_effects = \"both\"` or ",
                "\"prevalence\")."), call. = FALSE)
  invisible(TRUE)
}

# The treatment as a factor with one value per case of `fit`. `predictors`
# must name exactly one variable with a few observed groups (2-10 values); a
# numeric 0/1/2 is read as groups, not as a dose.
.class_causal_treatment <- function(predictors, data, fit, expr) {
  if (!is.null(data) && inherits(predictors, "formula")) {
    v <- all.vars(predictors)
    if (length(v) != 1L || .formula_has_interaction(predictors))
      stop("With `confounders`, `predictors` is the treatment: one variable.",
           call. = FALSE)
    predictors <- .columns_from_data(predictors, data, "predictors")
  } else if (!is.null(data) && is.character(predictors)) {
    predictors <- .columns_from_data(predictors, data, "predictors")
  }
  df <- .as_named_covariates(predictors, expr, "treatment")
  df <- as.data.frame(df, check.names = FALSE)
  if (ncol(df) != 1L)
    stop("With `confounders`, `predictors` is the treatment: one variable.",
         call. = FALSE)
  nm <- names(df)[1L]
  z  <- df[[1L]]
  if (any(is.na(z)))
    stop(sprintf(paste0("%d case%s miss%s the treatment. `confounders` needs ",
                        "an observed treatment for every case."), sum(is.na(z)),
                 if (sum(is.na(z)) == 1L) "" else "s",
                 if (sum(is.na(z)) == 1L) "es" else ""), call. = FALSE)
  if (!is.factor(z)) z <- factor(z)
  z <- droplevels(z)
  if (nlevels(z) < 2L || nlevels(z) > 10L)
    stop(sprintf(paste0("The treatment `%s` has %d value%s; `confounders` ",
                        "takes a treatment of 2 to 10 groups."), nm,
                 nlevels(z), if (nlevels(z) == 1L) "" else "s"), call. = FALSE)
  out <- data.frame(z, check.names = FALSE)
  names(out) <- nm
  out <- .align_structural_rows(out, fit, "predictors")
  list(z = out[[1L]], name = nm)
}

# The propensities P(Z = z | C) for every level, from a plain-ML multinomial
# logit of the treatment on the confounders (a logit for two groups), and
# the weight of each case, 1 / P(Z = z_i | C_i), rescaled to mean 1.
.class_causal_propensities <- function(z, Cmat) {
  n <- length(z)
  L <- nlevels(z)
  R <- matrix(0, n, L)
  R[cbind(seq_len(n), as.integer(z))] <- 1
  M <- cbind(1, Cmat)
  # .fit_mnl() anchors its last column; the reference level goes there and
  # comes back first.
  ord <- c(seq_len(L)[-1L], 1L)
  m <- .fit_mnl(M, R[, ord, drop = FALSE], augment = FALSE, newton = TRUE)
  P <- m$prob[, order(ord), drop = FALSE]
  colnames(P) <- levels(z)
  p_own <- P[cbind(seq_len(n), as.integer(z))]
  w <- 1 / p_own
  list(P = P, p_own = p_own, w = w * n / sum(w),
       coef = m$beta[order(ord), , drop = FALSE])
}

# Standardized differences of each confounder between each treatment level
# and the reference, before and after weighting. The denominator is the
# unweighted pooled SD of the two groups in both columns, so the two are on
# one scale.
.class_causal_balance <- function(Cmat, z, w) {
  lev <- levels(z)
  rows <- list()
  for (j in seq_len(ncol(Cmat))) {
    x <- Cmat[, j]
    for (l in lev[-1L]) {
      a <- z == l; b <- z == lev[1L]
      s <- sqrt((stats::var(x[a]) + stats::var(x[b])) / 2)
      if (!is.finite(s) || s == 0) s <- 1
      wm <- function(g) sum(w[g] * x[g]) / sum(w[g])
      rows[[length(rows) + 1L]] <- data.frame(
        confounder = colnames(Cmat)[j],
        contrast = sprintf("%s vs %s", l, lev[1L]),
        before = (mean(x[a]) - mean(x[b])) / s,
        after = (wm(a) - wm(b)) / s, stringsAsFactors = FALSE)
    }
  }
  do.call(rbind, rows)
}

# The class proportions the step 3 implies at each treatment level, and their
# differences from the reference level with delta-method standard errors from
# the step-3 covariance. `beta` is K x D (intercept, then the treatment's
# dummies), `V` its K*D covariance in class-major order.
.class_causal_effects <- function(beta, V, lev, gd = NULL) {
  K <- nrow(beta); D <- ncol(beta); L <- length(lev)
  # One design row per treatment level and group: the treatment's dummies,
  # then (on a multiple-group fit, `gd`) the group's dummies and their
  # products with the treatment's, treatment-major. A level's class shares are
  # its rows' shares averaged over the groups' mix `gd$shares`, the
  # standardised effect; with no groups that is the one row.
  H  <- if (is.null(gd)) 1L else length(gd$shares)
  wh <- if (is.null(gd)) 1 else gd$shares
  Et <- diag(L)[, -1L, drop = FALSE]
  Eg <- diag(H)[, -1L, drop = FALSE]
  Xs <- lapply(seq_len(L), function(l) t(vapply(seq_len(H), function(h)
    c(1, Et[l, ], if (H > 1L) c(Eg[h, ], as.vector(outer(Eg[h, ], Et[l, ])))),
    numeric(D))))
  Ps <- lapply(Xs, function(X) softmax_rows(X %*% t(beta)))
  P  <- t(vapply(Ps, function(p) colSums(p * wh), numeric(K)))
  # dP[l, t] / d beta[k, d] = sum_h w_h P[lh, t] (1{t = k} - P[lh, k]) X[lh, d]
  jac <- function(l, t) {
    g <- matrix(0, K, D)
    for (k in seq_len(K))
      g[k, ] <- colSums(wh * Ps[[l]][, t] * ((t == k) - Ps[[l]][, k]) * Xs[[l]])
    as.vector(t(g))                    # class-major: (k - 1) D + d
  }
  rows <- list()
  for (l in seq_len(L)[-1L]) for (t in seq_len(K)) {
    g <- jac(l, t) - jac(1L, t)
    est <- P[l, t] - P[1L, t]
    se  <- if (is.null(V)) NA_real_ else sqrt(max(drop(t(g) %*% V %*% g), 0))
    rows[[length(rows) + 1L]] <- data.frame(
      contrast = sprintf("%s vs %s", lev[l], lev[1L]), class = t,
      estimate = est, se = se, z = est / se,
      p = 2 * stats::pnorm(-abs(est / se)), stringsAsFactors = FALSE)
  }
  dimnames(P) <- list(lev, paste0("Class", seq_len(K)))
  list(proportions = P, ate = do.call(rbind, rows))
}

# On a multiple-group fit (R/group_step3.R; `Gd` its group dummies, one row
# per case) the class regression of step 3 keeps the group beside the
# treatment, as every step 3 on such a fit does. When the treatment is the
# group itself (the same partition of the cases), its dummies are the
# group's and nothing more is needed. Otherwise the columns are the
# treatment's dummies `Td`, the group's, and every product of the two, so
# the treatment's effect is free to differ by group, and the effect on the
# class shares is the standardised one: each level's shares averaged over
# the groups' mix in the step-3 sample (.class_causal_effects()). The group
# also joins the confounders of the propensity model. A treatment level
# missing from a group leaves that group's effect without data (no overlap)
# and stops.
.class_causal_group_design <- function(z, name, Gd, Td = NULL) {
  gi <- .group_index_from_dummies(Gd)
  zi <- as.integer(z)
  same <- all(tapply(gi, zi, function(x) all(x == x[1L]))) &&
          all(tapply(zi, gi, function(x) all(x == x[1L])))
  if (same) return(list(same = TRUE))
  tab <- table(z, gi)
  if (any(tab == 0L)) {
    ij <- which(tab == 0L, arr.ind = TRUE)[1L, ]
    glev <- c("the reference group",
              sub("^group:", "group ", colnames(Gd)))[ij[2L]]
    stop(sprintf(paste0("No case in %s has %s = %s, so the treatment's effect ",
                        "there has no data. Each treatment level must occur ",
                        "in every group."),
                 glev, name, levels(z)[ij[1L]]), call. = FALSE)
  }
  shares <- as.vector(table(factor(gi, seq_len(ncol(Gd) + 1L)))) / length(gi)
  if (is.null(Td)) return(list(same = FALSE, shares = shares))
  lv <- attr(Td, "covariate_levels")
  Td <- as.matrix(Td); Gm <- as.matrix(Gd)
  Pr <- do.call(cbind, lapply(seq_len(ncol(Td)), function(a)
    Td[, a] * Gm))
  colnames(Pr) <- as.vector(outer(colnames(Gm), colnames(Td),
                                  function(g, t) paste0(t, ":", g)))
  cols <- cbind(Td, Gm, Pr)
  attr(cols, "covariate_terms") <- c(rep(name, ncol(Td)), rep("group", ncol(Gm)),
                                     rep(paste0(name, ":group"), ncol(Pr)))
  if (!is.null(lv)) attr(cols, "covariate_levels") <- lv
  list(same = FALSE, cols = cols, shares = shares)
}

# After the step 3: read the coefficients off the fit and attach the effect
# and its diagnostics as `fit$treatment_effect`.
.attach_class_causal <- function(fit, tr, ps, Cmat, gd = NULL) {
  sm   <- fit$sm
  beta <- sm$parameters$beta
  V    <- sm$parameters$V_robust %||% NULL
  eff  <- .class_causal_effects(beta, V, levels(tr$z),
                                if (isFALSE(gd$same)) gd)
  lev  <- levels(tr$z)
  overlap <- do.call(rbind, lapply(seq_along(lev), function(l) {
    p <- ps$P[, l]
    do.call(rbind, lapply(lev, function(g) data.frame(
      level = lev[l], group = g, min = min(p[tr$z == g]),
      median = stats::median(p[tr$z == g]), max = max(p[tr$z == g]),
      stringsAsFactors = FALSE)))
  }))
  fit$treatment_effect <- list(
    treatment   = tr$name,
    levels      = lev,
    proportions = eff$proportions,
    ate         = eff$ate,
    propensities = ps$P,
    weights     = ps$w,
    weight_summary = c(stats::quantile(ps$w, c(0, 0.01, 0.5, 0.99, 1)),
                       n_eff = sum(ps$w)^2 / sum(ps$w^2)),
    overlap     = overlap,
    balance     = .class_causal_balance(Cmat, tr$z, ps$w),
    propensity_coef = ps$coef,
    se_method   = sm$parameters$V_method %||% NA_character_,
    # One classification table per treatment group when step 1 let the
    # treatment act on the items (R/dif_step3.R); otherwise the one table.
    tables      = if (is.null(fit$step3_cn_groups)) "pooled" else "per group",
    # A multiple-group fit: whether the treatment is the group, and else the
    # groups' shares the effect is averaged over.
    groups      = if (!is.null(gd))
      list(treatment_is_group = gd$same, shares = gd$shares))
  fit
}

# The printout's block: the effect in words, one line per class and contrast,
# the assumptions and the diagnostics in a line each.
.print_treatment_effect <- function(te) {
  cat("---------------------------------------------------------\n")
  cat(sprintf("Effect of %s on class membership (inverse propensity weights)\n",
              te$treatment))
  cat("Class share had everyone had the level, minus had everyone had the reference:\n")
  a <- te$ate
  for (i in seq_len(nrow(a)))
    cat(sprintf("  %-14s Class %-2d %+7.3f (s.e. %.3f, p %s)\n",
                a$contrast[i], a$class[i], a$estimate[i], a$se[i],
                format.pval(a$p[i], digits = 2, eps = 1e-3)))
  if (isFALSE(te$groups$treatment_is_group)) {
    cat("Averaged over the groups' mix; the effect may differ by group.\n")
    cat("Classification error corrected with a table per group.\n")
  } else if (identical(te$tables, "per group"))
    cat("Classification error corrected with a table per treatment group.\n")
  cat("Assumes no unmeasured confounding and overlap.\n")
  flags <- character()
  pmin_own <- min(vapply(te$levels, function(l) {
    o <- te$overlap[te$overlap$level == l & te$overlap$group == l, ]
    o$min
  }, numeric(1)))
  if (pmin_own < 0.01)
    flags <- c(flags, sprintf("a case's propensity reaches %.3f (overlap)",
                              pmin_own))
  if (max(te$weights) > 20)
    flags <- c(flags, sprintf("weights reach %.0f", max(te$weights)))
  if (max(abs(te$balance$after)) > 0.1)
    flags <- c(flags, sprintf("a confounder stays %.2f SD apart",
                              max(abs(te$balance$after))))
  cat(if (length(flags)) sprintf("Check: %s. ", paste(flags, collapse = "; "))
      else "",
      "Diagnostics: $treatment_effect$overlap, $balance.\n", sep = "")
}
