# ==============================================================================
# S3 3-Step Corrections (BCH and ML)
# ==============================================================================

get_modal_resp <- function(resp) {
  n <- nrow(resp)
  K <- ncol(resp)
  modal <- matrix(0, nrow = n, ncol = K)
  assigned_classes <- max.col(resp, ties.method = "first")
  # One-hot the modal class by index rather than a row loop. Also correct for
  # an empty `resp`, where `1:n` would have run over rows 1 and 0.
  modal[cbind(seq_len(n), assigned_classes)] <- 1
  return(modal)
}

# The step-two classification-error matrix of a three-step estimator.
#
# Step one fits a measurement model and step two turns its posteriors into an
# assigned-class variable W. That assignment is imperfect, and the third step
# needs to know how imperfect: `D[r, c] = P(W = r | true class = c)`, estimated
# as the posterior mass of class `c` that sits in cases assigned to `r`,
#
#     D[r, c] = sum_i A[i, r] resp[i, c] w_i / sum_i resp[i, c] w_i ,
#
# with `A` the assignment indicator -- the modal one-hot under
# `assignment = "modal"`, the posterior itself under "proportional". As in
# fit_bch() and fit_ml(), the *true* class is never observed, so its column
# weights are always the posteriors; only `A` changes with the rule. Rows are
# the assigned class and COLUMNS ARE THE TRUE CLASS, so columns sum to one.
#
#   ORIENTATION. This is the transpose of fit_ml()'s `C_row_norm` below, whose
#   rows are the true class. The two matrices are built from the same numbers
#   and neither is symmetric, so handing one where the other is wanted is
#   silent and wrong. Transpose deliberately at any point where they meet.
#
# The third step wants `D` as fixed multinomial logits with the last assigned
# category as the reference, `log(D[r, c] / D[K, c])`. A cell that is exactly
# zero makes that logit undefined, so `zero_floor` regularises it. Any value
# is arbitrary: the default 1e-6 is small enough to leave every other cell
# unchanged at the precision classification probabilities are reported to,
# while Nylund-Gibson, Grimm, Quirk and Furlong (2014) state 1e-4 in print.
# The argument is exposed rather than buried so that the choice, and the fact
# that it is a choice, is visible in the fitted object.
#
# `assigned`, when given, is the modal assignment to use instead of the one
# `resp` implies: an integer vector of assigned classes, one per row. The
# three-step variance differentiates `D` with respect to step 1's estimates,
# and the derivative of a modal table holds the assignments where they are --
# a small change to the posteriors must not move a case across a boundary, or
# the difference quotient measures the jump rather than the slope.
#
# Returns `D` (K x K) and `logits` (K x K, last row zero by construction).
#
# Reference
#   Nylund-Gibson, K., Grimm, R., Quirk, M., & Furlong, M. (2014). A latent
#     transition mixture model using the three-step specification. Structural
#     Equation Modeling, 21(3), 439-454.
.classification_error <- function(resp,
                                  assignment = c("proportional", "modal"),
                                  weights    = NULL,
                                  zero_floor = 1e-6,
                                  assigned   = NULL) {

  assignment <- match.arg(assignment)
  resp <- as.matrix(resp)
  K    <- ncol(resp)

  if (nrow(resp) == 0L) stop("`resp` has no rows.")
  if (!is.finite(zero_floor) || zero_floor <= 0 || zero_floor >= 1 / K) {
    stop("`zero_floor` must be a small positive probability.")
  }

  if (is.null(weights)) weights <- rep(1, nrow(resp))
  if (length(weights) != nrow(resp)) {
    stop("`weights` must have one entry per row of `resp`.")
  }

  A  <- if (assignment == "proportional") resp else if (is.null(assigned))
    get_modal_resp(resp) else diag(K)[assigned, , drop = FALSE]
  RW <- resp * weights

  # Rows the assigned class, columns the true class. See ORIENTATION above.
  D  <- t(A) %*% RW
  Nk <- colSums(RW)

  # A class carrying no posterior mass at all leaves its column 0/0. It cannot
  # be estimated from these data, so say nothing about it rather than emit NaN.
  empty <- Nk <= 0
  D[, !empty] <- sweep(D[, !empty, drop = FALSE], 2, Nk[!empty], "/")
  D[, empty]  <- 1 / K

  # Floor, then restore the column sums the floor disturbed. Every column sums
  # to one before this line, so a column with no floored cell is unchanged.
  D <- pmax(D, zero_floor)
  D <- sweep(D, 2, colSums(D), "/")

  dimnames(D) <- list(assigned = seq_len(K), class = seq_len(K))

  logits <- log(sweep(D, 2, D[K, ], "/"))
  dimnames(logits) <- dimnames(D)

  list(D = D, logits = logits)
}

# Apply the BCH Correction
#
# Implementation follows the proportional BCH correction of Vermunt (2010)
# and Bakk, Tekle & Vermunt (2013):
#
#   Step 1: Build the classification error matrix C from proportional assignment.
#           C[k,j] = sum_i resp[i,k] * resp[i,j] / sum_i resp[i,j]
#           Columns index the true class and sum to 1.
#
#   Step 2: BCH weight matrix D = t(inv(C))
#
#   Step 3: Apply to proportional (posterior) weights:
#           bch_resp = resp %*% D
#
#   Negative weights are retained; they are a mathematically necessary
#   feature of the BCH correction for poorly-separated classes (Bakk et al.,
#   2013) and must not be clipped to zero.
#
# The BCH weights for assigned-class variable `A` and step-1 posteriors `resp`.
# The classification error matrix C[j, k] = P(assigned approx j | true = k)
# has columns indexing the true class, each summing to 1. The true class is
# never observed, so its column weights are always the posteriors; only the
# assigned variable A changes with the rule. Writing it as A crossed with
# `resp` rather than A crossed with itself matters: a modal A has a single 1
# per row, so t(A) %*% A is diagonal and would make C the identity, turning
# the correction into a no-op. Under proportional assignment A *is* `resp` and
# the two expressions are the same matrix. The weights are A %*% t(C^{-1});
# negative weights are retained intentionally. Kept in one place because the
# step-1 term of the joint variance (R/step3_joint.R) differentiates them.
#
# With `groups` (the group of every case, a multiple-group fit's step 3:
# R/group_step3.R), the table is built and inverted within each group, as the
# ML correction's table per group is (Vermunt & Magidson, 2021).
.bch_weights <- function(resp, A, weights, groups = NULL) {
  if (!is.null(groups)) {
    out <- matrix(0, nrow(A), ncol(resp))
    for (h in unique(groups)) {
      r <- which(groups == h)
      out[r, ] <- .bch_weights(resp[r, , drop = FALSE], A[r, , drop = FALSE],
                               weights[r])
    }
    return(out)
  }
  C <- t(A) %*% (resp * weights)
  C <- sweep(C, 2, colSums(resp * weights), "/")
  A %*% t(pinv(C))
}

# A continuous outcome's BCH-weighted variance can come out at or below zero:
# the weights are signed, and where classes overlap a class's weighted sum of
# squares can be negative. The M-steps hold such a variance at a floor and
# flag it (`var_floored`); the weighted likelihood then has no interior
# maximum, so the fit stops here rather than report a variance at the floor
# or fail inside the standard errors.
.bch_check_variances <- function(sm) {
  subs <- if (inherits(sm, "nested")) sm$models else list(sm)
  hit  <- vapply(subs, function(m) isTRUE(any(m$var_floored)), logical(1))
  if (!any(hit)) return(invisible())
  spec <- vapply(subs[hit], function(m)
    if (inherits(m, "distal_continuous")) !identical(m$variances, "equal")
    else identical(m$variances, "class_specific"), logical(1))
  stop(paste0("The BCH-weighted variance of the outcome is not positive in ",
              if (any(spec)) "every class" else "the model",
              " (BCH weights are negative where classes overlap), so it has ",
              "no maximum on these data. Use ",
              if (any(spec)) "`variances = \"equal\"` or ",
              "`correction = \"ML\"`."), call. = FALSE)
}

fit_bch <- function(model_state, X, Y, assignment = "proportional",
                    max_iter = 1000, se = "robust") {

  if (inherits(model_state$sm, c("covariate", "distal_regression", "distal_pooled"))) {
    warning(paste(
      "BCH correction is not recommended for covariates or categorical distal outcomes.",
      "Vermunt (2010) and Bakk et al. (2013) show ML correction is preferred in this case,",
      "Consider correction = 'ML' instead."
    ))
  }

  # Complete missing covariates under the class-invariant Gaussian marginal
  # (endogenous-constrained-x; Sterba, 2014) so all cases are retained; a
  # missing distal outcome stays NA and is masked by the structural likelihood.
  Y <- complete_structural_covariates(model_state$sm, Y)

  weights <- model_state$sample_weights
  # Step 1's posteriors, with step 1's own class regression where it had one
  # (a multiple-group fit's, on the group: R/group_step3.R).
  e_res   <- .step1_e(model_state, X)
  resp    <- exp(e_res$log_resp)          # n x K posterior probabilities

  # The assignment rule decides what the classification-error matrix is a table
  # of. Under proportional assignment a case contributes its posterior
  # probability to every class; under modal it contributes 1 to its most likely
  # class and 0 elsewhere (Bolck, Croon & Hagenaars, 2004; Vermunt, 2010). Both
  # are consistent; they differ in finite samples because the modal table sits
  # closer to the identity, so inverting it applies a smaller correction.
  A <- if (assignment == "modal") get_modal_resp(resp) else resp

  # One table per group on a multiple-group fit (`step3_cn_groups`).
  bch_resp <- .bch_weights(resp, A, weights, model_state$step3_cn_groups)

  # A structural model whose missing predictors or outcome covariates are
  # listwise deleted keeps those cases in the BCH weights' classification
  # table and drops them from the weighted step 3 (`struct_keep`, set in
  # .add_structural()).
  s_keep <- model_state$struct_keep
  w_s    <- if (is.null(s_keep)) weights else weights * s_keep
  if (!is.null(s_keep)) bch_resp[!s_keep, ] <- 0

  # A nested structural model (class predictors with distal outcomes) is not
  # always solved by one M-step -- a block with class-specific variances takes
  # one conditional-maximisation cycle per call -- so the M-step is repeated on
  # the fixed weights until the BCH-weighted log-likelihood settles. That
  # per-case log-likelihood is what the fit reports, and its variance is the
  # case-clustered sandwich over the joint parameter vector (R/step3_joint.R).
  if (inherits(model_state$sm, "nested")) {
    wll <- function(sm) rowSums(bch_resp * log_likelihood(sm, Y))
    model_state$sm <- init_params(model_state$sm, Y, bch_resp)
    prev <- -Inf
    for (iter in seq_len(max_iter)) {
      model_state$sm <- m_step(model_state$sm, Y, bch_resp, weights = w_s)
      cur <- sum(w_s * wll(model_state$sm))
      if (abs(cur - prev) < 1e-10 * max(1, abs(prev))) break
      prev <- cur
    }
    .bch_check_variances(model_state$sm)
    model_state$lower_bound <- wll(model_state$sm)
    return(.attach_nested_step3_vcov(
      model_state, Y, bch_resp, NULL, w_s, se = se,
      strata = model_state$strata, cluster = model_state$cluster,
      X = X, assignment = assignment, bch_assign = A, w1 = weights))
  }

  # Sampling weights enter the outcome's estimates as they enter the table:
  # each case's BCH weights are multiplied by its sampling weight (Bolck,
  # Croon & Hagenaars, 2004, applied to a weighted sample). Without them the
  # weights are left out, which keeps unweighted fits on their old arithmetic.
  model_state$sm <- init_params(model_state$sm, Y, bch_resp)
  model_state$sm <- m_step(model_state$sm, Y, bch_resp,
                           weights = if (any(weights != 1)) w_s)
  .bch_check_variances(model_state$sm)

  # Compute and store the full sandwich variance-covariance matrix of the class
  # means. This only applies to distal_continuous (which stores $means);
  # categorical models do not store $means and are excluded by the guard below.
  # Raw BCH weights are used here (before sample-weight multiplication), as
  # required by the Wald test for equality of means.
  if (inherits(model_state$sm, "distal_continuous") &&
      !is.null(model_state$sm$parameters$means)) {
    Y_vec    <- as.numeric(Y[, 1])
    K        <- model_state$n_components
    mu       <- as.vector(model_state$sm$parameters$means)

    # Restrict to cases with an observed outcome. The m_step above masks the
    # same rows, so the means this covariance matrix belongs to are estimated
    # from these cases only; Nk must be recomputed on the mask rather than over
    # all rows, or the denominators would not match the weights in the sums.
    obs     <- is.finite(Y_vec)
    bch_obs <- bch_resp[obs, , drop = FALSE]
    Y_obs   <- Y_vec[obs]
    Nk      <- colSums(bch_obs)

    if (sum(obs) < 2L || any(abs(Nk) < 1e-8)) {
      # Leave Sigma_mu unset: .wald_omnibus_means() falls back to the SEs when
      # it is NULL, whereas a matrix of zeros would be taken at face value.
      model_state$sm$parameters$Sigma_mu <- NULL
    } else {
      Sigma_mu <- matrix(0, K, K)
      for (j in 1:K) {
        for (k in j:K) {
          cov_jk <- sum(bch_obs[, j] * bch_obs[, k] *
                          (Y_obs - mu[j]) * (Y_obs - mu[k])) /
            (Nk[j] * Nk[k])
          Sigma_mu[j, k] <- cov_jk
          Sigma_mu[k, j] <- cov_jk
        }
      }
      model_state$sm$parameters$Sigma_mu <- Sigma_mu
      model_state$sm <- .attach_bch_distal_pmv(model_state$sm, Y_vec,
                                               bch_resp, obs, weights)
    }
  }

  # distal_continuous_pooled's cov_theta used to be rebuilt here, and that copy
  # of the design was built over every row rather than over the rows with an
  # observed outcome that m_step actually fits -- so on data with a partly
  # missing outcome the covariance carried far more information than the
  # estimates did. m_step() now builds it alongside the coefficients, from the
  # same U, W and mask, and there is no second copy to drift.

  # A block the joint code can pack takes the joint BCH variance as its
  # one-block case: the case-clustered sandwich, plus under `se = "corrected"`
  # step 1's uncertainty carried through the rebuilt BCH weights
  # (R/step3_joint.R). A class regression or a categorical outcome takes the
  # sandwich under every `se`: the Hessian of the weighted M-step counts each
  # case fully in every class and runs 18-32% narrow. A continuous outcome
  # keeps the sandwich of its means built above unless `se = "corrected"` or
  # the fit has a survey design: that sandwich treats every case as its own
  # PSU, and with clusters it ran at a quarter of the clustered variance's
  # standard errors, so a design takes the joint one too. So do sampling or
  # frequency weights: the sandwich above is unweighted, while the joint one
  # weights the estimating equations as the estimates were weighted.
  if (.nested_packable(model_state$sm) &&
      (identical(se, "corrected") || isTRUE(model_state$has_survey_design) ||
       any(weights != 1) ||
       inherits(model_state$sm, c("covariate", "distal_pooled"))))
    model_state <- .attach_nested_step3_vcov(
      model_state, Y, bch_resp, NULL, w_s, se = se,
      strata = model_state$strata, cluster = model_state$cluster,
      X = X, assignment = assignment, bch_assign = A, w1 = weights)

  return(model_state)
}

# Apply the Maximum Likelihood (ML) Correction (Vermunt, 2010; Bolck et al., 2004)
#
# The core identity (Vermunt 2010, eq. 13) is:
#   P(a_i | z_i) = sum_k P(x=k | z_i) * P(a_i | x=k)
#
# P(a_i | x=k) is fixed from the proportional classification table built from
# step-1 posteriors:
#   C_prop[j,k]     = sum_i w_i * resp1[i,j] * A1[i,k]      (K x K)
#   C_row_norm[j,k] = C_prop[j,k] / sum_k C_prop[j,k]        = P(a=k | x=j)
#
# A1 is the assigned-class variable: resp1 itself under proportional assignment
# (where C_prop is symmetric), or the modal indicator under modal.
#
# For individual i under proportional (soft) assignment:
#   P(a_i | x=j) = sum_k resp1[i,k] * C_row_norm[j,k]
#
# The EM for the expanded dataset (K records per person, weight resp1[i,k]) gives:
#   Z_mat[i,k] = sum_j P(x=j | z_i) * C_row_norm[j,k]       (normaliser)
#   W[i,j]     = P(x=j | z_i) * (R %*% t(C_row_norm))[i,j]  (posterior weights)
#   where R[i,k] = resp1[i,k] / Z_mat[i,k]
#
# W sums to 1 per row and is passed to m_step as classification weights.
# Convergence LL = sum_i w_i * sum_k resp1[i,k] * log Z_mat[i,k].
.step3_em_handover <- 0.1

# fit_ml()'s search for a lone continuous outcome (see there): random starts,
# EM iterations each gets before the ranking, how many go on to convergence,
# the draws' own seed, and the cap on the finish that starts the climb from
# the shared-variance maximum when the variances are per class.
.step3_cont_starts      <- 20L
.step3_cont_stage1      <- 10L
.step3_cont_final       <- 2L
.step3_cont_seed        <- 20101L
.step3_alt_finish_maxit <- 50L

# A continuous distal outcome with a variance per class: the classes whose
# variance has shrunk below a thousandth of the outcome's own. The step-3
# likelihood has no upper bound there -- a class can sit on one value that
# many cases share, a floor of zeros say -- so such a class's mean is that
# value and its standard error carries no information. A thousandth is far
# below any variance a real class shows (the smallest on the book's floored
# outcomes is 0.06 of the total) and far above the 1e-5 the M-step stops at.
.step3_collapsed_classes <- function(sm, Y, w) {
  y  <- Y[, 1]; ok <- !is.na(y)
  wy <- w[ok]; y <- y[ok]
  m  <- sum(wy * y) / sum(wy)
  vy <- sum(wy * (y - m)^2) / sum(wy)
  which(sm$parameters$covariances[, 1] < 1e-3 * vy)
}

.warn_step3_collapsed <- function(sm, Y, w) {
  k <- .step3_collapsed_classes(sm, Y, w)
  if (!length(k)) return(invisible())
  # With outcome covariates the class's level is its intercept, which leads
  # beta_pooled (R/distal_continuous_pooled.R).
  b  <- sm$parameters$beta_pooled
  at <- if (is.null(b)) sm$parameters$means[k, 1] else b[1, k]
  warning(sprintf(paste0(
    "The outcome's variance in class %s has collapsed to almost 0: most of ",
    "that class's cases share one value, so its %s (%s) is that value, not ",
    "an estimate, and its standard error means nothing. Use correction = ",
    "\"BCH\" (the default for a continuous outcome) or variances = \"equal\"."),
    paste(k, collapse = ", "), if (is.null(b)) "mean" else "intercept",
    paste(format(round(at, 3) + 0), collapse = ", ")),
    call. = FALSE)
}

fit_ml <- function(model_state, X, Y, max_iter = 1000, abs_tol = 1e-10,
                   rel_tol = 0, se = "corrected",
                   assignment = "proportional") {

  if (inherits(model_state$sm, c("distal_continuous", "distal_continuous_regression"))) {
    warning(paste(
      "ML correction is not recommended for continuous distal outcomes.",
      "Bakk & Vermunt (2016) show BCH is preferred in this case,",
      "as ML requires strong distributional assumptions.",
      "Consider correction = 'BCH' instead."
    ))
  }

  # Retain every case. Missing covariates are completed under the class-invariant
  # Gaussian marginal (endogenous-constrained-x; Sterba, 2014), and a missing
  # distal outcome is left as NA and masked by the structural model's own FIML
  # likelihood. A class regression whose missing predictors are listwise
  # deleted (`struct_keep`, set in .add_structural()) keeps those cases in the
  # classification table and gives them weight zero in step 3 through `w_s`;
  # their completed values are then never used.
  # `missing_predictors = "fiml"` integrates over the missing predictors
  # instead (R/fiml_predictors.R); the completed values only start it.
  fiml    <- .fiml_active(model_state, Y, nested_ok = TRUE)
  Y_raw   <- Y
  Y       <- complete_structural_covariates(model_state$sm, Y)
  keep    <- rep(TRUE, nrow(Y))
  X_clean <- X[keep, , drop = FALSE]
  Y_clean <- Y[keep, , drop = FALSE]
  w_clean <- model_state$sample_weights[keep]
  s_keep  <- model_state$struct_keep
  w_s     <- if (is.null(s_keep)) w_clean else w_clean * s_keep
  # Step 3's own weights (inverse propensity weights, R/causal_class.R) weigh
  # the step-3 contributions only; the table below is built from `w_clean`.
  if (!is.null(model_state$step3_weights))
    w_s <- w_s * model_state$step3_weights[keep]

  # Keep the sub-model's survey design row-aligned with the retained cases so
  # that variance code running inside m_step (e.g. the covariate M-step) sees
  # strata and cluster vectors that match Y_clean.
  if (!is.null(model_state$sm$strata)) {
    model_state$sm$strata  <- model_state$sm$strata[keep]
    model_state$sm$cluster <- model_state$sm$cluster[keep]
  }

  if (nrow(X_clean) == 0) stop("All rows have missing covariates.")

  K <- model_state$n_components

  # Step 1: compute and freeze posteriors from the measurement model (with
  # step 1's own class regression, where it had one: .step1_e()).
  e_res_step1 <- .step1_e(model_state, X_clean)
  resp_step1  <- exp(e_res_step1$log_resp)        # n_clean x K

  # The assigned-class variable whose classification error the correction
  # inverts. Under proportional assignment it is the posterior itself; under
  # modal it is the indicator of the most likely class (Bolck, Croon &
  # Hagenaars, 2004; Vermunt, 2010). Everything downstream of the frozen
  # posteriors reads A1.
  A1 <- if (assignment == "modal") get_modal_resp(resp_step1) else resp_step1

  # Classification error matrix. Rows index the true class, which is never
  # observed and so is always weighted by the posteriors; columns index the
  # assigned variable A1, which is what the rule changes. As in fit_bch(), A1
  # must be crossed with `resp_step1` and not with itself -- a modal A1 has one
  # 1 per row, so t(A1) %*% A1 is diagonal and C_row_norm would come out as the
  # identity, leaving the correction with nothing to invert. Under proportional
  # assignment A1 is `resp_step1` and this is the same matrix as before.
  #
  # ORIENTATION. `C_row_norm` is the TRANSPOSE of .classification_error()'s
  # `D`, which is the same table written with the assigned class down the rows
  # and columns summing to one. Neither is symmetric. Whichever way round a
  # caller wants it, transpose on purpose rather than by assumption.
  C_prop     <- t(resp_step1 * w_clean) %*% A1            # K x K
  Nk         <- colSums(resp_step1 * w_clean)
  C_row_norm <- sweep(C_prop, 1, Nk, "/")                 # K x K, row-normalised
  # One table per group of a step-1 direct-effect covariate (R/dif_step3.R):
  # the same table, built within each group (.cn_grouped(), R/step3_variance.R).
  # A class regression reads it, alone or beside distal outcomes in a joint
  # model (a multiple-group fit's outcome, R/group_step3.R); add_covariates()
  # and add_outcome() set it.
  if (!is.null(model_state$step3_cn_groups)) {
    if (!inherits(model_state$sm, c("covariate", "nested")))
      stop("A classification table per group is available for a class ",
           "regression, alone or with distal outcomes.", call. = FALSE)
    C_row_norm <- .cn_grouped(resp_step1, A1, w_clean,
                              model_state$step3_cn_groups[keep])
  }

  # A categorical outcome without covariates under modal assignment: a case
  # enters step 3 only through its (assigned class, outcome) pair, so the
  # cases sharing a pair collapse to one row carrying their summed weight, at
  # most K (M + 1) rows. Every sum the EM, the finish and the curvature take is
  # the same sum grouped; the cases come back (`grp`) for the written-back
  # posteriors and for the sandwich's meat, whose design is the cases'.
  grp <- NULL
  if (inherits(model_state$sm, c("distal_pooled", "distal_regression")) &&
      NCOL(Y_clean) == 1L && all(A1 == 0 | A1 == 1)) {
    key  <- paste(max.col(A1, ties.method = "first"), Y_clean[, 1L])
    grp  <- match(key, unique(key))
    rep1 <- which(!duplicated(grp))
    full <- list(Y = Y_clean, A1 = A1, w = w_s)
    Y_clean <- Y_clean[rep1, , drop = FALSE]
    A1      <- A1[rep1, , drop = FALSE]
    w_s     <- as.vector(rowsum(w_s, grp, reorder = TRUE))
  }

  # A lone class regression whose predictors take few distinct values (a
  # treatment, a grouping variable, a handful of dummies): its step-3
  # log-likelihood, sum_i w_i sum_s A1[i, s] log Z(z_i)[s], reads the cases
  # only through each pattern's total weight and weighted mean assigned-class
  # row, so EM, the Newton finish and the curvature run on one row per pattern
  # with no approximation. The cases come back (`cfull`) for the written-back
  # posteriors, which depend on each case's own row, and for the variance,
  # whose meat is the cases'. Not with zero weights (listwise-deleted cases)
  # or a survey design, whose strata and clusters m_step() reads row by row,
  # and not under FIML, which reads every case's own raw predictors.
  cfull <- NULL
  if (is.null(grp) && !fiml && inherits(model_state$sm, "covariate") &&
      !inherits(model_state$sm, "nested") && all(w_s > 0) &&
      !isTRUE(model_state$sm$has_survey_design) &&
      !isTRUE(model_state$has_survey_design)) {
    key <- do.call(paste, c(as.data.frame(Y_clean), sep = "\r"))
    cg  <- match(key, unique(key))
    # With a table per group, a pattern must lie inside one group (it does
    # when the group's covariates are among the predictors, as add_covariates()
    # requires), so that the collapsed row reads one table.
    grp_ok <- !.cn_is_grouped(C_row_norm) ||
      all(tapply(C_row_norm$g, cg, function(x) all(x == x[1L])))
    if (max(cg) <= nrow(Y_clean) / 2 && grp_ok) {
      cfull   <- list(Y = Y_clean, A1 = A1, w = w_s, Cn = C_row_norm)
      C_row_norm <- .cn_rows(C_row_norm, !duplicated(cg))
      wp      <- as.vector(rowsum(w_s, cg, reorder = FALSE))
      A1      <- rowsum(A1 * w_s, cg, reorder = FALSE) / wp
      Y_clean <- Y_clean[!duplicated(cg), , drop = FALSE]
      w_s     <- wp
    }
  }

  # Initialise structural model.
  model_state$sm <- init_params(model_state$sm, Y_clean, A1)
  model_state$sm <- m_step(model_state$sm, Y_clean, A1, weights = w_s)

  if (fiml && !inherits(model_state$sm, "nested"))
    return(.fiml_step3(model_state, X_clean, Y_raw, A1, C_row_norm, w_s, se,
                       assignment, w_clean, resp_step1))

  # A categorical outcome is likewise a model of P(o | k), not of P(k), so its
  # class proportions are step 3's own parameters too: they start at the
  # assigned shares and are re-estimated at every M-step (Vermunt, 2010,
  # eq. 14), and the variance block below treats them as estimated.
  cat_out <- inherits(model_state$sm, c("distal_pooled", "distal_regression"))
  if (cat_out) pi_k_clean <- colSums(A1 * w_s) / sum(w_s)
  # A lone continuous outcome is a density f(y | k), not a model of P(k), so
  # step 3 has to carry the class proportions itself; they are re-estimated
  # with the outcome parameters at every M-step (Vermunt, 2010, eq. 14).
  cont_out <- inherits(model_state$sm, c("distal_continuous",
                                          "distal_continuous_pooled",
                                          "distal_continuous_regression"))
  if (cont_out) pi_step3 <- colSums(A1 * w_s) / sum(w_s)
  # Being step 3's own parameters, the sizes carry the latent prior every
  # joint fit gives them (.step3_prior_sizes()).
  a_lat <- .bayes_alpha(model_state$sm, "latent")
  # A lone normal outcome, with or without covariates of its own, has an
  # exact Newton finish (.step3_outcome_polish()), so its EM hands over to it
  # as a categorical outcome's does (below).
  cont_ex <- (inherits(model_state$sm, "distal_continuous") &&
                NCOL(Y_clean) == 1L) ||
    inherits(model_state$sm, "distal_continuous_pooled")

  prev_ll <- -Inf

  # `need_w = FALSE`: the log-likelihood alone, for ranking a search's points.
  step3_e <- function(sm, need_w = TRUE) {

    log_sm <- log_likelihood(sm, Y_clean)

    # E-step.
    #
    # For discrete outcomes (distal_pooled, distal_regression), the correct
    # ML EM formulation following Vermunt (2010, eq. 14) uses raw outcome
    # probabilities P(o_i|x=j) = exp(log_sm)[i,j] without row-normalisation:
    #   Z_mat[i,k] = sum_j pi_j * P(o_i|x=j) * C_row_norm[j,k]
    #   W_eff[i,j] = pi_j * P(o_i|x=j) * sum_k [resp1[i,k]/Z[i,k]] * C_norm[j,k]
    #   LL         = sum_i sum_k resp1[i,k] * log Z_mat[i,k]
    #
    # Continuous outcomes (distal_continuous*) use the same formulation with
    # the proportions pi_step3 estimated in step 3. Row-normalising the
    # densities instead would be the posterior under equal class sizes, which
    # pulls every ambiguous case toward the small classes.

    if (cont_out) {
      lsh   <- .row_max(log_sm)
      joint <- exp(log_sm - lsh) * rep(pi_step3, each = nrow(log_sm))
      Z_mat <- pmax(joint %*% C_row_norm, 1e-300)
      ll_case    <- rowSums(A1 * log(Z_mat)) + as.vector(lsh)
      current_ll <- sum(w_s * ll_case)
      if (!need_w) return(list(current_ll = current_ll))
      W <- joint * ((A1 / Z_mat) %*% t(C_row_norm))
    } else if (inherits(sm, c("distal_pooled", "distal_regression"))) {
      po_given_x <- exp(log_sm)                      # n_clean x K
      Z_mat      <- sweep(po_given_x, 2, pi_k_clean, "*") %*% C_row_norm
      ll_case    <- rowSums(A1 * log(pmax(Z_mat, 1e-300)))
      current_ll <- sum(w_s * ll_case)
      RC <- A1 / pmax(Z_mat, 1e-300)
      W  <- sweep(po_given_x, 2, pi_k_clean, "*") *
        (RC %*% t(C_row_norm))
    } else {
      lsh     <- .row_max(log_sm)
      sm_prob <- exp(log_sm - lsh)
      sm_prob <- sm_prob / rowSums(sm_prob)
      Z_mat   <- .cn_mult(sm_prob, C_row_norm)
      ll_case    <- rowSums(A1 * log(pmax(Z_mat, 1e-300)))
      # A nested model's log_sm is log P(k | z) plus the distal log-densities,
      # which do not sum to one over k, so the row normalisation above drops
      # log sum_k of them from the log-likelihood (W is unaffected: the
      # normaliser cancels in the ratio below). Put it back so the reported
      # value is the step-3 log-likelihood itself. rowSums(A1) is 1 under
      # either assignment rule.
      if (inherits(sm, "nested"))
        ll_case <- ll_case + as.vector(lsh) +
          log(rowSums(exp(log_sm - as.vector(lsh))))
      current_ll <- sum(w_s * ll_case)
      R <- A1 / pmax(Z_mat, 1e-300)
      W <- sm_prob * .cn_tmult(R, C_row_norm)
    }
    list(W = W, ll_case = ll_case, current_ll = current_ll)
  }

  # A categorical outcome's EM, and a lone normal outcome's
  # (`cont_ex`), hands over to the exact Newton finish below
  # once an iteration gains less than `.step3_em_handover`, rather than
  # crawling on to abs_tol; should the finish gain nothing from there, EM
  # resumes and runs to abs_tol as before (the `repeat` below).
  em_tol <- if (cat_out || cont_ex) max(abs_tol, .step3_em_handover) else abs_tol
  # `m_done` counts the M-steps across a hand-over, so that EM resumed from
  # the hand-over point runs on the same iteration budget as before.
  m_done <- 0L
  repeat {
  for (iter in seq_len(max_iter - m_done)) {

    e <- step3_e(model_state$sm)
    W <- e$W; ll_case <- e$ll_case; current_ll <- e$current_ll

    if (iter > 1 || m_done > 0L) {
      change <- current_ll - prev_ll
      denom  <- max(abs(prev_ll), 1e-9)
      if (is.na(change) || abs(change) < em_tol || abs(change / denom) < rel_tol) break
    }
    prev_ll <- current_ll

    model_state$sm <- m_step(model_state$sm, Y_clean, W, weights = w_s)
    m_done <- m_done + 1L
    if (cont_out) pi_step3 <- .step3_prior_sizes(W, w_s, a_lat)
    if (cat_out)  pi_k_clean <- .step3_prior_sizes(W, w_s, a_lat)
  }

  # EM stops a lone class regression short of the maximum (gradient ~1e-2); a
  # few Newton steps on the same penalised objective finish it, so the variance
  # attached below is evaluated at the estimate it describes. The E-step is
  # re-taken so the posteriors and log-likelihood written back match.
  if (max_iter > 0 && inherits(model_state$sm, "covariate")) {
    model_state$sm$parameters$beta <- .step3_newton_polish(
      model_state$sm$parameters$beta,
      .covariate_design(model_state$sm, Y_clean), A1, C_row_norm, w_s,
      .bayes_alpha(model_state$sm, "latent"),
      lay = .covariate_layout(model_state$sm))
    e <- step3_e(model_state$sm)
    W <- e$W; ll_case <- e$ll_case; current_ll <- e$current_ll
  }

  # A lone outcome's step-3 EM crawls where the likelihood is flat (a small
  # class): it stops on a per-iteration change below abs_tol while still short
  # of the maximum. The quasi-Newton finish on the same step-3 likelihood,
  # over (size logits, outcome parameters), takes it the rest of the way
  # (.step3_outcome_polish()). Kept only when it gains.
  #
  # A finish from the hand-over point that ends on a boundary is set aside and
  # EM resumes from where it handed over: along a logit with no finite maximum
  # (a category no member of a small class gives) the estimate is where the
  # climb stops, and the shortcut stops it sooner than EM run to abs_tol does,
  # 0.1 lower in log-likelihood on a 4% class with class-specific slopes.
  pol <- NULL
  if (max_iter > 0 && (cat_out || cont_out)) {
    pol <- .step3_outcome_polish(model_state$sm, Y_clean, A1, C_row_norm, w_s,
                                 if (cat_out) pi_k_clean else pi_step3)
    if (!is.null(pol) && isTRUE(pol$boundary) && em_tol > abs_tol) pol <- NULL
    # Likewise a finish that ends with a class variance collapsed onto one
    # value (.step3_collapsed_classes()): the likelihood has no maximum there,
    # the finish climbs further along it than EM does, and EM resumes from the
    # hand-over point, so that such a fit (reported with a warning) is where
    # EM to abs_tol leaves it.
    if (!is.null(pol) && cont_ex && em_tol > abs_tol &&
        identical(pol$sm$variances, "class_specific") &&
        length(.step3_collapsed_classes(pol$sm, Y_clean, w_s))) pol <- NULL
    if (!is.null(pol)) {
      model_state$sm <- pol$sm
      if (cat_out) pi_k_clean <- pol$pi else pi_step3 <- pol$pi
      e <- step3_e(model_state$sm)
      W <- e$W; ll_case <- e$ll_case; current_ll <- e$current_ll
    }
  }
  if (!is.null(pol) || em_tol <= abs_tol || max_iter == 0) break
  em_tol <- abs_tol
  }

  # A lone continuous outcome's step-3 likelihood has more than one maximum
  # when the outcome is far from normal within the classes (a floor of zeros,
  # a long tail): from the default start, the class moments under the assigned
  # classes, EM can settle tens of log-likelihood units below the top. So the
  # search starts from several places, as a measurement model's does:
  #   * with a variance per class, the shared-variance model's maximum with
  #     its variances freed there (EM's first steps from that point inflate a
  #     small class's variance and walk back to the default start's basin, so
  #     a capped quasi-Newton finish climbs first);
  #   * .step3_cont_starts random starts, the class means drawn from the
  #     observed values, each given .step3_cont_stage1 EM iterations, of which
  #     the best .step3_cont_final are climbed to abs_tol.
  # The draws use their own fixed seed and leave the session's stream as it
  # was, so the result is reproducible and calling this changes nothing else.
  # The highest end point wins, among those with no collapsed class
  # (.step3_collapsed_classes()): a variance shrinking onto one value raises
  # the likelihood without limit, so "higher" means nothing there. Only when
  # every start collapses is a collapsed solution reported, with a warning.
  # An outcome with covariates of its own (`distal_continuous_pooled`) has the
  # same maxima and takes the same search: a random start draws the class
  # intercepts, shifted by what the covariates add on average at the default
  # start's slopes, and keeps those slopes.
  if (max_iter > 0 && inherits(model_state$sm, c("distal_continuous",
                                                 "distal_continuous_pooled"))) {
    reg_out <- inherits(model_state$sm, "distal_continuous_pooled")
    cs <- identical(model_state$sm$variances, "class_specific")
    collapsed <- function(sm) cs && length(.step3_collapsed_classes(sm, Y_clean, w_s)) > 0
    polish <- function(sm, maxit = .qn_maxit) {
      p <- .step3_outcome_polish(sm, Y_clean, A1, C_row_norm, w_s, pi_step3,
                                 maxit = maxit)
      if (is.null(p)) return(sm)
      pi_step3 <<- p$pi
      p$sm
    }
    # `prev`: the last log-likelihood of a climb this one resumes, whose
    # M-steps (`climb_m`, set on return) come out of the same budget `n`.
    climb_m <- 0L; climb_ll <- -Inf
    climb <- function(sm, tol, n = max_iter, prev = -Inf) {
      m <- 0L
      for (it in seq_len(n)) {
        e <- step3_e(sm)
        if ((it > 1 || is.finite(prev)) && abs(e$current_ll - prev) < tol) break
        prev <- e$current_ll
        sm <- m_step(sm, Y_clean, e$W, weights = w_s)
        m <- m + 1L
        pi_step3 <<- .step3_prior_sizes(e$W, w_s, a_lat)
      }
      climb_m <<- m; climb_ll <<- prev
      sm
    }
    # The end points are ranked on the objective EM and the finish climb: the
    # step-3 log-likelihood plus the outcome's and the sizes' log-priors.
    lp3 <- .qn_sm_prior(model_state$sm, Y_clean, w_s)
    penal <- function(sm, pk) lp3(sm) + (a_lat / K) * sum(log(pmax(pk, 1e-300)))
    point <- function(sm) list(sm = sm, pi = pi_step3,
                               ll = step3_e(sm, FALSE)$current_ll + penal(sm, pi_step3))
    # A candidate taken to the maximum: EM to abs_tol, or with the exact
    # finish, EM to the hand-over point and the finish from there (EM to
    # abs_tol should the finish gain nothing).
    finish <- function(sm) {
      if (!cont_ex) return(climb(sm, abs_tol))
      sm <- climb(sm, .step3_em_handover)
      p  <- .step3_outcome_polish(sm, Y_clean, A1, C_row_norm, w_s, pi_step3)
      if (is.null(p) || collapsed(p$sm))
        return(climb(sm, abs_tol, max_iter - climb_m, climb_ll))
      pi_step3 <<- p$pi
      p$sm
    }
    first <- list(sm = model_state$sm, pi = pi_step3,
                  ll = current_ll + penal(model_state$sm, pi_step3))
    pi0 <- colSums(A1 * w_s) / sum(w_s)
    y_obs <- Y_clean[!is.na(Y_clean[, 1]), 1]
    v_obs <- stats::var(y_obs)

    # Stage 1: short climbs from the random starts.
    old_seed <- if (exists(".Random.seed", envir = globalenv(), inherits = FALSE))
      get(".Random.seed", envir = globalenv())
    set.seed(.step3_cont_seed)
    draws <- lapply(seq_len(.step3_cont_starts), function(r)
      sample(unique(y_obs), K, replace = length(unique(y_obs)) < K))
    if (is.null(old_seed)) rm(".Random.seed", envir = globalenv()) else
      assign(".Random.seed", old_seed, envir = globalenv())
    # The covariates' average contribution at the default start: the class
    # means of the outcome less the intercepts, size-weighted.
    shift <- if (reg_out) mean(y_obs) -
      sum(pi_step3 * first$sm$parameters$beta_pooled[1, seq_len(K)]) else 0
    stage1 <- lapply(draws, function(mu) {
      sm <- first$sm
      if (reg_out) sm$parameters$beta_pooled[1, seq_len(K)] <- mu - shift
      else sm$parameters$means[, 1] <- mu
      sm$parameters$covariances[, 1] <- v_obs
      pi_step3 <<- pi0
      point(climb(sm, abs_tol, .step3_cont_stage1))
    })
    stage1 <- Filter(function(x) is.finite(x$ll) && !collapsed(x$sm), stage1)
    stage1 <- stage1[order(-vapply(stage1, `[[`, 0, "ll"))]
    cands <- utils::head(stage1, .step3_cont_final)
    if (cs) {
      sm_eq <- first$sm
      sm_eq$variances <- "equal"
      sm_eq <- m_step(init_params(sm_eq, Y_clean, A1), Y_clean, A1, weights = w_s)
      pi_step3 <- pi0
      sm_eq <- climb(sm_eq, .step3_em_handover)
      sm_eq$variances <- "class_specific"
      cands <- c(list(point(polish(sm_eq, maxit = .step3_alt_finish_maxit))), cands)
    }
    # Stage 2: each candidate climbed to its maximum (finish()); without the
    # exact finish, the full quasi-Newton one is spent only on the end point
    # that is kept.
    ends <- lapply(cands, function(x) { pi_step3 <<- x$pi; point(finish(x$sm)) })
    ends <- Filter(function(x) is.finite(x$ll) && !collapsed(x$sm), ends)
    best <- if (length(ends)) ends[[which.max(vapply(ends, `[[`, 0, "ll"))]]
    first_ok <- !collapsed(first$sm)
    if (!is.null(best) && (!first_ok || best$ll > first$ll + 1e-6)) {
      pi_step3 <- best$pi
      sm_best <- polish(best$sm)
      e_best <- step3_e(sm_best)
      model_state$sm <- sm_best
      W <- e_best$W; ll_case <- e_best$ll_case; current_ll <- e_best$current_ll
    } else {
      model_state$sm <- first$sm; pi_step3 <- first$pi
    }
    .warn_step3_collapsed(model_state$sm, Y_clean, w_s)
  }

  # With max_iter = 0 the loop never ran: take one E-step at the start so the
  # posteriors and per-case log-likelihood written back below exist.
  if (max_iter == 0) {
    e <- step3_e(model_state$sm)
    W <- e$W; ll_case <- e$ll_case
  }

  # Back to one row per case (the collapse above); the variance below takes
  # its curvature on the collapsed rows and its meat on the cases.
  v3 <- list(Y = Y_clean, A1 = A1, w = w_s)
  if (!is.null(grp)) {
    Y_clean <- full$Y; A1 <- full$A1; w_s <- full$w
    W <- W[grp, , drop = FALSE]; ll_case <- ll_case[grp]
  }
  if (!is.null(cfull)) {
    Y_clean <- cfull$Y; A1 <- cfull$A1; w_s <- cfull$w; C_row_norm <- cfull$Cn
    e <- step3_e(model_state$sm)
    W <- e$W; ll_case <- e$ll_case; current_ll <- e$current_ll
  }

  if (max_iter > 0 && cont_out)
    model_state$sm <- .attach_step3_distal_vcov(
      model_state$sm, Y_clean, A1, C_row_norm, w_s, pi_step3, se,
      model_state$weight_type %||% "sampling", model_state = model_state,
      X = X_clean, assignment = assignment, w1 = w_clean)

  # ============================================================================
  # Variance estimation for structural models under ML step-3.
  #
  # The Q-function Hessian stored by m_step reflects only the expected
  # complete-data curvature, not the marginal LL curvature, which leads to
  # underestimation of variance.  The robust sandwich estimator is used instead
  # (Bakk, Oberski & Vermunt, 2014):
  #
  #   V = B^{-1} M B^{-1}
  #
  # where B = -H_marg is the Hessian of the marginal log-likelihood
  #   L(theta) = sum_i sum_k resp1[i,k] * log Z_mat[i,k]
  # and M = sum_i s_i s_i^T is the outer product of person-level scores.
  #
  # The covariate case is delegated to R/step3_variance.R, which computes B and
  # the scores in closed form rather than by numerical differentiation and adds
  # the second variance component the two distal branches below still omit: the
  # uncertainty carried over from step 1, which is estimated and not known.
  #
  # For distal_pooled the parameters form one joint vector and the corrected
  # variance is stored in $hessian (singular), which is where downstream
  # inference reads from.
  #
  # For distal_regression the parameters are class-specific; the marginal LL
  # Hessian is block-diagonal across classes.  The per-class sandwich is
  # computed independently for each class k and stored in $hessians[[k]]
  # (plural list), which is where downstream inference reads from.
  # ============================================================================

  # --- covariate (class-membership regression) --------------------------------
  #
  # Downstream inference reads $V_robust in preference to $hessian, so attaching
  # it here is enough.
  if (inherits(model_state$sm, "covariate")) {
    model_state <- .attach_step3_covariate_vcov(
      model_state, X_clean, Y_clean, A1, C_row_norm, w_s, se = se,
      assignment = assignment, w1 = w_clean)
  }

  # A covariate block inside a nested structural model shares its step-three
  # likelihood with the distal blocks, so the single-block formulas above do not
  # apply; the variance is taken over the joint parameter vector instead
  # (R/step3_joint.R). A block that file cannot pack keeps the naive Hessian,
  # labelled as such rather than reported as though it were corrected.
  # With a class predictor missing, the mean-fill estimate the EM above has
  # reached starts the joint FIML maximisation, which also takes the variance
  # (.fiml_nested_step3(), R/fiml_predictors.R).
  if (fiml && inherits(model_state$sm, "nested"))
    return(.fiml_nested_step3(model_state, X_clean, Y_raw, A1, C_row_norm, w_s,
                              se, assignment, w_clean))
  if (inherits(model_state$sm, "nested")) {
    model_state <- .attach_nested_step3_vcov(
      model_state, Y_clean, A1, C_row_norm, w_s, se,
      strata = model_state$strata[keep], cluster = model_state$cluster[keep],
      X = X_clean, assignment = assignment, w1 = w_clean)
    if (is.null(model_state$sm$parameters$vcov_joint) &&
        !is.null(model_state$sm$models[["predictor"]]) &&
        inherits(model_state$sm$models$predictor, "covariate"))
      model_state$sm$models$predictor$parameters$V_method <-
        "Q-function Hessian (uncorrected; covariate combined with a distal outcome)"
  }

  # --- distal_pooled / distal_regression (lone categorical outcome) ----------
  #
  # One sandwich over the joint vector (class-size logits, outcome
  # parameters): the sizes are estimated in step 3 too, so the outcome
  # parameters' variance is their block of it. distal_pooled stores that block
  # as one shared $hessian; distal_regression stores each class's own block in
  # $hessians[[k]], which is where downstream inference reads from.

  # The meat takes each case's score times its weight, w_i s_i, so that
  # without a design it is sum_i w_i^2 s_i s_i', the sampling-weight sandwich
  # the continuous and joint branches build. A case listwise deleted for a
  # missing outcome covariate is not in step 3: its `w_s` is zero, which
  # removes it from the curvature and the meat alike. Frequency weights enter
  # as sqrt(w_i), for sum_i w_i s_i s_i' (.meat_weights()).
  if (cat_out) {
    wtype   <- model_state$weight_type %||% "sampling"
    meat_fn <- function(S) .score_meat(S * .meat_weights(w_s, wtype),
                                       model_state$strata[keep],
                                       model_state$cluster[keep],
                                       isTRUE(model_state$has_survey_design),
                                       n = .meat_n(w_s, wtype))
    # The sandwich is taken on .qn_pack_sm()'s vector and written in the
    # layout the outcome's readers index (.store_categorical_vcov(),
    # R/twostep_variance.R). It used to be stored in the packing's own,
    # column-major order, which differs from the readers' as soon as the
    # outcome has three or more categories (or, class-specific, covariates
    # beside two or more logits).
    pooled <- inherits(model_state$sm, "distal_pooled")
    nm  <- if (pooled) "beta_pooled" else "betas"
    dm  <- dim(model_state$sm$parameters[[nm]])
    put <- function(sm, th) { sm$parameters[[nm]] <- array(th, dm); sm }
    # Step 1's share under `se = "corrected"`: the step-3 score summed over
    # the cases (one row each, the collapse above undone), at the step-3
    # estimates, for an assignment `A` and table `Cv` that step 1's moved
    # estimates produce. The class pieces do not involve step 1, so they are
    # computed once.
    step1 <- if (identical(se, "corrected")) function(B_inv) {
      K  <- length(pi_k_clean)
      pk <- pmax(pi_k_clean, 1e-12)
      d  <- .step3_cat_derivs(
        put(model_state$sm, as.vector(model_state$sm$parameters[[nm]])),
        Y_clean, log(pk[-K] / pk[K]))
      total <- function(A, Cv) {
        st <- .step3_cat_shares(d, A, Cv)
        colSums(w_s * Reduce(`+`, lapply(seq_len(K), function(k)
          st$Q[, k] * d$G[[k]])))
      }
      .nested_step1_term(model_state, X_clean, A1, w_clean, assignment,
                         B_inv, total)
    }
    V <- .step3_cat_vcov(
      model_state$sm, v3$Y, v3$A1, C_row_norm, v3$w, pi_k_clean,
      as.vector(model_state$sm$parameters[[nm]]), put,
      if (is.null(grp)) meat_fn else function(S) meat_fn(S[grp, , drop = FALSE]),
      se = se, step1 = step1)
    method <- attr(V, "method")
    if (is.na(method)) {
      .warn_step1_unavailable(model_state$mm,
                              reported = "the step-3 sandwich")
      method <- "Sandwich (step 3)"
    }
    attr(V, "method") <- NULL
    model_state$sm <- .store_categorical_vcov(model_state$sm, V)
    model_state$sm$parameters$V_method <- method
  }

  # The written-back posteriors are W itself, not a fresh recombination.
  #
  # Vermunt (2010, eq. 13) treats step 3 as a genuine LC model fit on an
  # expanded data set (K pseudo-records per case, the assigned-class variable
  # A1 as a fixed-response indicator, the covariates as predictors of x); see
  # this file's header comment. W is that model's own E-step posterior
  # P(x | a_i, z_i), aggregated back to one row per case by construction --
  # it is exactly what m_step() has been fitting the structural model against
  # every iteration, at whatever iterate the loop above converged to. There is
  # no second, independent posterior to compute here.
  #
  # `keep` is always all-TRUE ("Retain every case", above), so W already
  # covers every row of X and Y -- recomputing a posterior "for the full
  # data" by re-running the E-step on the raw indicators and recombining it
  # with the fitted covariate model, as this block used to do, is not a
  # second way of getting the same answer: the LC likelihood the EM loop
  # maximises is P(a_i | z_i), not a product of the indicators' own
  # measurement-model density and the classification-error term, so that
  # recombination does not correspond to any quantity Vermunt's derivation
  # defines. `internal/validation-tests/test-step3-prior-validation.R`
  # pins colMeans(W) on its benchmark (0.4419 / 0.2954 / 0.2627, to four
  # decimals); the old recombination did not reach those figures.
  #
  # A case deleted for a missing predictor was not in step 3, so it keeps its
  # step-1 posterior and contributes nothing to the step-3 log-likelihood.
  if (!is.null(s_keep)) {
    W[!s_keep, ]      <- resp_step1[!s_keep, , drop = FALSE]
    ll_case[!s_keep]  <- 0
  }
  model_state$log_resp    <- log(pmax(W, 1e-300))
  model_state$lower_bound <- ll_case

  return(model_state)
}

# The BCH counterpart of the ML step 3's V_pmv: the joint covariance of the
# class sizes, means and variances of a lone continuous outcome, for the
# effect sizes in outcome_contrasts(). Under BCH each is a weighted moment of
# the BCH weights a_ik, so the estimating equations per case are
#   pi:  a_ik - pi_k                        (every case in step 3)
#   mu:  o_i a_ik (y_i - mu_k)              (o_i: the outcome observed)
#   v:   o_i a_ik ((y_i - mu_k)^2 - v_k)    (class-specific), or the sum over
#        k of the same with one v           (equal variances)
# and the covariance is the sandwich A^-1 B A^-1 with the weights treated as
# known, as Sigma_mu above is: A is diagonal at the solution (N_k, the summed
# weights), B the cross-products of the equations. Its means block is Sigma_mu
# exactly. Left unset under sampling weights, whose meat Sigma_mu does not
# carry either, so effect sizes are refused there rather than mixed.
.attach_bch_distal_pmv <- function(sm, y, a, obs, weights = NULL) {
  K <- ncol(a)
  if (!is.null(weights) && any(abs(weights - 1) > 1e-12)) return(sm)
  p <- sm$parameters
  mu <- as.vector(p$means[, 1L])
  v  <- as.vector(p$covariances[, 1L])
  # A shared variance is stored once per class; the model says which it is.
  eq <- identical(sm$variances, "equal") || length(v) == 1L
  inc <- rowSums(abs(a)) > 0
  a   <- a[inc, , drop = FALSE]; o <- obs[inc]; yo <- ifelse(o, y[inc], 0)
  n   <- nrow(a)
  pk  <- colSums(a) / n
  R   <- outer(yo, mu, "-")                         # n x K, y_i - mu_k
  ao  <- a * o
  Pp  <- sweep(a, 2, pk, "-")
  Pm  <- ao * R
  Pv  <- if (eq) matrix(rowSums(ao * R^2) - o * v[1L], ncol = 1L)
         else ao * sweep(R^2, 2, v, "-")
  Nk  <- colSums(ao)
  Ad  <- c(rep(n, K), Nk, if (eq) sum(Nk) else Nk)
  Psi <- cbind(Pp, Pm, Pv)
  V   <- crossprod(Psi) / outer(Ad, Ad)
  # The (sizes, means, variances) layout, a shared variance repeated per class.
  iv  <- if (eq) rep(2L * K + 1L, K) else 2L * K + seq_len(K)
  idx <- c(seq_len(2L * K), iv)
  sm$parameters$V_pmv    <- V[idx, idx, drop = FALSE]
  sm$parameters$pk_step3 <- pk
  sm
}

# The ML step-3 covariance of a lone continuous outcome's parameters: the class
# means, or with covariates the regression coefficients. Step 3 estimates the
# class sizes and the outcome model together, so the outcome parameters'
# variance comes from the curvature of that joint likelihood,
#   l_i = sum_s a_is log sum_k pi_k f(y_i | k) C[k, s],
# and not from the M-step's weighted fit, which holds every case's class
# weights fixed and so understates it. `se = "hessian"` gives the inverse
# observed information; otherwise the sandwich H^-1 B H^-1 (White, 1982).
# `se = "corrected"` adds to the sandwich the second variance component of
# Bakk, Oberski & Vermunt (2014, eq. 17), the uncertainty carried over from
# step 1 through the assigned-class variable and the classification table
# (.nested_step1_term(), R/step3_joint.R); it needs `model_state` and the
# step-1 data `X`, with `w1` the weights step 1 and the table were built
# with. Frequency weights enter the meat as sqrt(w) (.meat_weights()).
.attach_step3_distal_vcov <- function(sm, Y, A1, Cn, w, pk, se,
                                      weight_type = "sampling",
                                      model_state = NULL, X = NULL,
                                      assignment = "proportional", w1 = w) {
  K   <- sm$n_components
  pk  <- pmax(pk, 1e-12)
  par <- c(log(pk[-K] / pk[K]), .qn_pack_sm(sm)$par)
  ia  <- seq_len(K - 1L)
  # The class-weighted outcome densities at `th`, shifted by their row
  # maximum. They do not involve step 1, so the step-1 term below, which
  # re-evaluates the step-3 scores at every perturbed step-1 estimate, reads
  # them from `memo` (the few points its scores are differenced at) rather
  # than recomputing them each time.
  memo <- NULL
  dens_at <- function(th) {
    key <- if (!is.null(memo)) paste(sprintf("%a", th), collapse = ",")
    if (!is.null(key) && !is.null(hit <- memo[[key]])) return(hit)
    a  <- c(th[ia], 0)
    p  <- exp(a - max(a)); p <- p / sum(p)
    ls <- log_likelihood(.qn_unpack_sm(sm, th[-ia]), Y)
    lsh <- .row_max(ls)
    out <- list(joint = sweep(exp(ls - lsh), 2, p, "*"), lsh = as.vector(lsh))
    if (!is.null(key)) memo[[key]] <<- out
    out
  }
  case_ll_at <- function(th, A, Cv) {
    d <- dens_at(th)
    rowSums(A * log(pmax(d$joint %*% Cv, 1e-300))) + d$lsh
  }
  case_ll <- function(th) case_ll_at(th, A1, Cn)
  idx  <- seq_along(par)
  # A lone normal outcome, with or without pooled and moderated covariates,
  # has its scores and curvature in closed form (.step3_cont_derivs(), read by
  # .step3_cat_info() as a categorical outcome's are). They replace central differences over every
  # parameter pair, about 4p^2 passes over the data, and agree with them to
  # the differences' own error.
  exact <- ((inherits(sm, "distal_continuous") && NCOL(Y) == 1L) ||
            inherits(sm, "distal_continuous_pooled")) && !.cn_is_grouped(Cn)
  if (exact) {
    dd  <- .step3_cont_derivs(sm, Y, par[ia])
    inf <- .step3_cat_info(sm, Y, A1, Cn, w, par[ia], dd,
                           .step3_cat_shares(dd, A1, Cn))
    H   <- inf$H
    h   <- 1e-4 * pmax(1, abs(par))
  } else {
  # Differenced scores at a tenth of the Hessian's steps, both resized where
  # a step is too coarse for its coordinate's standard error (a slope on a
  # covariate in large units; .fd_hessian_grad(), R/utils.R).
  grad <- function(x, hs) colSums(w * .qn_fd_scores(case_ll, x, idx, hs))
  H    <- .fd_hessian_grad(grad, par, inner = TRUE, opg = function(hs)
    colSums(w * .qn_fd_scores(case_ll, par, idx, hs)^2))
  h    <- attr(H, "h")
  }
  # The curvature is the penalised objective's, as the estimate is its
  # maximum: the sizes' latent prior and the outcome's own
  # (.qn_sm_prior_builder(); none for an outcome with covariates).
  hs <- .qn_sm_prior_builder(sm, Y, w)(sm)$h
  Hp <- matrix(0, length(par), length(par))
  Hp[ia, ia] <- .step3_size_prior_hessian(pk, .bayes_alpha(sm, "latent"))
  if (length(hs) == length(par) - length(ia))
    Hp[-ia, -ia] <- Hp[-ia, -ia] + diag(hs, length(hs))
  H    <- H + Hp
  S    <- if (exact) inf$S else .qn_fd_scores(case_ll, par, idx, h / 10)
  # Solved on a unit diagonal, so that a covariate's units cannot make it
  # look singular (.pinv_scaled(), R/utils.R).
  d  <- sqrt(abs(diag(H))); d[!is.finite(d) | d == 0] <- 1
  Hi <- tryCatch(solve(-H / outer(d, d)) / outer(d, d), error = function(e) NULL)
  if (is.null(Hi)) return(sm)
  # Under a survey design the meat sums the scores within each primary
  # sampling unit (.score_meat()); a plain outer product would treat every
  # case as its own unit and, with clustered classes, ran a third narrow.
  survey <- !is.null(model_state) &&
    isTRUE(model_state$has_survey_design) &&
    length(model_state$strata) == nrow(S) &&
    length(model_state$cluster) == nrow(S)
  M  <- if (survey)
    .score_meat(.meat_weights(w, weight_type) * S, model_state$strata,
                model_state$cluster, TRUE)
  else crossprod(.meat_weights(w, weight_type) * S)
  V  <- if (identical(se, "hessian")) Hi else Hi %*% M %*% Hi
  lab3 <- if (survey) "survey-linearized" else "robust"
  V_method <- if (identical(se, "hessian"))
    "Observed information (step 3)"
    else if (survey) "Survey-linearized sandwich (step 3)" else "Sandwich (step 3)"
  # Step 1's share: how the step-3 score moves when step 1's estimates move,
  # carried through step 1's own covariance. The scores are differenced at the
  # same steps as the meat's.
  if (identical(se, "corrected") && !is.null(model_state) && !is.null(X)) {
    total <- if (exact) function(A, Cv) {
      st <- .step3_cat_shares(dd, A, Cv)
      colSums(w * Reduce(`+`, lapply(seq_len(K), function(k)
        st$Q[, k] * dd$G[[k]])))
    } else function(A, Cv) colSums(w * .qn_fd_scores(
      function(th) case_ll_at(th, A, Cv), par, idx, h / 10))
    memo <- list()
    corr <- .nested_step1_term(model_state, X, A1, w1, assignment, Hi, total)
    memo <- NULL
    if (is.null(corr)) {
      .warn_step1_unavailable(model_state$mm)
    } else {
      V <- V + corr$V
      V_method <- sprintf(
        "Bakk-Oberski-Vermunt corrected (%s step 3, %s step 1)%s",
        lab3, corr$method, if (isTRUE(corr$fallback))
          "; step-1 Hessian was not positive definite" else "")
    }
  }
  # With covariates the coefficients lead .qn_pack_sm()'s vector, in the
  # layout the M-step's own `ses` and `cov_theta` use.
  if (inherits(sm, c("distal_continuous_pooled",
                     "distal_continuous_regression"))) {
    pooled <- inherits(sm, "distal_continuous_pooled")
    nb <- length(if (pooled) sm$parameters$beta_pooled else sm$parameters$betas)
    b  <- K - 1L + seq_len(nb)
    se_b <- sqrt(pmax(diag(V)[b], 0))
    if (pooled) {
      sm$parameters$cov_theta <- V[b, b, drop = FALSE]
      sm$parameters$ses       <- matrix(se_b, nrow = 1)
    } else {
      sm$parameters$ses[] <- se_b
    }
    sm$parameters$V_method <- V_method
    return(sm)
  }
  m  <- K - 1L + seq_len(K)
  sm$parameters$Sigma_mu <- V[m, m, drop = FALSE]
  sm$parameters$ses      <- matrix(sqrt(pmax(diag(V)[m], 0)), ncol = 1)
  # The whole matrix, carried to (sizes, means, variances) for the effect
  # sizes in outcome_contrasts(): that layout re-sorts by class block by block.
  to_pmv <- function(th) {
    a <- c(th[ia], 0); p <- exp(a - max(a)); p <- p / sum(p)
    u <- .qn_unpack_sm(sm, th[-ia])$parameters
    c(p, u$means[, 1L], rep_len(u$covariances[, 1L], K))
  }
  J <- vapply(idx, function(j) {
    a <- par; a[j] <- a[j] + h[j]
    b <- par; b[j] <- b[j] - h[j]
    (to_pmv(a) - to_pmv(b)) / (2 * h[j])
  }, numeric(3L * K))
  sm$parameters$V_pmv    <- J %*% V %*% t(J)
  sm$parameters$pk_step3 <- to_pmv(par)[seq_len(K)]
  sm$parameters$V_method <- V_method
  sm
}

# The quasi-Newton finish (.qn_finish(), R/qn_finish.R) on the ML step-3
# likelihood of a lone outcome, l_i = sum_s a_is log sum_k pi_k f(o_i | k)
# C[k, s] (Vermunt, 2010, eq. 14), over (size logits, .qn_pack_sm()'s outcome
# vector), with the outcome prior the M-step adds (.qn_sm_prior()). The
# densities are shifted by their row maximum, which adds the same constant to
# both sides since each row of A1 sums to one. Returns the finished
# structural model and class sizes, or NULL when the finish is unavailable or
# gains nothing over the EM point.
.step3_outcome_polish <- function(sm, Y, A1, Cn, w, pk, maxit = .qn_maxit) {
  K  <- length(pk)
  pq <- .qn_pack_sm(sm)
  if (is.null(pq) || !length(pq$par) || K < 2L) return(NULL)
  pk <- pmax(pk, 1e-12)
  ia <- seq_len(K - 1L)
  par0 <- c(log(pk[-K] / pk[K]), pq$par)
  kind <- c(rep("free", K - 1L), pq$kind)
  sizes <- function(th) { a <- c(th[ia], 0); p <- exp(a - max(a)); p / sum(p) }
  case_ll <- function(th) {
    ls  <- log_likelihood(.qn_unpack_sm(sm, th[-ia]), Y)
    lsh <- .row_max(ls)
    Z   <- sweep(exp(ls - lsh), 2, sizes(th), "*") %*% Cn
    rowSums(A1 * log(pmax(Z, 1e-300))) + as.vector(lsh)
  }
  # The outcome's prior and the sizes' latent prior, (alpha / K) sum log pi.
  lp <- .qn_sm_prior(sm, Y, w)
  al <- .bayes_alpha(sm, "latent")
  prior <- function(th) lp(.qn_unpack_sm(sm, th[-ia])) +
    (al / K) * sum(log(pmax(sizes(th), 1e-300)))
  v0 <- sum(w * case_ll(par0)) + prior(par0)
  # A categorical outcome's scores are exact (.step3_cat_derivs()), as are a
  # lone normal outcome's (.step3_cont_derivs()); a class-specific regression
  # outcome's are central differences. Either way the stopping rule is the one for
  # a differenced gradient, which ends the finish where it ended before the
  # scores were exact. Where EM already stopped at the maximum the
  # first iteration ends it.
  cat_out <- inherits(sm, c("distal_pooled", "distal_regression"))
  # A lone normal outcome has exact derivatives too (.step3_cont_derivs()),
  # and with them the same Newton finish.
  cont_ex <- ((inherits(sm, "distal_continuous") && NCOL(Y) == 1L) ||
              inherits(sm, "distal_continuous_pooled")) && !.cn_is_grouped(Cn)
  # Not from a point where a class variance has collapsed onto one value
  # (.step3_collapsed_classes()): there the likelihood has no maximum and the
  # quasi-Newton finish leaves such a fit where it always has.
  newton <- cont_ex && !(identical(sm$variances, "class_specific") &&
                         length(.step3_collapsed_classes(sm, Y, w)))
  hs_prior <- if (cont_ex) .qn_sm_prior_builder(sm, Y, w)
  # The finish asks for the scores and then the curvature at the same point;
  # the derivatives are taken once per point.
  at_x <- NULL; at_v <- NULL
  at <- function(th) {
    if (!identical(th, at_x)) {
      s <- .qn_unpack_sm(sm, th[-ia])
      d <- if (cont_ex) .step3_cont_derivs(s, Y, th[ia]) else
        .step3_cat_derivs(s, Y, th[ia])
      at_x <<- th
      at_v <<- list(sm = s, d = d, st = .step3_cat_shares(d, A1, Cn))
    }
    at_v
  }
  scores <- if (cat_out || cont_ex)
    function(th, idx) {
      v <- at(th)
      Reduce(`+`, lapply(seq_len(K), function(k)
        v$st$Q[, k] * v$d$G[[k]][, idx, drop = FALSE]))
    }
  # With the exact curvature in hand (.step3_cat_info(), one pass over the
  # data, plus the outcome prior's), the finish takes Newton steps from its
  # first iteration and rebuilds the curvature at each point it reaches, as
  # the growth mixture's does (R/structured_normal.R): fit_ml() hands it the
  # step-3 EM's point well before EM's own tolerance.
  curvature <- if (cat_out)
    list(after = 1L, hessians = 500L, refresh = TRUE, radius = 4,
         information = function(x, free) {
           v <- at(x)
           H <- .step3_cat_info(v$sm, Y, A1, Cn, w, x[ia], v$d, v$st)$H +
             .step3_cat_prior_hessian(v$sm, Y, K - 1L, w)
           H[ia, ia] <- H[ia, ia] + .step3_size_prior_hessian(sizes(x), al)
           -H[free, free, drop = FALSE]
         }) else if (newton)
    list(after = 1L, hessians = 500L, refresh = TRUE, radius = 4,
         information = function(x, free) {
           v <- at(x)
           H <- .step3_cat_info(v$sm, Y, A1, Cn, w, x[ia], v$d, v$st)$H
           H[-ia, -ia] <- H[-ia, -ia] + diag(hs_prior(v$sm)$h, length(x) - length(ia))
           H[ia, ia] <- H[ia, ia] + .step3_size_prior_hessian(sizes(x), al)
           -H[free, free, drop = FALSE]
         })
  r  <- tryCatch(.qn_finish(case_ll, w, par0, prior = prior, kind = kind,
                            scores = scores, gtol_stop = .qn_gtol_stop_fd,
                            curvature = curvature, maxit = maxit),
                 error = function(e) NULL)
  if (is.null(r) || !is.finite(r$value) || !is.finite(v0) || r$value <= v0)
    return(NULL)
  # `boundary`: a logit ended at or past the wall, so the likelihood has no
  # finite maximum along it and the estimate is wherever the climb stopped.
  list(sm = .qn_unpack_sm(sm, r$par[-ia]), pi = sizes(r$par),
       boundary = any(kind == "logit" & abs(r$par) >= .qn_wall))
}

# The ML step-3 sandwich of a lone categorical outcome. The per-case
# log-likelihood is l_i = sum_s a_is log sum_k pi_k P(o_i | k) C[k, s], and
# the class sizes pi are step 3's parameters as well as the outcome's, so the
# variance of the outcome parameters is their block of the sandwich over
# (size logits, outcome parameters); fixing the sizes at their estimate would
# treat them as known. `put(sm, theta)` writes an outcome vector back onto the
# structural model. Returns that block.
#
# The scores and the curvature are exact. With r_iks = pi_k f_ik C_ks / Z_is,
# the share of assigned class s's term that true class k carries, and g_ik,
# h_ik the gradient and Hessian of log(pi_k f_ik), the case's score is
# sum_k q_ik g_ik with q_ik = sum_s a_is r_iks, and its Hessian is
#
#   sum_s a_is [ sum_k r_iks (h_ik + g_ik g_ik') - m_is m_is' ],
#   m_is = sum_k r_iks g_ik
#
# (Louis, 1982, for this two-level mixture). Each g_ik and h_ik is a
# multinomial logit's (.step3_cat_derivs()). They replace central differences
# of the likelihood over every parameter pair, which cost 2p(p + 1) passes over
# the data and agree with these to the differences' own error.
#
# `se` picks the estimator as for a continuous outcome
# (.attach_step3_distal_vcov()): "hessian" the inverse observed information,
# "robust" the sandwich, "corrected" the sandwich plus step 1's share, which
# `step1(B_inv)` returns (.nested_step1_term()) or NULL when the measurement
# model cannot carry it. The block comes back with its label in
# attr(, "method").
.step3_cat_vcov <- function(sm, Y, A1, Cn, w, pk, theta0, put, meat,
                            se = "robust", step1 = NULL) {
  K   <- length(pk)
  pk  <- pmax(pk, 1e-12)
  ia  <- seq_len(K - 1L)
  inf <- .step3_cat_info(put(sm, theta0), Y, A1, Cn, w, log(pk[-K] / pk[K]))
  # The penalised objective's curvature: the outcome's prior and the sizes'.
  H <- inf$H + .step3_cat_prior_hessian(put(sm, theta0), Y, K - 1L, w)
  H[ia, ia] <- H[ia, ia] + .step3_size_prior_hessian(pk, .bayes_alpha(sm, "latent"))
  B_inv <- .pinv_scaled(-H)
  if (identical(se, "hessian")) {
    V <- B_inv
    method <- "Observed information (step 3)"
  } else {
    V <- B_inv %*% meat(inf$S) %*% B_inv
    method <- "Sandwich (step 3)"
  }
  if (identical(se, "corrected") && !is.null(step1)) {
    corr <- step1(B_inv)
    if (!is.null(corr)) {
      V <- V + corr$V
      method <- sprintf(
        "Bakk-Oberski-Vermunt corrected (robust step 3, %s step 1)%s",
        corr$method, if (isTRUE(corr$fallback))
          "; step-1 Hessian was not positive definite" else "")
    } else method <- NA_character_
  }
  out <- V[-ia, -ia, drop = FALSE]
  attr(out, "method") <- method
  out
}

# The case scores S (n x p, unweighted) and the weighted Hessian H of the
# step-3 likelihood over (size logits `a`, the outcome coefficients on `sm`).
.step3_cat_info <- function(sm, Y, A1, Cn, w, a, d = NULL, st = NULL) {
  K   <- sm$n_components
  ia  <- seq_len(K - 1L)
  d   <- d %||% .step3_cat_derivs(sm, Y, a)
  st  <- st %||% .step3_cat_shares(d, A1, Cn)
  n_p <- ncol(d$G[[1L]])
  S <- Reduce(`+`, lapply(seq_len(K), function(k) st$Q[, k] * d$G[[k]]))
  H <- matrix(0, n_p, n_p)
  for (k in seq_len(K)) {
    v <- w * st$Q[, k]
    H <- H + crossprod(d$G[[k]], v * d$G[[k]]) + d$hess(k, v)
  }
  p <- d$p[ia]
  H[ia, ia] <- H[ia, ia] - (diag(p, length(p)) - tcrossprod(p)) * sum(w * rowSums(st$Q))
  for (s in seq_len(ncol(A1))) {
    as <- w * A1[, s]
    if (!any(as != 0)) next
    R  <- sweep(st$J, 2, Cn[, s], "*") / st$Z[, s]
    Ms <- Reduce(`+`, lapply(seq_len(K), function(k) R[, k] * d$G[[k]]))
    H  <- H - crossprod(Ms, as * Ms)
  }
  list(S = S, H = H)
}

# The per-class pieces of a lone categorical outcome's step-3 likelihood at the
# size logits `a` (K - 1) and the outcome coefficients already on `sm`: the
# class sizes `p`, log f(o_i | k) (`logf`, n x K, missing outcomes 0), and for
# each class k the n x (K - 1 + q) matrix G[[k]] of gradients of
# log(pi_k f_ik) over (size logits, as.vector() of the coefficient array). The
# size logits' gradient is 1{j = k} - pi_j; the outcome's is the multinomial
# logit's, (1{o_i = m} - P_ikm) times the class's design row, zero where the
# outcome is missing. `hess(k, v)` is sum_i v_i h_ik over the outcome block
# (the size block's h is the same for every case and is added by the caller).
# Coefficient layouts: distal_pooled's (M-1) x (K + D) matrix, class k's
# design (1, z) meeting columns k and K + 1..K + D; distal_regression's
# K x (M-1) x (1 + D) array, class k's own slice.
.step3_cat_derivs <- function(sm, Y, a) {
  K  <- sm$n_components
  Y  <- as.matrix(Y)
  y  <- as.numeric(Y[, 1L])
  if (!all(is.na(y)) && min(y, na.rm = TRUE) == 0) y <- y + 1
  n  <- length(y)
  ok <- !is.na(y)
  aa <- c(a, 0); p <- exp(aa - max(aa)); p <- p / sum(p)
  pooled <- inherits(sm, "distal_pooled")
  B  <- if (pooled) sm$parameters$beta_pooled else sm$parameters$betas
  nq <- length(B)
  M  <- sm$max_val
  U  <- cbind(rep(1, n), if (ncol(Y) > 1L) complete_covariates(Y[, -1L, drop = FALSE]))
  D  <- ncol(U)
  Yoh <- if (nq) distal_one_hot(y, M)
  pos <- array(seq_len(nq), dim(B))
  logf <- matrix(0, n, K); G <- vector("list", K); P <- idx <- G
  for (k in seq_len(K)) {
    g <- matrix(0, n, K - 1L + nq)
    g[, seq_len(K - 1L)] <- rep(-p[-K], each = n)
    if (k < K) g[, k] <- g[, k] + 1
    if (nq) {
      # idx[[k]][m, d]: where class k's coefficient for category m + 1 and
      # design column d sits in as.vector(B).
      idx[[k]] <- if (pooled) pos[, c(k, K + seq_len(D - 1L)), drop = FALSE]
                  else matrix(pos[k, , ], M - 1L, D)
      Bk <- matrix(as.vector(B)[as.vector(idx[[k]])], M - 1L, D)
      P[[k]] <- distal_forward(U, Bk)
      logf[ok, k] <- log(pmax(pmin(P[[k]][cbind(which(ok), y[ok])], 1 - 1e-15), 1e-15))
      Rk <- (Yoh - P[[k]])[, -1L, drop = FALSE] * ok
      for (m in seq_len(M - 1L)) for (dd in seq_len(D))
        g[, K - 1L + idx[[k]][m, dd]] <- Rk[, m] * U[, dd]
    }
    G[[k]] <- g
  }
  hess <- function(k, v) {
    H <- matrix(0, K - 1L + nq, K - 1L + nq)
    if (!nq) return(H)
    v <- v * ok
    for (m in seq_len(M - 1L)) for (l in m:(M - 1L)) {
      cf  <- v * P[[k]][, m + 1L] * ((m == l) - P[[k]][, l + 1L])
      blk <- -crossprod(U, cf * U)
      r <- K - 1L + idx[[k]][m, ]; cc <- K - 1L + idx[[k]][l, ]
      H[r, cc] <- H[r, cc] + blk
      if (l != m) H[cc, r] <- H[cc, r] + t(blk)
    }
    H
  }
  list(p = p, logf = logf, G = G, hess = hess)
}

# The same pieces for a lone normal outcome, over (size logits,
# .qn_pack_sm()'s mean coefficients and log SDs s = log(v) / 2, one s when the
# variance is shared). Class k's mean is U_k theta: without covariates
# (distal_continuous) theta holds the class means and U_k picks the k-th; with
# them (distal_continuous_pooled) U_k is class k's design row of .distal_U(),
# its intercept, the pooled slopes and its own slopes on the moderated
# covariates. With r = y - U_k theta, the gradient of log f_ik is U_k r / v_k
# in theta and r^2 / v_k - 1 in s_k, and its curvature -U_k'U_k / v_k,
# -2 U_k' r / v_k and -2 r^2 / v_k in (theta, theta), (theta, s) and (s, s).
# A case missing the outcome has log f = 0 and no outcome gradient. With
# these, .step3_cat_shares() and .step3_cat_info() give the outcome's exact
# scores and curvature as they do a categorical outcome's.
.step3_cont_derivs <- function(sm, Y, a) {
  K  <- sm$n_components
  Y  <- as.matrix(Y)
  y  <- as.numeric(Y[, 1L])
  n  <- length(y)
  ok <- !is.na(y)
  y0 <- ifelse(ok, y, 0)
  aa <- c(a, 0); p <- exp(aa - max(aa)); p <- p / sum(p)
  v  <- rep_len(sm$parameters$covariances[, 1L], K)
  pooled <- inherits(sm, "distal_continuous_pooled")
  if (pooled) {
    th  <- as.vector(sm$parameters$beta_pooled)
    Z   <- complete_covariates(Y[, -1L, drop = FALSE])
    mod <- sm$moderated %||% integer(0)
    pl  <- setdiff(seq_len(ncol(Z)), mod)
    eq  <- !identical(sm$variances, "class_specific")
  } else {
    th <- sm$parameters$means[, 1L]
    eq <- identical(sm$variances, "equal")
  }
  L  <- length(th)
  # U_k: class k's columns of the design, n x L.
  design <- function(k) {
    U <- matrix(0, n, L)
    U[, k] <- 1
    if (pooled) {
      if (length(pl)) U[, K + seq_along(pl)] <- Z[, pl, drop = FALSE]
      for (j in seq_along(mod))
        U[, K + length(pl) + (j - 1L) * K + k] <- Z[, mod[j]]
    }
    U
  }
  np <- K - 1L + L + if (eq) 1L else K
  logf <- matrix(0, n, K); G <- vector("list", K); Rr <- G; Us <- G
  for (k in seq_len(K)) {
    U <- design(k)
    r <- (y0 - as.vector(U %*% th)) * ok
    Us[[k]] <- U; Rr[[k]] <- r
    logf[ok, k] <- -0.5 * (log(2 * pi * v[k]) + r[ok]^2 / v[k])
    g <- matrix(0, n, np)
    g[, seq_len(K - 1L)] <- rep(-p[-K], each = n)
    if (k < K) g[, k] <- g[, k] + 1
    g[, K - 1L + seq_len(L)] <- U * (r / v[k])
    g[, K - 1L + L + if (eq) 1L else k] <- (r^2 / v[k] - 1) * ok
    G[[k]] <- g
  }
  hess <- function(k, wv) {
    H  <- matrix(0, np, np)
    wv <- wv * ok
    r  <- Rr[[k]]; U <- Us[[k]]
    ib <- K - 1L + seq_len(L); is <- K - 1L + L + if (eq) 1L else k
    H[ib, ib] <- -crossprod(U, wv * U) / v[k]
    H[ib, is] <- H[is, ib] <- -2 * as.vector(crossprod(U, wv * r)) / v[k]
    H[is, is] <- -2 * sum(wv * r^2) / v[k]
    H
  }
  list(p = p, logf = logf, G = G, hess = hess)
}

# The Hessian of the outcome prior .qn_sm_prior() prices for a categorical
# outcome (R/distal_cat_prior.R), over (`off` size logits, then as.vector()
# of its coefficients). Zero for every other outcome model, which carries no
# such prior. `w` the case weights the prior's marginal is taken under.
.step3_cat_prior_hessian <- function(sm, Y, off, w = NULL) {
  B  <- if (inherits(sm, "distal_pooled")) sm$parameters$beta_pooled else
    sm$parameters$betas
  np <- off + length(B)
  H  <- matrix(0, np, np)
  if (!length(B)) return(H)
  s <- .distal_cat_prior_setup(sm, Y, w)
  if (is.null(s)) return(H)
  H[off + seq_along(B), off + seq_along(B)] <- .distal_cat_prior_derivs(sm, s)$H
  H
}

# A lone outcome's ML step 3 estimates the class sizes itself, so they carry
# the latent prior every joint fit gives them, (alpha / K) sum_k log pi_k:
# alpha / K pseudo-cases per class. The M-step's sizes under it, with W the
# step-3 E-step's weights and w the cases' weights; alpha = 0 is the plain
# weighted share.
.step3_prior_sizes <- function(W, w, alpha) {
  K <- ncol(W)
  (colSums(W * w) + alpha / K) / (sum(w) + alpha)
}

# That prior's Hessian over the K - 1 size logits, the last class the
# reference: -alpha (diag(p) - p p') on classes 1..K-1.
.step3_size_prior_hessian <- function(pk, alpha) {
  p <- pmax(pk, 1e-12)[-length(pk)]
  -alpha * (diag(p, length(p)) - tcrossprod(p))
}

# The posterior shares of .step3_cat_derivs()'s classes: J = pi_k f_ik (each
# row scaled by its largest f), Z = J C (pmax 1e-300), and Q, the q_ik that
# weight each class's gradient in a case's score; Q is the step-3 E-step's W.
.step3_cat_shares <- function(d, A1, Cn) {
  lf <- d$logf
  J  <- sweep(exp(lf - .row_max(lf)), 2, d$p, "*")
  Z  <- pmax(J %*% Cn, 1e-300)
  list(J = J, Z = Z, Q = J * ((A1 / Z) %*% t(Cn)))
}
