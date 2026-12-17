# ------------------------------------------------------------------------------
# The Vuong-Lo-Mendell-Rubin test of K against K+1 classes (in a sweep's
# table, on the row of the larger model: .sweep_pairwise()).
#
# Two implementations are computed. Both take the eigenvalues of a matrix built
# from the score cross-products and the information of the two models; they
# differ only in which covariance of the parameters enters it — the ordinary one
# or the sandwich. The statistic 2(ll1 - ll0) is then referred to the weighted
# sum of one-degree-of-freedom chi-squares those eigenvalues define, whose tail
# is evaluated by Imhof's (1961) inversion integral.
#
# Vuong, Q. H. (1989). Likelihood ratio tests for model selection and
#   non-nested hypotheses. Econometrica, 57(2), 307-333. Theorem 3.3, eq. (3.6).
# Lo, Y., Mendell, N. R., & Rubin, D. B. (2001). Testing the number of
#   components in a normal mixture. Biometrika, 88(3), 767-778.
# Imhof, J. P. (1961). Computing the distribution of quadratic forms in normal
#   variables. Biometrika, 48(3/4), 419-426.
# Jeffries, N. O. (2003). A note on "Testing the number of components in a
#   normal mixture". Biometrika, 90(4), 991-994.
# ------------------------------------------------------------------------------

# ------------------------------------------------------------------------------
# 1. Imhof's inversion integral
# ------------------------------------------------------------------------------

# Upper-tail probability P(Q > q) for Q = sum_j lam_j * chisq_1, the weights
# `lam` real and possibly negative.
#
# This is Imhof (1961) eq. (3.2), p. 422, specialised to one degree of freedom
# and no non-centrality in every term — the same expression Lo et al. (2001)
# write as their eq. (13), p. 773, oriented to the upper tail:
#
#   P(Q > q) = 1/2 + (1/pi) * integral_0^Inf sin(theta(u)) / (u * rho(u)) du
#
# The integrand is 0/0 at u = 0; Imhof (3.3) supplies the limit, and it is
# written in below rather than left to a quadrature rule that happens not to
# evaluate there.
.imhof <- function(q, lam, eps = 1e-10) {
  lam <- lam[lam != 0]
  if (!length(lam)) return(if (q < 0) 1 else 0)

  # Far in the upper tail the integrand oscillates faster than any window the
  # quadrature below can resolve (period 4 pi / q), and the answer it returns
  # is its own rounding error: 0.0014 for a statistic of 21,849 against a
  # distribution of mean 18. Negative weights only lower Q, so Q never
  # exceeds max(lam) times a chi-square on the number of positive weights;
  # where that bound's tail is already negligible, so is P(Q > q).
  pos <- lam[lam > 0]
  if (length(pos) && q > 0 &&
      stats::pchisq(q / max(pos), df = length(pos), lower.tail = FALSE) < 1e-12)
    return(0)

  integrand <- function(u) {
    out <- numeric(length(u))
    at0 <- u == 0
    if (any(at0)) out[at0] <- 0.5 * sum(lam) - 0.5 * q
    if (any(!at0)) {
      uu    <- u[!at0]
      theta <- 0.5 * colSums(atan(outer(lam, uu))) - 0.5 * q * uu
      rho   <- exp(0.25 * colSums(log1p(outer(lam^2, uu^2))))
      out[!at0] <- sin(theta) / (uu * rho)
    }
    out
  }

  min(1, max(0, 0.5 + .imhof_integral(integrand, q, eps) / pi))
}

# The integral itself, accumulated over a finite window at a time rather than
# handed to `integrate(upper = Inf)`.
#
# Imhof (§3) truncates deliberately, and the reason shows up immediately here:
# the integrand decays only as u^(-(1 + m/2)) while oscillating, so with `m`
# small it is still oscillating perceptibly where a general-purpose rule has
# decided it has converged. Passing `upper = Inf` returns with message "OK" and
# an answer wrong in the third decimal for a single unit weight — the exact
# case the unit tests check against a chi-square on one degree of freedom.
# Application-sized weight vectors are nowhere near this badly behaved.
#
# For large u the arctangents saturate and theta'(u) -> -q/2, so the period
# settles at 4*pi/|q|. Integrating a fixed number of periods at a time keeps
# every sub-integral something a quadrature rule can see the shape of, and the
# window's contribution decays monotonically once the cancellation between
# half-periods takes over. Three consecutive negligible windows end it, rather
# than one, so that a window straddling a near-zero crossing cannot stop it
# early.
.imhof_integral <- function(integrand, q, eps) {
  step  <- if (abs(q) > 1e-8) 8 * 4 * pi / abs(q) else 1e3
  step  <- min(max(step, 10), 1e5)
  total <- 0
  a     <- 0
  quiet <- 0L
  for (i in seq_len(20000L)) {
    piece <- stats::integrate(integrand, a, a + step, subdivisions = 500L,
                              rel.tol = 1e-12, stop.on.error = FALSE)$value
    total <- total + piece
    if (abs(piece) < eps) {
      quiet <- quiet + 1L
      if (quiet >= 3L) break
    } else {
      quiet <- 0L
    }
    a <- a + step
  }
  total
}

# ------------------------------------------------------------------------------
# 2. The two W matrices
# ------------------------------------------------------------------------------

# Per-case scores and the Hessian of the summed log-likelihood, both by central
# differences on the step-one parameter vector, which is the unpenalised
# likelihood Vuong's theory is stated for.
#
# Returns NULL when the measurement model has no packable parameter vector.
#
# Packs via `.joint_pack()`/`.joint_ll_case()` (R/step3_variance.R), not the
# plain `.step1_pack()`/`.step1_ll_case()`: when `fit$sm` supplies class
# probabilities directly (a `group`/covariate structural model), theta1 has to
# include it and `ll` has to be the joint model's own log-likelihood, or `A`
# and the scores below describe a model nothing was ever optimised against.
# The joint functions fall through to the plain ones whenever `sm` is absent
# or inactive, so an ordinary LCA/LPA fit packs exactly as before.
#
# `finish_packing = TRUE` lets a fit with no structural model fall back on the
# packing the Newton-type finish uses (R/qn_pack.R), which covers the growth
# families `.step1_pack_mm()` does not: Psi through its log-diagonal Cholesky
# factor, residual variances as log standard deviations. The test only uses
# the eigenvalues of W, and a smooth one-to-one change of parameterisation
# leaves them unchanged, so the two packings give the same reference
# distribution wherever both exist. Only `.vlmr_pair()` asks for it.
.vlmr_pieces <- function(fit, finish_packing = FALSE) {
  X <- fit$data
  if (is.null(X)) return(NULL)
  # Missing predictors integrated out (R/fiml_predictors.R): the joint
  # packing below would complete them and score a different model.
  if (.fiml_onestep_fit(fit)) return(NULL)
  par     <- .joint_pack(fit)
  case_ll <- function(v) .joint_ll_case(fit, X, v)
  if ((is.null(par) || !length(par)) && finish_packing && is.null(fit$sm)) {
    lay <- .qn_mixture_layout(fit, NULL)
    if (!is.null(lay)) {
      par     <- lay$par
      case_ll <- function(v) logsumexp(
        .qn_mixture_logdens(.qn_mixture_unpack(fit, lay, v), lay, X, NULL),
        MARGIN = 1)
    }
  }
  if (is.null(par) || !length(par)) return(NULL)
  n <- nrow(X)
  w <- fit$sample_weights %||% rep(1, n)

  p <- length(par)
  h <- .step1_fd_step * pmax(1, abs(par))
  s <- vapply(seq_len(p), function(m) {
    a <- par; a[m] <- a[m] + h[m]
    b <- par; b[m] <- b[m] - h[m]
    w * (case_ll(a) - case_ll(b)) / (2 * h[m])
  }, numeric(n))
  dim(s) <- c(n, p)

  ll <- function(v) sum(w * case_ll(v))
  list(s = s, A = .step1_fd_hessian(ll, par), ll = ll(par), p = p, n = n)
}

# The eigenvalues of W for one of the two implementations.
#
# Vuong (1989, Theorem 3.3, eq. 3.6, p. 313) writes W with the information
# matrices post-multiplied. What is formed here is the pre-multiplied
# arrangement D^-1 M where his is M D^-1, with D block-diagonal; the two are
# similar, D^-1 M = D^-1 (M D^-1) D, so they carry identical eigenvalues, which
# is all the test uses. Vermunt (2024) prints the post-multiplied form with the
# two off-diagonal inverses transposed relative to Vuong; that reading is not
# conformable, and Lo et al. (2001, Theorem 1, p. 772) restate Vuong verbatim,
# so Vuong's is followed here.
#
# `B` is a sum of cross-products across cases, not a mean.
#
# The pseudo-inverse is not defensive coding. The larger model reproduces the
# smaller only by emptying or duplicating a class, and at every such point some
# parameters drop out of the likelihood, so A_H1 is singular by construction
# (Jeffries, 2003). That singularity is also why the eigenvalues are not quite
# the ones the theorem describes.
.vlmr_eigen <- function(a0, a1, version) {
  # "standard" is Vuong's own form, on the ordinary covariance; "robust"
  # substitutes the sandwich, a modification for which Vermunt (2024) reports
  # having found no theoretical justification in the literature. Both are
  # offered because both are in use; neither is a bug.
  B0  <- crossprod(a0$s)
  B1  <- crossprod(a1$s)
  B10 <- crossprod(a1$s, a0$s)
  Ai0 <- pinv(a0$A)
  Ai1 <- pinv(a1$A)

  W <- if (version == "standard") {
    rbind(cbind(-Ai1 %*% B1,      -Ai1 %*% B10),
          cbind( Ai0 %*% t(B10),   Ai0 %*% B0))
  } else {
    # "V^-1" is Vermunt's name for the sandwich itself, not an instruction to
    # invert anything further, and the minus signs of the Vuong form are
    # swallowed by the substitution of the robust variance for -A^-1.
    V1 <- Ai1 %*% B1 %*% Ai1
    V0 <- Ai0 %*% B0 %*% Ai0
    rbind(cbind( V1 %*% B1,      V1 %*% B10),
          cbind(-V0 %*% t(B10), -V0 %*% B0))
  }

  lam <- Re(eigen(W, only.values = TRUE)$values)
  lam <- lam[abs(lam) > 1e-8 * max(abs(lam))]
  # An orientation check, not an accuracy check, for Vuong's form only. At a
  # regular maximum B = -A and sum(lam) would be p1 - p0; a mixture is not
  # regular there, so only the sign is trusted. Vermunt's own examples miss
  # the count by several units. The robust form has no such anchor: its
  # orientation is fixed by the construction above (the larger model's block
  # positive), and a negative sum is a property of the sample -- a smaller
  # model badly misspecified, whose sandwich block then dominates (RECORDS,
  # "Part 69 B3 answer sheet", B2 1 v 2) -- so it is left as it is.
  if (version == "standard" && sum(lam) < 0) lam <- -lam
  lam
}

# ------------------------------------------------------------------------------
# 2b. The Satorra-Bentler / Asparouhov scaling factor for a nested comparison
#     under sampling weights or a complex survey design.
#
# c_m = tr(A_m^-1 B_m) / p_m (Satorra & Bentler, 1988; Asparouhov, 2005,
# "Sampling Weights in Latent Variable Modeling", Structural Equation
# Modeling 12(3), 411-434), built from the same step-one score/Hessian pieces
# the VLMR test above uses. `A` is the information matrix (the negated
# Hessian of the packed step-one log-likelihood); `B` is the crossproduct
# meat under simple weighting, or the PSU-aggregated survey meat when a
# design is declared.
#
# Returns NULL -- the caller's cue to refuse rather than compute -- wherever
# `.joint_pack()` (R/step3_variance.R) does: a structural model whose family
# has no unconstrained packing (`group_prevalence`), a fit that was not a
# genuine one-step joint EM (`n_steps != 1`, so `mm` and `sm` were never
# estimated under one shared E-step), or a measurement model with no
# unconstrained packing at all. Restricted to `mixture_model` fits: an
# `lta_model`'s state does not share `.joint_pack()`'s field names
# (`n_components`, `weights`), so calling it in would go straight to malformed
# output, never a clean NULL. LTAs go through `.lta_scaling_pieces()` below.
.scaling_pieces <- function(info) {
  if (!inherits(info$fit, "mixture_model")) return(NULL)
  pieces <- .vlmr_pieces(info$fit)
  if (is.null(pieces)) return(NULL)
  A <- -pieces$A
  B <- if (isTRUE(info$has_survey_design))
    compute_survey_B(pieces$s, info$strata, info$cluster)
  else
    crossprod(pieces$s)
  list(c = sum(diag(.psd_pinv(A) %*% B)) / pieces$p, p = pieces$p)
}

# The same c = tr(A^-1 B) / p that .scaling_pieces() computes, for an
# `lta_model`. Kept separate rather than folded into .scaling_pieces(): an LTA's
# state does not share .joint_pack()'s field names, so loosening that function's
# guard would produce malformed output rather than a clean NULL.
#
# The meat is the analytic score matrix, not a finite-difference one.
# .lta_score_matrix() (R/lta.R) is checked against central differences to 1e-5
# relative in tests/testthat/test-lta-refine.R, so differencing the scores again
# here would be slower and less accurate. Only `A` is numerical.
#
# Returns NULL wherever the packed vector is not the model's full free
# parameter vector. `.lta_par_packable()` (R/lta.R) already covers a
# covariate LTA, a mixture over chains, and a random intercept -- including a
# random intercept combined with covariates or a grouping variable, since
# .lta_score_matrix() covers all of it -- so what is left to catch here is a
# family whose measurement parameters are not all packed (`conditional`,
# which is gaussian_diag's free residual variances), or any later family
# whose count stops matching. A wrong number silently returned is worse than
# none.
.lta_scaling_pieces <- function(info) {
  if (!inherits(info$fit, "lta_model")) return(NULL)
  pieces <- .vlmr_lta_pieces(info$fit)
  if (is.null(pieces)) return(NULL)
  A <- -pieces$A
  B <- if (isTRUE(info$has_survey_design))
    compute_survey_B(pieces$s, info$strata, info$cluster)
  else
    crossprod(pieces$s)
  list(c = sum(diag(.psd_pinv(A) %*% B)) / pieces$p, p = pieces$p)
}

# `.vlmr_pieces()` for an `lta_model`: weighted case scores `s`, the Hessian
# `A` of the summed plain log-likelihood, `ll`, `p` and `n`, on the packing of
# `.lta_par_layout()`. Shared by the VLMR test and the scaling factor above.
#
# A chain with one status has no status posterior to score, so
# `.lta_score_matrix()` refuses it; its scores are taken here by central
# differences of `.lta_ll_case()`, as `.vlmr_pieces()` takes every mixture
# model's. The packing itself needs no change at one status: the initial-status
# block is empty and there are no transition rows. Without this the most common
# comparison, one status against two, could not be tested.
.vlmr_lta_pieces <- function(fit) {
  X <- fit$data
  if (is.null(X)) return(NULL)
  one_status <- fit$n_statuses == 1L && (fit$n_classes %||% 1L) == 1L &&
    is.null(fit$ri) && is.null(fit$delta_beta) && is.null(fit$tau_beta) &&
    class(fit$mm$models[[1]])[1] %in%
      c("bernoulli", "bernoulli_nan", "gaussian_diag", "gaussian_diag_nan",
        "gaussian_unit", "gaussian_unit_nan", "ordinal", "ordinal_nan")
  if (!one_status && !.lta_par_packable(fit)) return(NULL)

  layout  <- .lta_par_layout(fit)
  par     <- .lta_par_pack(fit, layout)
  p       <- length(par)
  if (!p || p != fit$n_params) return(NULL)
  n       <- nrow(X)
  w       <- fit$weights_vec %||% rep(1, n)
  case_ll <- function(v) .lta_ll_case(fit, X, v, layout)

  if (one_status) {
    h <- .step1_fd_step * pmax(1, abs(par))
    s <- vapply(seq_len(p), function(m) {
      a <- par; a[m] <- a[m] + h[m]
      b <- par; b[m] <- b[m] - h[m]
      w * (case_ll(a) - case_ll(b)) / (2 * h[m])
    }, numeric(n))
    dim(s) <- c(n, p)
  } else {
    # The analytic scores, checked against central differences to 1e-5
    # relative in tests/testthat/test-lta-refine.R.
    sc <- .lta_score_matrix(fit, X)
    if (is.null(sc) || isTRUE(sc$conditional) || ncol(sc$S) != p) return(NULL)
    s <- sweep(sc$S, 1, w, "*")
  }

  ll <- function(v) sum(w * case_ll(v))
  list(s = s, A = .step1_fd_hessian(ll, par), ll = ll(par), p = p, n = n)
}

# Which scaling-factor implementation a nested-model comparison needs.
.pieces_for <- function(info) {
  if (inherits(info$fit, "linked_model")) .link_scaling_pieces(info)
  else if (inherits(info$fit, "lta_model")) .lta_scaling_pieces(info)
  else .scaling_pieces(info)
}

# A pseudo-inverse for a matrix that is theoretically Fisher information and
# so should be positive semi-definite, even though the finite-difference
# Hessian feeding it is not guaranteed to be: mixture-model observed
# information is singular by construction wherever a class empties or
# duplicates (Jeffries, 2003, cited above), and short of that, a weakly
# identified direction can still return a small negative curvature. `pinv()`
# inverts such a direction rather than dropping it -- its SVD-based tolerance
# screens out only what is numerically zero, and a small but genuinely
# negative eigenvalue is not that. Information cannot be negative, so a
# non-positive eigenvalue here is treated as carrying none, rather than as a
# large one of the wrong sign: on a real 76-parameter weighted fit, one such
# direction inverted to a contribution to tr(A^-1 B) fifteen times any other
# and negative, which is what collapsed and flipped the sign of `c`.
#
# The matrix is taken to a unit diagonal first and scaled back afterwards, as
# .pinv_scaled() does (R/utils.R): the cutoff is relative to the largest
# eigenvalue, so on the raw matrix it would depend on the units of the data.
#
# A coordinate whose curvature is below 1e-20 of the largest is flat in
# floating point (a padded status's parameters, read by no case, sit near
# 1e-300) and is treated as the exact zero it stands for: left unscaled, its
# 1/s of ~1e150 would make the scaled matrix's largest eigenvalue that
# coordinate's, and the relative cutoff would then discard every real
# direction. Its off-diagonal entries are no larger than sqrt(A_ii A_jj) and
# are zeroed with it.
.psd_pinv <- function(A, tol = sqrt(.Machine$double.eps)) {
  A <- (A + t(A)) / 2
  dg <- abs(diag(A))
  flat <- is.finite(dg) & dg <= 1e-20 * max(dg[is.finite(dg)], 0)
  if (any(flat)) { A[flat, ] <- 0; A[, flat] <- 0 }
  s <- sqrt(abs(diag(A)))
  s[!is.finite(s) | s == 0] <- 1
  eg <- eigen(A / outer(s, s), symmetric = TRUE)
  d <- eg$values
  d_inv <- ifelse(d > tol * max(d), 1 / d, 0)
  (eg$vectors %*% diag(d_inv, nrow = length(d)) %*% t(eg$vectors)) / outer(s, s)
}

# Whether a fit's log-likelihood is a pseudo-likelihood that a plain
# likelihood-ratio-difference test is not asymptotically chi-square on: either
# a complex survey design was declared, or `weights` carries genuine sampling
# weights (not all 1, and not declared as frequencies -- a frequency of 10 is
# ten identical cases and its likelihood is a true likelihood).
.needs_scaling_correction <- function(info) {
  isTRUE(info$has_survey_design) ||
    (identical(info$weight_type, "sampling") && !all(info$weights == 1))
}

# ------------------------------------------------------------------------------
# 3. One K against K+1
# ------------------------------------------------------------------------------

# Returns a one-row list of LR, its degrees of freedom and sample size, the
# adjusted statistic, and per version the mean, sd and p-value of the
# reference distribution with the adjusted statistic's p-value; or a `reason`
# when the test cannot be computed.
#
# The adjusted statistic is Lo, Mendell & Rubin's (2001) finite-sample
# correction, LR / (1 + 1 / (df ln n)), referred to the same distribution;
# df is the difference in free parameters, n the number of cases.
.vlmr_pair <- function(fit0, fit1, versions) {
  na <- function(reason) list(reason = reason)

  lta <- c(inherits(fit0, "lta_model"), inherits(fit1, "lta_model"))
  if (any(lta) && !all(lta))
    return(na("an LTA can only be tested against another LTA"))
  if (!all(lta) &&
      (!inherits(fit0, "mixture_model") || !inherits(fit1, "mixture_model")))
    return(na("the test is available for mixture models and LTAs only"))
  if (is.null(fit0$data) || is.null(fit1$data) ||
      !identical(dim(fit0$data), dim(fit1$data)) ||
      !isTRUE(all.equal(fit0$data, fit1$data, check.attributes = FALSE)))
    return(na("the two models were not fit on the same data"))

  if (!any(lta) && (.fiml_onestep_fit(fit0) || .fiml_onestep_fit(fit1)))
    return(na(paste("a one-step fit with missing predictors integrated out",
                    "(`missing_predictors = \"fiml\"`) is not covered yet")))
  pieces <- if (all(lta)) function(f) .vlmr_lta_pieces(f)
            else function(f) .vlmr_pieces(f, finish_packing = TRUE)
  a0 <- pieces(fit0)
  a1 <- pieces(fit1)
  if (is.null(a0) || is.null(a1))
    return(na("this measurement model has no packable parameter vector"))
  if (a0$p + a1$p > .vlmr_max_params)
    return(na(sprintf("the two models have %d parameters between them (limit %d)",
                      a0$p + a1$p, .vlmr_max_params)))

  LR  <- 2 * (a1$ll - a0$ll)
  df  <- as.integer(fit1$metrics$n_params - fit0$metrics$n_params)
  n   <- a1$n
  adj <- if (isTRUE(df > 0)) LR / (1 + 1 / (df * log(n))) else NA_real_
  out <- list(LR = LR, df = df, n = n, adjusted = adj)
  for (v in versions) {
    lam <- .vlmr_eigen(a0, a1, v)
    out[[v]] <- list(mean = sum(lam),
                     sd   = sqrt(2 * sum(lam^2)),
                     p    = .imhof(LR, lam),
                     p_adjusted = if (is.na(adj)) NA_real_ else .imhof(adj, lam))
  }
  out
}

# Above this many parameters between the two models the O(p^2) Hessians stop
# being affordable, and the eigen-decomposition of the (p0 + p1) square W is no
# longer the cheap part either.
.vlmr_max_params <- 200L

# ------------------------------------------------------------------------------
# 4. The columns on a comparison table
# ------------------------------------------------------------------------------

# The pairs of a sweep's table that a test between neighbouring rows covers:
# row i (from the second on) holds the test of the model in row i - 1 against
# its own, so each row answers "does this K beat the one before it?" and the
# first row is NA. `pair_fn(fit0, fit1, i)` returns the test's result, or a
# list with a `reason` when it cannot be computed, which is passed on as a
# message naming the pair. Returns the per-row results, named by the row's K
# ("K3" holds 2 vs 3), the first entry NULL. Shared by the VLMR and BLRT
# columns (R/sweep_blrt.R), so the two keep one row rule.
.sweep_pairwise <- function(tab, models, pair_fn, what, unit = "classes",
                            rows = NULL) {
  n <- nrow(tab)
  detail <- vector("list", n)
  names(detail) <- paste0("K", tab$Classes)
  for (i in setdiff(rows %||% seq_len(n), 1L)) {
    f0  <- models[[paste0("K", tab$Classes[i - 1L])]]
    f1  <- models[[paste0("K", tab$Classes[i])]]
    res <- pair_fn(f0, f1, i)
    detail[i] <- list(res)
    if (!is.null(res$reason))
      message(sprintf("%s not computed for %d vs %d %s: %s.", what,
                      tab$Classes[i - 1L], tab$Classes[i], unit, res$reason))
  }
  detail
}

# Appends the VLMR columns to a fit table, on .sweep_pairwise()'s row rule:
# row K holds K - 1 against K, and the first row is NA. Returns the table with
# the columns added and the per-K detail attached as an attribute for the
# comparison object to carry.
.vlmr_augment <- function(tab, models, vlmr, unit = "classes") {
  versions <- switch(vlmr,
                     standard   = "standard",
                     robust     = "robust",
                     both       = c("standard", "robust"))
  n <- nrow(tab)
  LR <- p_std <- p_rob <- rep(NA_real_, n)
  detail <- .sweep_pairwise(tab, models,
                            function(f0, f1, i) .vlmr_pair(f0, f1, versions),
                            "VLMR", unit)
  for (i in seq_len(n)) {
    res <- detail[[i]]
    if (is.null(res) || !is.null(res$reason)) next
    LR[i] <- res$LR
    if (!is.null(res$standard)) p_std[i] <- res$standard$p
    if (!is.null(res$robust))   p_rob[i] <- res$robust$p
  }

  tab$VLMR_LR <- LR
  if ("standard" %in% versions) tab$VLMR_p <- p_std
  if ("robust" %in% versions)   tab$VLMR_p_robust <- p_rob
  attr(tab, "vlmr_detail") <- detail
  tab
}

# ------------------------------------------------------------------------------
# 5. One pair of fits
# ------------------------------------------------------------------------------

#' Vuong-Lo-Mendell-Rubin Test of K Against K + 1 Classes
#'
#' @description
#' Does one more class fit better? `vlmr_test()` compares two fits already in
#' hand. [`compare_mixtures()`] and [`compare_longitudinal()`] run the same
#' test on every row of a class sweep with `vlmr =`.
#'
#' It compares a mixture with one class fewer (`restricted`) against one with
#' an extra class (`full`), fitted to the same data, by the likelihood-ratio
#' statistic \eqn{2(\ell_1 - \ell_0)}{2 (LL_full - LL_restricted)} referred to the weighted sum of
#' chi-squares of Vuong (1989), as Lo, Mendell and Rubin (2001) proposed for
#' mixtures, and by their finite-sample adjusted statistic
#' \eqn{LR / (1 + 1 / (d \ln n))}{LR / (1 + 1 / (d log n))}, with \eqn{d} the difference in free
#' parameters and \eqn{n} the number of cases, referred to the same
#' distribution. It takes any pair of fits [`compare_mixtures()`] tests,
#' growth mixtures from [`fit_gmm()`] included, so a growth model's number of
#' classes can be tested on fits already in hand. It also takes two latent
#' transition models from [`fit_lta()`] that differ by one status, one status
#' against two included, with the same items, occasions and options otherwise
#' (`smoothing = 0` and `bayes_constants` all zero for a published
#' comparison).
#'
#' Read [`compare_mixtures()`]'s section on the test before relying on it: the
#' theorem behind the reference distribution does not hold at the point where
#' the larger mixture reduces to the smaller one, and neither version's
#' p-values are uniform under the null. BIC and [`blrt()`] are the better
#' guides. Fit both models without priors (`bayes_constants` all zero) when
#' the p-value is to be compared with a published one; the test is stated for
#' the plain likelihood.
#'
#' @param restricted The model with fewer classes (statuses, for an LTA).
#' @param full The model with one class (status) more, fitted to the same
#'   data.
#' @param version `"robust"` (the default) builds the reference distribution
#'   from the sandwich covariance; `"standard"` from the ordinary one, Vuong's
#'   own form (see [`compare_mixtures()`]).
#'
#' @return A list of class `"vlmr_test"`: `statistic` (\eqn{2 \Delta\ell}{2 * (LL_full - LL_restricted)}),
#'   `df`, `mean` and `sd` of the reference distribution, `p_value`,
#'   `adjusted` (the adjusted statistic) and `p_adjusted`, plus `version`,
#'   `ll_restricted`, `ll_full`, `n` and `classes` (the two numbers of
#'   statuses, for an LTA).
#'
#' @references
#' Lo, Y., Mendell, N. R., & Rubin, D. B. (2001). Testing the number of
#' components in a normal mixture. *Biometrika*, *88*(3), 767-778.
#'
#' Vuong, Q. H. (1989). Likelihood ratio tests for model selection and
#' non-nested hypotheses. *Econometrica*, *57*(2), 307-333.
#'
#' @seealso [`compare_mixtures()`], [`blrt()`].
#'
#' @examples
#' \donttest{
#' set.seed(1)
#' n <- 400
#' cls <- rbinom(n, 1, 0.5)
#' y <- outer(ifelse(cls == 1, 3, 1), rep(1, 4)) +
#'   outer(ifelse(cls == 1, 1, 0.2), 0:3) + matrix(rnorm(n * 4, 0, 0.7), n, 4)
#' off <- list(categorical = 0, latent = 0, variances = 0)
#' f1 <- fit_gmm(y, n_classes = 1, times = 4, random_effects = "none",
#'               family = "gaussian", n_init = 5, random_state = 1,
#'               bayes_constants = off)
#' f2 <- fit_gmm(y, n_classes = 2, times = 4, random_effects = "none",
#'               family = "gaussian", n_init = 5, random_state = 1,
#'               bayes_constants = off)
#' vlmr_test(f1, f2)
#' }
#' @export
vlmr_test <- function(restricted, full, version = c("robust", "standard")) {
  if (missing(restricted) || missing(full))
    stop("vlmr_test() compares two fits of the same model, one with a class ",
         "fewer: vlmr_test(fit_k_minus_1, fit_k). To test every K at once, ",
         "use compare_mixtures(vlmr = ) or compare_longitudinal(vlmr = ).",
         call. = FALSE)
  version <- match.arg(version)
  k0 <- restricted$n_components %||% restricted$n_statuses %||% NA_integer_
  k1 <- full$n_components %||% full$n_statuses %||% NA_integer_
  if (isTRUE(k1 <= k0))
    stop("`full` must have more classes than `restricted`; the arguments ",
         "look reversed.", call. = FALSE)
  .warn_duplicate_test(restricted, full)
  res <- .vlmr_pair(restricted, full, version)
  if (!is.null(res$reason))
    stop("The test cannot be computed: ", res$reason, ".", call. = FALSE)
  r <- res[[version]]
  out <- list(statistic = res$LR, df = res$df, mean = r$mean, sd = r$sd,
              p_value = r$p, adjusted = res$adjusted, p_adjusted = r$p_adjusted,
              version = version, ll_restricted = restricted$metrics$ll,
              ll_full = full$metrics$ll, n = res$n, classes = c(k0, k1),
              unit = if (inherits(full, "lta_model")) "statuses" else "classes")
  class(out) <- "vlmr_test"
  out
}

#' @export
print.vlmr_test <- function(x, ...) {
  cat(sprintf("\nVuong-Lo-Mendell-Rubin test, %s vs %s %s (%s)\n",
              x$classes[1], x$classes[2], x$unit %||% "classes", x$version))
  cat("---------------------------------------------------------\n")
  cat(sprintf("  LL: %.3f vs %.3f   2 x diff = %.3f   df = %d\n",
              x$ll_restricted, x$ll_full, x$statistic, x$df))
  cat(sprintf("  Reference distribution: mean %.3f, sd %.3f\n", x$mean, x$sd))
  cat(sprintf("  p = %s\n", format.pval(x$p_value, digits = 4, eps = 1e-4)))
  cat(sprintf("  Adjusted (Lo, Mendell & Rubin): %.3f, p = %s\n", x$adjusted,
              format.pval(x$p_adjusted, digits = 4, eps = 1e-4)))
  cat("\n")
  invisible(x)
}
