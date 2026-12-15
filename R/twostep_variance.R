# ==============================================================================
# Standard errors for the two-step estimator
# ==============================================================================
#
# A two-step fit (R/stepwise.R, `n_steps == 2`) holds the measurement model at
# its step-1 estimate theta1 and maximises the joint log-likelihood
#
#     L(theta1, theta2) = sum_i w_i log sum_k P(k | z_i; theta2) P(x_i | k; theta1)
#
# over the class-prediction coefficients theta2 alone. Treating theta1 as known
# understates the variance of theta2, because theta1 is itself an estimate
# whose sampling error propagates into the second step. The pseudo-maximum-
# likelihood variance (Gong & Samaniego, 1981), written for this estimator by
# Bakk & Kuha (2018, eq. 5), is
#
#     V = V2 + V1 ,   V2 = I22^{-1} ,   V1 = I22^{-1} I12' S11 I12 I22^{-1}
#
# with I the observed information of the joint log-likelihood at (theta1,
# theta2), partitioned by parameter block, and S11 the sampling variance of the
# step-1 estimate. V2 is what an analysis that takes theta1 as given reports;
# V1 is the part it omits, and it is not small when the classes are poorly
# separated (Bakk & Kuha, Table 2).
#
# I22 and I12 are differenced numerically from the joint log-likelihood. The
# measurement block enters that likelihood only through log P(x_i | k), which
# is fixed while theta2 moves, and the structural block only through
# log P(k | z_i), which is fixed while theta1 moves, so the two blocks are
# differenced separately rather than through one Hessian over the concatenated
# vector: I22 re-evaluates the structural densities alone, and I12 combines
# one pair of perturbed measurement densities per theta1 coordinate with one
# pair of perturbed structural densities per theta2 coordinate. S11 comes from
# .step1_variance() (R/step3_variance.R), the same estimator the three-step
# correction uses, restricted to the measurement-parameter block: with class
# predictors, theta1 is the item parameters only -- the step-1 class sizes
# are discarded and re-estimated as the intercepts of the predictor model
# (Bakk & Kuha, sec. 2.3) -- and the variance of that block is the
# corresponding block of the inverse step-1 information, not the inverse of
# the block. With a distal outcome the class sizes are not re-estimated: they
# enter P(k) in place of P(k | z_i), so theta1 is the item parameters plus the
# K-1 size logits, S11 is the whole of .step1_variance()'s matrix, and theta2
# is the outcome model on the packing the finish uses (.qn_pack_sm()).
#
# References
#   Bakk, Z., & Kuha, J. (2018). Two-step estimation of models between latent
#     classes and external variables. Psychometrika, 83(4), 871-892.
#   Gong, G., & Samaniego, F. J. (1981). Pseudo maximum likelihood estimation:
#     Theory and applications. The Annals of Statistics, 9(4), 861-869.

# The blocks of the joint information matrix a two-step covariate fit needs,
# by central differences on the second-difference step `.fd_hessian_step`
# (the scores share its perturbed densities). Returns H22 (p2 x p2) and H12
# (p1 x p2), both as second derivatives of the log-likelihood (negate for
# information), and the n x p2 matrix of case-level scores in theta2. H12 is
# NULL when the measurement model has no unconstrained packing. `pack` and
# `unpack` give theta2; on a structural model that does not supply the class
# probabilities (a distal outcome) the measurement side carries the step-1
# class sizes and theta1 is .step1_pack()'s vector, sizes included.
.twostep_information <- function(model_state, X, Y, w, pack = .step1_pack_sm,
                                 unpack = .step1_unpack_sm, h2 = NULL,
                                 round = 1L, cross = TRUE, block = NULL,
                                 closed = FALSE) {
  mm <- model_state$mm
  sm <- model_state$sm
  th2 <- pack(sm)
  p2  <- length(th2)
  if (is.null(h2)) h2 <- .fd_hessian_step * pmax(1, abs(th2))

  sizes <- !.supplies_class_probs(sm)
  A_of  <- function(ms) {
    A <- log_likelihood(ms$mm, X)
    if (sizes) A <- sweep(A, 2, log(pmax(ms$weights, 1e-300)), "+")
    A
  }
  A0   <- A_of(model_state)
  B_at <- function(v) log_likelihood(unpack(sm, v), Y)
  ll   <- function(A, B) sum(w * logsumexp(A + B, MARGIN = 1))

  # `closed`: H22, the scores and each class's structural derivatives from
  # one E-step in closed form (.twostep_closed_parts()), where every block
  # has analytic scores; the differenced route below where it does not.
  cp <- if (isTRUE(closed))
    .twostep_closed_parts(sm, Y, A0, w, th2, unpack)
  if (!is.null(cp))
    return(list(H22 = cp$H22, S2 = cp$S2,
                H12 = if (cross) .twostep_cross(model_state, X, w, A0,
                                                B_at(th2), cp$dB, sizes)))

  # One pair of perturbed structural densities per theta2 coordinate; the
  # scores and the cross block both read from these.
  Bp <- lapply(seq_len(p2), function(b) { v <- th2; v[b] <- v[b] + h2[b]; B_at(v) })
  Bm <- lapply(seq_len(p2), function(b) { v <- th2; v[b] <- v[b] - h2[b]; B_at(v) })

  S2 <- vapply(seq_len(p2), function(b)
    w * (logsumexp(A0 + Bp[[b]], MARGIN = 1) -
           logsumexp(A0 + Bm[[b]], MARGIN = 1)) / (2 * h2[b]),
    numeric(nrow(X)))
  dim(S2) <- c(nrow(X), p2)

  # H22: the four-point second difference of .step1_fd_hessian(), with the
  # measurement densities held fixed. A joint structural model's class-specific
  # log-density is the sum of its blocks' (`block`, the block of each
  # coordinate), so a pair of coordinates in two different blocks moves it by
  # the two single moves added: those corners are read off the single
  # perturbations above instead of a pass each over the data.
  B0  <- if (!is.null(block)) B_at(th2)
  H22 <- matrix(0, p2, p2)
  for (a in seq_len(p2)) {
    for (b in a:p2) {
      if (!is.null(block) && block[a] != block[b]) {
        H22[a, b] <- H22[b, a] <-
          (ll(A0, Bp[[a]] + Bp[[b]] - B0) - ll(A0, Bp[[a]] + Bm[[b]] - B0) -
             ll(A0, Bm[[a]] + Bp[[b]] - B0) + ll(A0, Bm[[a]] + Bm[[b]] - B0)) /
          (4 * h2[a] * h2[b])
        next
      }
      ea <- numeric(p2); ea[a] <- h2[a]
      eb <- numeric(p2); eb[b] <- h2[b]
      H22[a, b] <- H22[b, a] <-
        (ll(A0, B_at(th2 + ea + eb)) - ll(A0, B_at(th2 + ea - eb)) -
           ll(A0, B_at(th2 - ea + eb)) + ll(A0, B_at(th2 - ea - eb))) /
        (4 * h2[a] * h2[b])
    }
  }
  # A step too coarse for its coordinate's own standard error (a slope on a
  # covariate in large units): everything again at steps sized to the errors,
  # read off the larger of the curvature and the scores' outer product, until
  # they settle (.fd_refine_loop(), R/utils.R).
  if (round < 5L) {
    hr <- .fd_refine_steps(h2, pmax(abs(diag(H22)), colSums(S2^2 / pmax(w, 1e-300))))
    if (length(attr(hr, "refined")))
      return(.twostep_information(model_state, X, Y, w, pack, unpack,
                                  h2 = as.vector(hr), round = round + 1L,
                                  cross = cross, block = block))
  }

  # The cross block costs two passes of the measurement model per step-1
  # parameter; a caller that reads only step 2's information skips it.
  if (!cross) return(list(H22 = H22, H12 = NULL, S2 = S2))
  fin <- function(M) { M[!is.finite(M)] <- 0; M }  # a cell at -Inf both sides
  dB  <- lapply(seq_len(p2), function(b) fin((Bp[[b]] - Bm[[b]]) / (2 * h2[b])))
  list(H22 = H22, S2 = S2,
       H12 = .twostep_cross(model_state, X, w, A0, B_at(th2), dB, sizes))
}

# Step 2's information in closed form (.qn_frozen_sm_information(),
# R/qn_scores.R) on the packing `th2` = pack(sm) the variance is reported on.
# The closed form is built on .qn_pack_sm()'s packing; the two differ by a
# reordering, the class regression's recentring and, for a continuous
# outcome, a variance against its log standard deviation. With J = d th_qn /
# d th2 (differenced on the parameter map alone, no data), the scores are
# S J and the curvature J' H J plus g_a d2 th_qn,a / d th2^2 for each log
# standard deviation a, -2 g_a J_ab^2, g the data gradient: every other
# coordinate of the map is linear. On a 30,000-case joint model this
# replaces 4 x 31 passes of the structural model and their four-point
# differences (RECORDS.md, "The group two-step with an outcome: closed-form
# step-2 information"). NULL where a block has no analytic scores.
.twostep_closed_parts <- function(sm, Y, A0, w, th2, unpack) {
  q0 <- .qn_pack_sm(sm)
  if (is.null(q0)) return(NULL)
  n  <- nrow(A0)
  w  <- rep_len(w, n)
  L0 <- A0 + log_likelihood(sm, Y)
  post <- exp(L0 - logsumexp(L0, MARGIN = 1))
  post[!is.finite(post)] <- 0
  ci <- .qn_frozen_sm_information(sm, Y, post, w)
  if (is.null(ci) || ncol(ci$S) != length(q0$par)) return(NULL)
  map <- function(v) .qn_pack_sm(unpack(sm, v))$par
  if (length(map(th2)) != length(q0$par)) return(NULL)
  h <- 1e-6 * pmax(1, abs(th2))
  J <- vapply(seq_along(th2), function(b) {
    a <- th2; a[b] <- a[b] + h[b]
    z <- th2; z[b] <- z[b] - h[b]
    (map(a) - map(z)) / (2 * h[b])
  }, numeric(length(q0$par)))
  J <- matrix(J, length(q0$par))
  g <- colSums(w * ci$S)
  H22 <- crossprod(J, ci$H %*% J)
  for (a in which(q0$kind == "scale")) {
    b <- which.max(abs(J[a, ]))
    H22[b, b] <- H22[b, b] - 2 * g[a] * J[a, b]^2
  }
  list(H22 = (H22 + t(H22)) / 2,
       S2  = w * (ci$S %*% J),
       dB  = lapply(seq_along(th2), function(b)
         vapply(ci$U, function(U) as.vector(U %*% J[, b]), numeric(n))))
}

# The cross block H12 (p1 x p2) of the joint information, or NULL where the
# measurement model has no unconstrained packing. `A0` and `B0` are the
# measurement and structural class log-densities at the estimate and `dB` the
# structural ones' derivatives, one n x K matrix per theta2 coordinate.
.twostep_cross <- function(model_state, X, w, A0, B0, dB, sizes) {
  mm <- model_state$mm
  p2 <- length(dB)
  A_of <- function(ms) {
    A <- log_likelihood(ms$mm, X)
    if (sizes) A <- sweep(A, 2, log(pmax(ms$weights, 1e-300)), "+")
    A
  }
  # A mixture LTA standing in for the measurement model (R/lta_stepwise.R)
  # packs as one vector, its class weights included: those coordinates leave
  # L unmoved, so their rows of H12 are zero and S11 is the whole of step 1's.
  frozen <- inherits(mm, "lta_frozen")
  th1 <- if (sizes || frozen) .step1_pack(model_state) else .step1_pack_mm(mm)
  if (is.null(th1) || !length(th1)) return(NULL)
  un1 <- if (sizes) function(v) .step1_unpack(model_state, v) else
    if (frozen) function(v) list(mm = .step1_unpack(model_state, v)$mm) else
    function(v) list(mm = .step1_unpack_mm(mm, v))

  # Exact form of the cross derivative. theta1 moves the likelihood only
  # through A, theta2 only through B, so with post_ik the joint posterior,
  #   d2 ll / d th1_a d th2_b = sum_i w_i sum_k post_ik (dA_ika - dA_ia.) dB_ikb,
  # dA_ia. = sum_k post_ik dA_ika: each case's derivatives differenced on its
  # own densities, then summed. A four-point second difference of the summed
  # log-likelihood loses the cross term in rounding when it is tiny: at an
  # item probability on the boundary the true term is of order e^-|logit|,
  # the four-point value was rounding noise near 1e-7, and the step-1
  # variance of that coordinate (near 1e19 there) turned it into corrected
  # errors 6-342 times step 2's (RECORDS "D3 FIML on group fits").
  p1  <- length(th1)
  h1  <- .fd_hessian_step * pmax(1, abs(th1))
  L0  <- A0 + B0
  post <- exp(L0 - logsumexp(L0, MARGIN = 1))
  fin <- function(M) { M[!is.finite(M)] <- 0; M }  # a cell at -Inf both sides
  dB  <- lapply(dB, function(d) w * post * d)
  H12 <- matrix(0, p1, p2)
  # A latent transition model's A moves analytically: each column is a joint
  # log-probability whose gradient is the LTA's case score with that
  # component held (.lta_frozen_dA(), R/lta_stepwise.R), one pass per
  # component in place of two passes of the whole model per coordinate.
  # Without the weights in A (a class regression supplies the class
  # probabilities) their derivative comes off again.
  dA_all <- if (frozen && max(abs(mm$par - th1)) <= 1e-12)
    .lta_frozen_dA(model_state)
  dlw <- if (!is.null(dA_all) && !sizes) .lta_frozen_dlogw(model_state, h1)
  for (a in seq_len(p1)) {
    dA <- if (!is.null(dA_all)) {
      d <- matrix(dA_all[X[, 1L], , a], nrow(X))
      if (!is.null(dlw)) d <- sweep(d, 2, dlw[a, ], "-")
      d
    } else {
      va <- th1; va[a] <- va[a] + h1[a]
      vb <- th1; vb[a] <- vb[a] - h1[a]
      fin((A_of(un1(va)) - A_of(un1(vb))) / (2 * h1[a]))
    }
    dA <- dA - rowSums(post * dA)
    for (b in seq_len(p2)) H12[a, b] <- sum(dB[[b]] * dA)
  }
  H12
}

# Step 1's variance with its boundary coordinates treated as known. An item
# probability estimated at 1.000000 is a parameter on the edge of its space:
# it has no standard error (no test asserts one), its information is far
# below what the four-point second difference resolves at step h (rounding
# error about eps |ll| / h^2), and step 1's Hessian is then not positive
# definite, so .step1_variance() falls back to the outer product, whose
# entry there is the inverse of a squared score of order e^-2|logit| (near
# 1e19 on simulated group fits). Multiplied by the tiny cross term, that
# entry decided the corrected errors (RECORDS "D3 FIML on group fits"). A
# coordinate whose variance implies an information below that resolution,
# variance > h^2 / (eps |ll|), is held fixed, as the three-step's table
# derivative already holds it: on those fits every interior coordinate sat
# three or more orders of magnitude below the line and every boundary one
# eleven above it.
#
# `V` is the matrix whose coordinates are held fixed: d1's own, or step 1's
# design sandwich built around it (.twostep_design_terms()), which shares its
# unresolved coordinates.
.step1_drop_unresolved <- function(model_state, X, th1, w1, d1, V = d1$V) {
  D <- diag(d1$V)
  L <- sum(abs(w1 * .step1_ll_case(model_state, X, th1)))
  h <- .fd_hessian_step * pmax(1, abs(th1))
  u <- which(!is.finite(D) | D > h^2 / (.Machine$double.eps * max(L, 1)))
  if (length(u)) { V[u, ] <- 0; V[, u] <- 0 }
  V
}

# Whether a two-step fit's corrected variance is measured by sandwiches: under
# a survey design, or with sampling weights other than one. `w1` is step 1's
# weights: step 2's carry a zero for every case listwise deleted for a
# missing predictor, which is not a weight.
.twostep_design_on <- function(model_state, w1, survey) {
  isTRUE(survey) || (identical(model_state$weight_type %||% "sampling", "sampling") &&
                       any(w1 != 1))
}

# The two terms of a two-step corrected variance under a design or sampling
# weights (.twostep_design_on()), each step measured by its own sandwich as in
# a three-step (DECISIONS "Two-step under a design"): step 2's term is its
# design sandwich V2 (B2 - Hp) V2, the matrix `se = "robust"` reports, and
# step 1's variance is its own design sandwich (.step1_design_vcov(),
# R/step3_variance.R), with the coordinates d1 cannot resolve held fixed.
# The inverse information in either place treats every case as an
# independent draw. `S1` are step 1's case scores (carrying w1), `S2` step
# 2's (carrying w). Returns D2, the step-1 matrix S11 and a label.
.twostep_design_terms <- function(model_state, X, th1, w, w1, S1, S2, V2, Hp, d1,
                                  strata, cluster, survey) {
  wtype <- model_state$weight_type %||% "sampling"
  S  <- S2 * (.meat_weights(w, wtype) / pmax(w, 1e-300))
  D2 <- V2 %*% (.score_meat(S, strata, cluster, isTRUE(survey),
                            n = .meat_n(w, wtype)) - Hp) %*% V2
  D1 <- .step1_design_vcov(model_state, X, th1, S1, w1, d1$V, strata, cluster,
                           survey)
  list(D2 = (D2 + t(D2)) / 2,
       S11 = .step1_drop_unresolved(model_state, X, th1, w1, d1, D1 %||% d1$V),
       label = if (isTRUE(survey)) "survey-linearized" else "robust",
       step1 = !is.null(D1))
}

# The method label of a two-step corrected variance.
.twostep_method <- function(d1, des, tail = "") {
  sprintf("Two-step pseudo-ML (Bakk and Kuha, 2018; %s%s step 1%s)%s",
          if (is.null(des)) "" else paste(des$label, "step 2, "),
          if (!is.null(des) && des$step1) des$label else d1$method, tail,
          if (isTRUE(d1$fallback)) "; step-1 Hessian was not positive definite"
          else "")
}

# Variance-covariance matrix of a two-step covariate model.
#
# @param model_state Fitted two-step model: `mm` and `weights` at their step-1
#   values, `sm` the covariate model at the joint maximum.
# @param X Indicator matrix the measurement model was fitted to.
# @param Y Covariate data the structural model was fitted to.
# @param w Case weights of step 2.
# @param se One of "corrected", "robust", "hessian".
# @param w1 Case weights of step 1: `w` except where cases missing a class
#   predictor are listwise deleted, which weigh zero in `w` only.
#
# @return A list with `V` (the K*D square covariance matrix, the anchored class
#   padded with zeros) and `method`, a label naming the estimator used.
.twostep_covariate_vcov <- function(model_state, X, Y, w, se = "corrected",
                                    w1 = w) {
  K  <- model_state$n_components
  sm <- model_state$sm
  D  <- ncol(sm$parameters$beta)

  # The anchor is row K here as in .step3_covariate_vcov(): every caller runs
  # before sort_model_classes(), which re-anchors beta and this matrix together.
  pad <- function(V) {
    out <- matrix(0, K * D, K * D)
    if ((K - 1L) * D > 0L)
      out[seq_len((K - 1L) * D), seq_len((K - 1L) * D)] <- V
    out
  }
  if (K < 2L || D < 1L)
    return(list(V = matrix(0, K * D, K * D), method = "None (no free parameters)"))

  info <- .twostep_information(model_state, X, Y, w)
  # theta2 maximises the likelihood plus the latent prior the class regression
  # is fitted with, so its information carries the prior's curvature too (the
  # note above .step3_scores(), R/step3_variance.R). th2 is .step1_pack_sm()'s
  # order, beta recentred on row K, which is the helper's.
  beta0 <- sweep(sm$parameters$beta, 2, sm$parameters$beta[K, ], "-")
  Hp   <- .covariate_prior_derivs(beta0, .covariate_design(sm, Y),
                                  .bayes_alpha(sm, "latent"), w)$hessian
  V2   <- .pinv_scaled(-(info$H22 + Hp))
  V2   <- (V2 + t(V2)) / 2

  if (identical(se, "hessian"))
    return(list(V = pad(V2), method = "Two-step observed information (step 2 only)"))

  if (identical(se, "robust")) {
    survey <- isTRUE(sm$has_survey_design) && length(sm$strata) == nrow(X) &&
      length(sm$cluster) == nrow(X)
    # The scores carry w; a frequency weight's meat takes sqrt(w) instead
    # (.meat_weights()), and counts cases rather than rows.
    wtype <- model_state$weight_type %||% "sampling"
    S2 <- info$S2 * (.meat_weights(w, wtype) / pmax(w, 1e-300))
    D2 <- V2 %*% (.score_meat(S2, sm$strata, sm$cluster, survey,
                              n = .meat_n(w, wtype)) - Hp) %*% V2
    return(list(V = pad((D2 + t(D2)) / 2),
                method = sprintf("Two-step sandwich (%s)",
                                 if (isTRUE(sm$has_survey_design))
                                   "survey-linearized" else "robust")))
  }

  # --- The step-one term ------------------------------------------------------
  th1 <- .step1_pack(model_state)
  if (is.null(info$H12) || is.null(th1) || !length(th1))
    return(list(V = pad(V2),
                method = paste("Two-step observed information (step 2 only);",
                               "step-1 term unavailable for this measurement model"),
                step1_unavailable = TRUE))

  p1 <- length(th1)
  d1_method <- if (p1 <= .step1_hessian_max) "hessian" else "outer"
  if (d1_method == "outer")
    message(sprintf(paste("Step-1 variance for the two-step standard errors",
                          "uses the outer-product estimator: the measurement",
                          "model has %d parameters (limit %d for the numerical",
                          "Hessian)."), p1, .step1_hessian_max))
  # The case scores are passed unevaluated: .step1_variance() reads them
  # only for the outer-product estimator, which a positive definite step-1
  # Hessian never reaches (one 2p-pass difference over every case, a second
  # of a 30,000-case corrected two-step). A design needs them either way.
  survey <- isTRUE(sm$has_survey_design) && length(sm$strata) == nrow(X) &&
    length(sm$cluster) == nrow(X)
  on  <- .twostep_design_on(model_state, w1, survey)
  S1  <- if (on) .step1_case_scores(model_state, X, th1, w1)
  d1  <- .step1_variance(model_state, X, th1,
                         if (on) S1 else .step1_case_scores(model_state, X, th1, w1),
                         w1, d1_method)
  des <- if (on) .twostep_design_terms(model_state, X, th1, w, w1, S1, info$S2,
                                       V2, Hp, d1, sm$strata, sm$cluster, survey)
  S1v <- if (is.null(des)) .step1_drop_unresolved(model_state, X, th1, w1, d1)
         else des$S11
  nm  <- nrow(info$H12)
  S11 <- S1v[seq_len(nm), seq_len(nm), drop = FALSE]

  V1 <- V2 %*% t(info$H12) %*% S11 %*% info$H12 %*% V2
  V  <- (if (is.null(des)) V2 else des$D2) + V1
  V  <- (V + t(V)) / 2

  list(V = pad(V), method = .twostep_method(d1, des))
}

# The outcome models the distal two-step variance covers: a lone continuous
# outcome (class means and variances), with or without covariates, and a lone
# categorical one (class logits), with or without covariates.
.twostep_distal_ok <- function(sm, Y) {
  if (inherits(sm, c("distal_continuous", "distal_continuous_pooled",
                     "distal_continuous_regression", "distal_regression")))
    return(TRUE)
  if (inherits(sm, "distal_categorical")) return(NCOL(Y) == 1L)
  inherits(sm, "distal_pooled")
}

# Where each coefficient of a categorical outcome sits in .qn_pack_sm()'s
# vector (as.vector(), column-major), listed in the order its readers index
# the outcome's Hessian: distal_pooled's (M-1) x L `beta_pooled` row by row,
# element (m, j) at (m - 1) * L + j, as its M-step, summary() and
# outcome_contrasts() read it; distal_regression's K x (M-1) x D `betas` class
# by class, each class's (M-1) x D block row by row, as its M-step stores
# `hessians[[k]]`. With one non-reference category and no covariate the two
# orders coincide, which is why a mismatch showed only with three or more
# categories.
.distal_reader_order <- function(sm) {
  p <- sm$parameters
  if (inherits(sm, "distal_pooled")) {
    B <- p$beta_pooled
    return(as.vector(t(matrix(seq_along(B), nrow(B), ncol(B)))))
  }
  if (inherits(sm, "distal_regression")) {
    b <- dim(p$betas)
    A <- array(seq_len(prod(b)), b)
    return(unlist(lapply(seq_len(b[1L]), function(k)
      as.vector(t(matrix(A[k, , ], b[2L], b[3L]))))))
  }
  NULL
}

# A categorical outcome's variance V, given in .qn_pack_sm()'s order, written
# where its readers look: distal_pooled's shared `hessian`, distal_regression's
# per-class `hessians[[k]]`, both in .distal_reader_order()'s layout.
.store_categorical_vcov <- function(sm, V) {
  o  <- .distal_reader_order(sm)
  Vr <- V[o, o, drop = FALSE]
  if (inherits(sm, "distal_regression")) {
    sm$parameters$V_outcome <- Vr
    b  <- dim(sm$parameters$betas)
    nk <- b[2L] * b[3L]
    for (k in seq_len(b[1L])) {
      ik <- (k - 1L) * nk + seq_len(nk)
      sm$parameters$hessians[[k]] <- -.pinv_scaled(Vr[ik, ik, drop = FALSE])
    }
  } else {
    sm$parameters$hessian <- -.pinv_scaled(Vr)
  }
  sm
}

# Variance-covariance matrix of a two-step distal outcome, on .qn_pack_sm()'s
# vector theta2, with the same three `se` choices as the covariate case. Step
# 2 maximises the joint likelihood plus the outcome's own prior
# (.qn_sm_prior()), so its curvature joins H22.
# Under "corrected", G = V2 I12' is d theta2_hat / d theta1 (the implicit
# function of step 2's score equations), V = V2 + G S11 G', and `Vq` is the
# joint covariance of (size logits, theta2): the sizes are step 1's, so their
# block is S11's and their covariance with theta2 is G S11. Under "hessian" and
# "robust" step 1 is taken as known and the size block is zero.
.twostep_distal_vcov <- function(model_state, X, Y, w, se = "corrected", w1 = w) {
  K   <- model_state$n_components
  sm  <- model_state$sm
  pk  <- function(s) .qn_pack_sm(s)$par
  th2 <- pk(sm)
  p2  <- length(th2)
  info <- .twostep_information(model_state, X, Y, w, pk, .qn_unpack_sm,
                               cross = !se %in% c("hessian", "robust"))
  lp   <- .qn_sm_prior(sm, Y, w)
  Hp   <- .step1_fd_hessian(function(v) lp(.qn_unpack_sm(sm, v)), th2,
                            .fd_hessian_step)
  V2 <- .pinv_scaled(-(info$H22 + Hp))
  V2 <- (V2 + t(V2)) / 2
  q  <- seq_len(K - 1L)
  joint <- function(V, Sqq = matrix(0, K - 1L, K - 1L),
                    C = matrix(0, p2, K - 1L))
    rbind(cbind(Sqq, t(C)), cbind(C, V))

  if (identical(se, "hessian"))
    return(list(V = V2, Vq = joint(V2),
                method = "Two-step observed information (step 2 only)"))

  if (identical(se, "robust")) {
    survey <- isTRUE(sm$has_survey_design) && length(sm$strata) == nrow(X) &&
      length(sm$cluster) == nrow(X)
    wtype <- model_state$weight_type %||% "sampling"
    S2 <- info$S2 * (.meat_weights(w, wtype) / pmax(w, 1e-300))
    D2 <- V2 %*% (.score_meat(S2, sm$strata, sm$cluster, survey,
                              n = .meat_n(w, wtype)) - Hp) %*% V2
    D2 <- (D2 + t(D2)) / 2
    return(list(V = D2, Vq = joint(D2),
                method = sprintf("Two-step sandwich (%s)",
                                 if (isTRUE(sm$has_survey_design))
                                   "survey-linearized" else "robust")))
  }

  th1 <- .step1_pack(model_state)
  if (is.null(info$H12) || is.null(th1) || !length(th1))
    return(list(V = V2, Vq = joint(V2),
                method = paste("Two-step observed information (step 2 only);",
                               "step-1 term unavailable for this measurement model"),
                step1_unavailable = TRUE))

  p1 <- length(th1)
  d1_method <- if (p1 <= .step1_hessian_max) "hessian" else "outer"
  if (d1_method == "outer")
    message(sprintf(paste("Step-1 variance for the two-step standard errors",
                          "uses the outer-product estimator: the measurement",
                          "model has %d parameters (limit %d for the numerical",
                          "Hessian)."), p1, .step1_hessian_max))
  # The case scores are passed unevaluated: .step1_variance() reads them
  # only for the outer-product estimator, which a positive definite step-1
  # Hessian never reaches (one 2p-pass difference over every case, a second
  # of a 30,000-case corrected two-step).
  survey <- isTRUE(sm$has_survey_design) && length(sm$strata) == nrow(X) &&
    length(sm$cluster) == nrow(X)
  on  <- .twostep_design_on(model_state, w1, survey)
  S1  <- if (on) .step1_case_scores(model_state, X, th1, w1)
  d1  <- .step1_variance(model_state, X, th1,
                         if (on) S1 else .step1_case_scores(model_state, X, th1, w1),
                         w1, d1_method)
  des <- if (on) .twostep_design_terms(model_state, X, th1, w, w1, S1, info$S2,
                                       V2, Hp, d1, sm$strata, sm$cluster, survey)
  S11 <- if (is.null(des)) .step1_drop_unresolved(model_state, X, th1, w1, d1)
         else des$S11
  G   <- V2 %*% t(info$H12)
  V   <- (if (is.null(des)) V2 else des$D2) + G %*% S11 %*% t(G)
  V   <- (V + t(V)) / 2
  iq  <- p1 - (K - 1L) + q
  list(V = V,
       Vq = joint(V, S11[iq, iq, drop = FALSE], G %*% S11[, iq, drop = FALSE]),
       method = .twostep_method(d1, des))
}

# Write a two-step distal variance where the step-3 readers look for one
# (.attach_step3_distal_vcov(), R/corrections.R): a continuous outcome's
# `Sigma_mu`, `ses` and the (sizes, means, variances) matrix `V_pmv` that
# outcome_contrasts() takes its effect sizes from; a continuous outcome with
# covariates, its coefficients' `cov_theta`/`ses` as the ML step 3 writes
# them; a categorical outcome's Hessian(s) (.store_categorical_vcov()).
.store_twostep_distal <- function(sm, res, weights) {
  K <- sm$n_components
  V <- res$V
  if (inherits(sm, c("distal_continuous_pooled",
                     "distal_continuous_regression"))) {
    pooled <- inherits(sm, "distal_continuous_pooled")
    nb <- length(if (pooled) sm$parameters$beta_pooled else sm$parameters$betas)
    b  <- seq_len(nb)
    se_b <- sqrt(pmax(diag(V)[b], 0))
    if (pooled) {
      sm$parameters$cov_theta <- V[b, b, drop = FALSE]
      sm$parameters$ses       <- matrix(se_b, nrow = 1)
    } else {
      sm$parameters$ses[] <- se_b
    }
  } else if (inherits(sm, "distal_continuous")) {
    m <- seq_len(K)
    sm$parameters$Sigma_mu <- V[m, m, drop = FALSE]
    sm$parameters$ses      <- matrix(sqrt(pmax(diag(V)[m], 0)), ncol = 1)
    pk  <- pmax(weights, 1e-12)
    par <- c(log(pk[-K] / pk[K]), .qn_pack_sm(sm)$par)
    ia  <- seq_len(K - 1L)
    to_pmv <- function(th) {
      a <- c(th[ia], 0); p <- exp(a - max(a)); p <- p / sum(p)
      u <- .qn_unpack_sm(sm, th[-ia])$parameters
      c(p, u$means[, 1L], rep_len(u$covariances[, 1L], K))
    }
    h <- 1e-4 * pmax(1, abs(par))
    J <- vapply(seq_along(par), function(j) {
      a <- par; a[j] <- a[j] + h[j]
      b <- par; b[j] <- b[j] - h[j]
      (to_pmv(a) - to_pmv(b)) / (2 * h[j])
    }, numeric(3L * K))
    sm$parameters$V_pmv    <- J %*% res$Vq %*% t(J)
    sm$parameters$pk_step3 <- to_pmv(par)[seq_len(K)]
  } else {
    sm <- .store_categorical_vcov(sm, V)
  }
  sm$parameters$V_method <- res$method
  sm
}

# Variance of a two-step joint model: a class regression and a distal outcome
# in one nested structural model (a multiple-group fit's two-step with an
# outcome, R/add_structural.R), every block estimated together with the
# measurement model held at step 1. theta2 is the blocks' packed vectors in
# model order (.nested_block_pack()); the class regression supplies the class
# probabilities, so theta1 is the item parameters alone, as for a class
# regression by itself (.twostep_covariate_vcov()). Same three `se` choices.
# The result is written where each block's readers look
# (.nested_write_vcov(), R/step3_joint.R), the whole as `vcov_joint`.
#
# A logit the finish sent to its wall (a category a class never takes), or
# one the data carry no information about, is held where it stopped, with a
# zero row and column, as .reported_vcov_core() (R/gmm_se.R) holds it: its
# information is ~e^-25 n, and left in, the pseudo-inverse traded it against
# the interior coordinates, whose corrected errors then came out below
# step 2's own (0.011 against 0.019 on a 30,000-case set).
.twostep_nested_keep <- function(sm, th2, A) {
  logit <- unlist(lapply(sm$models, function(m)
    rep(inherits(m, c("covariate", "distal_pooled", "distal_regression")),
        length(.nested_block_pack(m)))), use.names = FALSE)
  if (length(logit) != length(th2)) return(rep(TRUE, length(th2)))
  !(logit & (abs(th2) > .qn_wall | abs(diag(A)) < .rv_flat_logit_info))
}

.twostep_nested_vcov <- function(model_state, X, Y, w, se = "corrected",
                                 w1 = w, table = NULL) {
  sm <- model_state$sm
  # Step 2's information and its cross block with step 1 are sums over the
  # cases of terms that depend on a case's pattern alone, so where step 2 ran
  # on the pattern table (`table`, .twostep_collapse(), R/stepwise.R) they are
  # read off it, each pattern weighted by its count. The sandwich's meat is a
  # sum of squared scores under the weight rule (.meat_weights()), which a
  # count does not reproduce, so `"robust"` keeps the rows; step 1's own
  # variance always does.
  # Under a design the corrected variance takes step 2's sandwich too, so it
  # keeps the rows as well.
  survey <- isTRUE(model_state$has_survey_design) &&
    length(model_state$strata) == nrow(X) &&
    length(model_state$cluster) == nrow(X)
  on <- identical(se, "corrected") && .twostep_design_on(model_state, w1, survey)
  Xi <- X; Yi <- Y; wi <- w
  if (!is.null(table) && se %in% c("hessian", "corrected") && !on) {
    Xi <- table$X; Yi <- table$Y; wi <- table$w
  }
  if (!all(vapply(sm$models, .nested_packable, logical(1)))) return(NULL)
  lens <- lengths(lapply(sm$models, .nested_block_pack))
  ends <- cumsum(lens)
  pk <- function(s) unlist(lapply(s$models, .nested_block_pack),
                           use.names = FALSE)
  un <- function(s, v) {
    for (j in seq_along(s$models))
      s$models[[j]] <- .nested_block_unpack(
        s$models[[j]], v[(ends[j] - lens[j] + 1L):ends[j]])
    s
  }
  info <- .twostep_information(model_state, Xi, Yi, wi, pk, un,
                               cross = !se %in% c("hessian", "robust"),
                               block = rep(seq_along(lens), lens),
                               closed = TRUE)
  Hp <- .nested_prior_hessian(sm, Yi, wi, lens)
  A2 <- -(info$H22 + Hp)
  keep <- .twostep_nested_keep(sm, pk(sm), A2)
  V2 <- matrix(0, nrow(A2), ncol(A2))
  V2[keep, keep] <- .pinv_scaled(A2[keep, keep, drop = FALSE])
  V2 <- (V2 + t(V2)) / 2
  out <- function(V, method) list(V = (V + t(V)) / 2, lens = lens,
                                  method = method)

  if (identical(se, "hessian"))
    return(out(V2, "Two-step observed information (step 2 only; joint model)"))

  if (identical(se, "robust")) {
    wtype <- model_state$weight_type %||% "sampling"
    S2 <- info$S2 * (.meat_weights(w, wtype) / pmax(w, 1e-300))
    D2 <- V2 %*% (.score_meat(S2, model_state$strata, model_state$cluster,
                              survey, n = .meat_n(w, wtype)) - Hp) %*% V2
    return(out(D2, sprintf("Two-step sandwich (%s; joint model)",
                           if (survey) "survey-linearized" else "robust")))
  }

  th1 <- .step1_pack(model_state)
  if (is.null(info$H12) || is.null(th1) || !length(th1)) {
    r <- out(V2, paste("Two-step observed information (step 2 only; joint",
                       "model); step-1 term unavailable for this measurement",
                       "model"))
    r$step1_unavailable <- TRUE
    return(r)
  }
  p1 <- length(th1)
  d1_method <- if (p1 <= .step1_hessian_max) "hessian" else "outer"
  if (d1_method == "outer")
    message(sprintf(paste("Step-1 variance for the two-step standard errors",
                          "uses the outer-product estimator: the measurement",
                          "model has %d parameters (limit %d for the numerical",
                          "Hessian)."), p1, .step1_hessian_max))
  # The case scores are passed unevaluated: .step1_variance() reads them
  # only for the outer-product estimator, which a positive definite step-1
  # Hessian never reaches (one 2p-pass difference over every case, a second
  # of a 30,000-case corrected two-step).
  S1  <- if (on) .step1_case_scores(model_state, X, th1, w1)
  d1  <- .step1_variance(model_state, X, th1,
                         if (on) S1 else .step1_case_scores(model_state, X, th1, w1),
                         w1, d1_method)
  des <- if (on) .twostep_design_terms(model_state, X, th1, w, w1, S1, info$S2,
                                       V2, Hp, d1, model_state$strata,
                                       model_state$cluster, survey)
  S1v <- if (is.null(des)) .step1_drop_unresolved(model_state, X, th1, w1, d1)
         else des$S11
  nm  <- nrow(info$H12)
  S11 <- S1v[seq_len(nm), seq_len(nm), drop = FALSE]
  G   <- V2 %*% t(info$H12)
  out((if (is.null(des)) V2 else des$D2) + G %*% S11 %*% t(G),
      .twostep_method(d1, des, "; joint model"))
}

# Compute and attach the two-step variance to the structural sub-model, the
# way .attach_step3_covariate_vcov() does for the third step: a class
# regression's on `V_robust`, a lone distal outcome's through
# .store_twostep_distal(). Any other structural model keeps the variance its
# M-step attached.
.attach_twostep_covariate_vcov <- function(model_state, X, Y, w, se = "corrected",
                                           w1 = w, table = NULL) {
  if (identical(se, "none")) return(model_state)
  if (inherits(model_state$sm, "nested")) {
    res <- tryCatch(
      .twostep_nested_vcov(model_state, X, Y, w, se = se, w1 = w1,
                           table = table),
      error = function(e) {
        warning(sprintf(
          "Two-step standard errors fell back to the M-step's: %s",
          conditionMessage(e)), call. = FALSE)
        NULL
      })
    if (is.null(res)) return(model_state)
    if (identical(se, "corrected") && isTRUE(res$step1_unavailable))
      .warn_step1_unavailable(model_state$mm,
                              reported = "step 2's observed information",
                              instead  = "hessian")
    return(.nested_write_vcov(model_state, model_state$sm, res$V, res$lens,
                              Y, w, res$method))
  }
  if (.twostep_distal_ok(model_state$sm, Y)) {
    res <- tryCatch(
      .twostep_distal_vcov(model_state, X, Y, w, se = se, w1 = w1),
      error = function(e) {
        warning(sprintf(
          "Two-step outcome standard errors fell back to the M-step's: %s",
          conditionMessage(e)), call. = FALSE)
        NULL
      })
    if (is.null(res)) return(model_state)
    if (identical(se, "corrected") && isTRUE(res$step1_unavailable))
      .warn_step1_unavailable(model_state$mm,
                              reported = "step 2's observed information",
                              instead  = "hessian")
    model_state$sm <- .store_twostep_distal(model_state$sm, res,
                                            model_state$weights)
    return(model_state)
  }
  if (!inherits(model_state$sm, "covariate")) return(model_state)

  res <- tryCatch(
    .twostep_covariate_vcov(model_state, X, Y, w, se = se, w1 = w1),
    error = function(e) {
      warning(sprintf(
        "Two-step covariate standard errors fell back to the Q-function Hessian: %s",
        conditionMessage(e)), call. = FALSE)
      NULL
    })
  if (is.null(res)) return(model_state)
  if (identical(se, "corrected") && isTRUE(res$step1_unavailable))
    .warn_step1_unavailable(model_state$mm,
                            reported = "step 2's observed information",
                            instead  = "hessian")

  model_state$sm$parameters$V_robust <- res$V
  model_state$sm$parameters$V_method <- res$method
  model_state
}

# The one-step class regression's variance: the coefficients are estimated
# jointly with the measurement model, so their covariance is the inverse of
# the whole model's observed information (log-likelihood plus prior), items,
# sizes and coefficients together, read off at the coefficients' rows
# (.reported_vcov(), R/gmm_se.R). The M-step's own Hessian is the complete-
# data curvature with the posteriors held fixed, which leaves out what the
# classes' uncertainty costs and understates the standard errors (0.60-0.97
# of the observed-information ones on simulated sets). `se = "robust"` takes
# the sandwich on the same information, and so does any fit with a survey
# design (design-based, whatever `se` says); anything else the observed
# information. Same K*D layout as the two-step's, anchored on row K before
# sort_model_classes(). Where it cannot be computed the M-step's Hessian
# stays, with its label.
.attach_onestep_covariate_vcov <- function(model_state, X, Y, se = "corrected") {
  sm <- model_state$sm
  K  <- model_state$n_components
  if (!inherits(sm, "covariate") || K < 2L) return(model_state)
  D  <- ncol(sm$parameters$beta)
  st <- model_state
  st$data <- X; st$Y <- Y; st$n_steps <- 1L
  coefs <- function(fit, s, logits)
    data.frame(estimate = .step1_pack_sm(s$sm))
  v <- tryCatch(suppressWarnings(
         .reported_vcov(st, coefs, "class regression", drop_walls = TRUE,
                        prior = TRUE)),
       error = function(e) NULL)
  # A survey design is always given the design-based sandwich: the observed
  # information treats the weighted, clustered sample as independent draws.
  robust <- identical(se, "robust") || .fit_has_design(model_state)
  V <- if (robust) v$robust else v$hessian
  if (is.null(V) || anyNA(V)) return(model_state)
  # Placed at the packed coordinates' own K*D positions: the leading block
  # without a target, the free coefficients against the reference class with
  # one (.covariate_layout(), R/covariate.R; a fixed slope has variance 0).
  keep <- .covariate_layout(sm, K, D)$keep
  if (nrow(V) != length(keep)) return(model_state)
  out <- matrix(0, K * D, K * D)
  out[keep, keep] <- (V + t(V)) / 2
  model_state$sm$parameters$V_robust <- out
  model_state$sm$parameters$V_method <- if (!robust)
    "Observed information (one step)"
  else if (isTRUE(model_state$has_survey_design))
    "Sandwich (one step, survey-linearized)" else "Sandwich (one step)"
  model_state
}

# The one-step distal outcome's variance, by the same route: the outcome's
# parameters are estimated jointly with the measurement model, so their
# covariance is read off the whole model's observed information (sandwich
# under `se = "robust"` or a survey design). The M-step's standard errors,
# which they kept before, treat each case's class as known and understate
# them: 0.15-0.81 of the observed-information ones for a continuous outcome
# on the factor mixture stress sets, 0.60-0.97 for a categorical outcome or
# one with covariates. Every outcome .twostep_distal_ok() covers: continuous
# or categorical, with or without covariates, pooled or class-specific
# slopes. Written by .store_twostep_distal(), so `Sigma_mu` / `ses` /
# `V_pmv`, the coefficients' `ses` / `cov_theta`, or a categorical outcome's
# Hessian(s) sit where the readers look. The growth models keep their own
# route (.onestep_growth_vcov(), R/outcome_contrasts.R).
.attach_onestep_distal_vcov <- function(model_state, X, Y, se = "corrected") {
  sm <- model_state$sm
  mm <- model_state$mm
  K  <- model_state$n_components
  if (is.null(sm) || !.twostep_distal_ok(sm, Y) || K < 2L) return(model_state)
  growth <- inherits(mm, c("lcga", "binary_growth")) ||
    (inherits(mm, "structured_normal") && is.null(mm$fmm) && !.is_lpa_cov(mm))
  if (growth) return(model_state)
  st <- model_state
  st$data <- X; st$Y <- Y; st$n_steps <- 1L
  reported <- function(fit, s, logits) {
    pk <- pmax(s$weights, 1e-12)
    data.frame(estimate = c(log(pk[-K] / pk[K]), .qn_pack_sm(s$sm)$par))
  }
  v <- tryCatch(suppressWarnings(
         .reported_vcov(st, reported, "distal outcome model", drop_walls = TRUE,
                        prior = TRUE)),
       error = function(e) NULL)
  robust <- identical(se, "robust") || .fit_has_design(model_state)
  Vq <- if (robust) v$robust else v$hessian
  if (is.null(Vq) || anyNA(Vq)) return(model_state)
  Vq <- (Vq + t(Vq)) / 2
  ism <- -seq_len(K - 1L)
  res <- list(V = Vq[ism, ism, drop = FALSE], Vq = Vq,
              method = if (!robust) "Observed information (one step)"
                       else if (isTRUE(model_state$has_survey_design))
                         "Sandwich (one step, survey-linearized)"
                       else "Sandwich (one step)")
  model_state$sm <- .store_twostep_distal(sm, res, model_state$weights)
  model_state
}

# The one-step variance of a class regression beside an outcome (a nested
# structural model, fit_mixture(predictors =, outcome =, n_steps = 1)): every
# block is estimated jointly with the measurement model, so the covariance
# of the blocks' parameters is read off the whole model's observed
# information (sandwich under `se = "robust"` or a survey design), as for
# either block alone. Reported in .nested_block_pack()'s layout (the class
# regression against its anchor class, variances on their own scale) and
# written by .nested_write_vcov() (R/step3_joint.R), so the class regression's
# `V_robust`, the outcome's fields and `vcov_joint` sit where the joint
# step 3's readers look. Run after sort_model_classes(), so the anchor and
# class order are the reported ones. Where it cannot be computed each block
# keeps its M-step's standard errors.
.attach_onestep_nested_vcov <- function(model_state, X, Y, se = "corrected") {
  sm <- model_state$sm
  K  <- model_state$n_components
  if (!inherits(sm, "nested") || K < 2L ||
      !all(vapply(sm$models, .nested_packable, logical(1))))
    return(model_state)
  st <- model_state
  st$data <- X; st$Y <- Y; st$n_steps <- 1L
  pk <- function(s) unlist(lapply(s$models, .nested_block_pack),
                           use.names = FALSE)
  reported <- function(fit, s, logits) data.frame(estimate = pk(s$sm))
  v <- tryCatch(suppressWarnings(
         .reported_vcov(st, reported, "joint structural model",
                        drop_walls = TRUE, prior = TRUE)),
       error = function(e) NULL)
  robust <- identical(se, "robust") || .fit_has_design(model_state)
  V <- if (robust) v$robust else v$hessian
  if (is.null(V) || anyNA(V)) return(model_state)
  lens <- lengths(lapply(sm$models, .nested_block_pack))
  # With missing predictors integrated out (R/fiml_predictors.R) the
  # objective is the FIML one (.reported_vcov() reads it), and the effect
  # sizes' class sizes average each case's expanded rows over its missing
  # values, as the joint step 3 does.
  fiml <- .fiml_onestep_fit(st)
  rows <- if (fiml) {
    pf <- .fiml_onestep_problem(st)
    pf$rows(pf$par)
  }
  tag <- if (fiml) "; FIML over missing predictors" else ""
  method <- paste0(if (!robust) "Observed information (one step"
                   else if (isTRUE(model_state$has_survey_design))
                     "Sandwich (one step, survey-linearized"
                   else "Sandwich (one step", tag, ")")
  out <- .nested_write_vcov(model_state, sm, (V + t(V)) / 2, lens, Y,
                            model_state$sample_weights, method, rows = rows)
  # Each outcome block says so too, where summary() reads an outcome's label.
  for (nm in names(out$sm$models))
    out$sm$models[[nm]]$parameters$V_method <- method
  out
}

# ==============================================================================
# The same variance for a latent transition model
# ==============================================================================
#
# fit_lta(n_steps = 2) (R/lta.R) freezes the measurement block at its step-one
# estimate and maximises the initial-status and transition regressions on the
# full likelihood, so it is the estimator above in a different model and it
# takes the same variance. What changes is the packing: an lta_model is not
# covered by .step1_pack(), and does not need to be -- .lta_par_layout() /
# .lta_par_pack() / .lta_ll_case() (R/lta_core.R) already describe the whole
# free parameter vector and give a case-level log-likelihood on it, and every
# block of that layout carries a `kind`, so the (theta1, theta2) partition is
# .lta_par_split()'s filter on that tag rather than a second packing.
#
# One difference from the cross-sectional case is worth stating. There the
# joint log-likelihood factors into a measurement piece and a structural piece
# that can be perturbed separately and recombined, which is why
# .twostep_information() re-evaluates only one of them at a time. The forward-
# backward recursion does not factor that way: a latent transition model's
# case-level log-likelihood mixes the two blocks at every occasion, so each
# perturbed value costs a full pass. The blocks are therefore differenced
# directly, and only the two that equation 5 uses: I22 (p2 x p2) and I12
# (p1 x p2). I11 is never formed. On a real model p1 is several times p2 and
# that corner is most of the cost of a full Hessian, which the robust branch of
# .lta_standard_errors() pays because a sandwich needs it and this does not.

# I22 and I12 of the joint log-likelihood at the fitted point, by the same
# four-point central difference .step1_fd_hessian() uses, on its relative
# step `.fd_hessian_step` (R/step3_variance.R, which says why it is 2e-4). The
# prior's curvature, which every latent transition variance adds, is
# differenced on the same step: the sandwich magnifies any noise in it.
# Returned as second derivatives of the log-likelihood; negate for
# information. `ll` is the objective on the whole vector; the default is the
# joint log-likelihood of `state`, and the three-step passes its own, in which
# the step-1 coordinates reach step 3 through the classification error.
.lta_twostep_information <- function(state, X, w, layout, par, idx1, idx2,
                                     ll = function(v)
                                       sum(w * .lta_ll_case(state, X, v, layout))) {
  h  <- .fd_hessian_step * pmax(1, abs(par))
  bump <- function(i, s) { v <- par; v[i] <- v[i] + s * h[i]; v }
  two  <- function(i, si, j, sj) {
    v <- par; v[i] <- v[i] + si * h[i]; v[j] <- v[j] + sj * h[j]; ll(v)
  }
  cross <- function(i, j)
    (two(i, 1, j, 1) - two(i, 1, j, -1) - two(i, -1, j, 1) + two(i, -1, j, -1)) /
      (4 * h[i] * h[j])

  p2  <- length(idx2)
  H22 <- matrix(0, p2, p2)
  for (a in seq_len(p2)) for (b in a:p2) {
    if (a == b) {
      # The diagonal is the same four-point formula with i = j, which collapses
      # to the ordinary second difference; writing it out avoids evaluating the
      # unperturbed point twice as a mixed term.
      H22[a, a] <- (ll(bump(idx2[a], 2)) - 2 * ll(par) + ll(bump(idx2[a], -2))) /
        (4 * h[idx2[a]]^2)
    } else {
      H22[a, b] <- H22[b, a] <- cross(idx2[a], idx2[b])
    }
  }

  p1  <- length(idx1)
  H12 <- matrix(0, p1, p2)
  for (a in seq_len(p1)) for (b in seq_len(p2))
    H12[a, b] <- cross(idx1[a], idx2[b])

  list(H22 = H22, H12 = H12)
}

# The prior's Hessian at `par`, by central differences of its closed-form
# gradient `grad` (.lta_penalty()'s, which runs no forward-backward pass): 2p
# evaluations where differencing the prior `lp` itself costs 2p(p + 1), 21 s
# of the ENPOL joint model's 95 at p = 147. The gradient is used only where it
# agrees with `lp`'s own differences at `par`; elsewhere, or where it cannot
# be written down (NULL), `lp` is differenced as before.
.lta_prior_hessian <- function(lp, grad, par) {
  g0 <- tryCatch(grad(par), error = function(e) NULL)
  ok <- length(g0) == length(par) && all(is.finite(g0))
  if (ok) {
    fd <- .qn_fd_grad2(lp, par)$g
    ok <- max(abs(g0 - fd)) <= 1e-5 * (1 + max(abs(fd)))
  }
  if (!ok) return(.step1_fd_hessian(lp, par, .fd_hessian_step))
  H <- vapply(seq_along(par), function(j) {
    h <- 1e-5 * max(1, abs(par[j]))
    e <- numeric(length(par)); e[j] <- h
    (grad(par + e) - grad(par - e)) / (2 * h)
  }, numeric(length(par)))
  (H + t(H)) / 2
}

# Columns `cols` of the log-likelihood's Hessian on a packed vector `par`, by
# central differences of its analytic gradient (the case scores summed under
# the case weights): 2 x length(cols) score passes, where differencing the
# log-likelihood itself costs four passes per entry. This is
# .lta_penalised_hessian()'s construction (R/lta.R), on its step, restricted
# to the columns a caller needs. `par` is the free vector; the packed vector
# of `layout` is `par[src]`, so `src` also folds the score columns back onto
# `par` where several of them share one free coordinate (the shared
# prevalence vector of .qn_lta_reduction()), as the finish folds them.
#
# The passes run on one row per distinct (responses, covariates) pattern
# (.qn_lta_pattern_rows()), unpacking straight onto it, kept only where that
# table reproduces the full sample's log-likelihood at `par`; the scores are
# sums over cases that merely repeat, so the derivatives are the full
# sample's to the rounding of the sums. On the ENPOL joint models that is
# 15,347 rows in 60,784. The columns are independent, so they are cut into
# one batch per worker on `n_cores`; each batch carries the pattern table
# only, and the answer is the same at every `n_cores`.
#
# `occasion`, for the whole Hessian only (`cols` every coordinate), names the
# one occasion each coordinate's data comes from, 0 for a coordinate that
# reaches more than one. Coordinates of different occasions of a fit whose
# occasions are independent have no cross curvature, so one pass perturbs one
# coordinate of each occasion at once and each occasion's rows of the
# difference are that coordinate's column; a 0 coordinate gets a pass of its
# own, and its rows in the others' columns are read off its column by
# symmetry. The ENPOL joint models' step 1 is 83 + 64 coordinates: 83 passes
# in place of 147 (.lta_shared_occasions()).
#
# NULL where the scores do not describe every coordinate (the caller then
# differences the log-likelihood), and where a frozen fit's emission tables
# are cached on the state, since a perturbed measurement parameter would not
# move them.
.lta_score_hessian_cols <- function(state, X, layout, par, cols,
                                    src = seq_along(par), shared_ok = FALSE,
                                    n_cores = 1L, occasion = NULL) {
  if (!is.null(state$logB_fixed)) return(NULL)
  base <- state; w <- state$weights_vec
  pr <- .qn_lta_pattern_rows(state, X)
  if (!is.null(pr)) {
    rows_st <- pr$shrink(state)
    full <- sum(w * .lta_ll_case_state(
      .lta_par_unpack(par[src], state, layout, average = FALSE), X))
    rows <- sum(pr$w * .lta_ll_case_state(
      .lta_par_unpack(par[src], rows_st, layout, average = FALSE), pr$X))
    if (isTRUE(abs(full - rows) <= 1e-8 * (1 + abs(full)))) {
      base <- rows_st; X <- pr$X; w <- pr$w
    }
  }
  # What each batch is sent. A fitted state carries its call, with the data
  # inline when it came through do.call(), and the data again; neither is read
  # by the scores, and on the ENPOL joint models they were 126 of the 129 MB
  # a batch would otherwise carry to every worker.
  base$call <- NULL; base$data <- NULL
  if (is.null(.lta_score_grad(par, base, X, w, layout, src, shared_ok)))
    return(NULL)
  if (!identical(as.integer(cols), seq_along(par)) ||
      length(occasion) != length(par)) occasion <- NULL
  probes <- if (is.null(occasion)) as.list(cols) else {
    by <- split(cols[occasion > 0L], occasion[occasion > 0L])
    c(as.list(cols[occasion == 0L]),
      lapply(seq_len(max(0L, lengths(by))), function(i)
        unlist(lapply(by, function(v) if (i <= length(v)) v[i]),
               use.names = FALSE)))
  }
  # The pool is sized by `n_cores`, as the fit's own search sized it, so the
  # cached workers are reused; only the number of batches follows the passes.
  n_b    <- max(1L, min(suppressWarnings(as.integer(n_cores)), length(probes)),
                na.rm = TRUE)
  batch  <- rep(seq_len(n_b), length.out = length(probes))
  pieces <- split(probes, batch)
  out <- .par_lapply(pieces, .lta_score_hessian_piece, n_cores = n_cores,
                     base = base, Y = X, w = w, layout = layout, par = par,
                     src = src, shared_ok = shared_ok)
  if (any(vapply(out, is.null, logical(1)))) return(NULL)
  D <- do.call(cbind, out)[, order(order(batch)), drop = FALSE]

  h <- 1e-5 * pmax(1, abs(par))
  M <- matrix(0, length(par), length(cols))
  for (s in seq_along(probes)) for (j in probes[[s]]) {
    rows <- if (is.null(occasion) || occasion[j] == 0L) seq_along(par) else
      which(occasion == occasion[j])
    M[rows, match(j, cols)] <- D[rows, s] / h[j]
  }
  z <- which(occasion == 0L)
  if (length(z)) {
    k <- which(occasion > 0L)
    M[z, k] <- t(M[k, z, drop = FALSE])
  }
  M
}

# The summed scores at `par` (packed as `par[src]`, folded back by `src`), or
# NULL where the score blocks do not describe every coordinate.
.lta_score_grad <- function(par, base, X, w, layout, src, shared_ok) {
  st <- .lta_par_unpack(par[src], base, layout, average = FALSE)
  sc <- .lta_score_matrix(st, X, shared_ok = shared_ok, weights = w)
  if (is.null(sc) || ncol(sc$S) != length(src)) return(NULL)
  as.vector(rowsum(sc$S[1L, ], src))
}

# One worker's batch of .lta_score_hessian_cols(): for each probe (a set of
# coordinates perturbed together, each on .lta_penalised_hessian()'s
# relative step), half the central difference of the summed scores. The data
# is `Y`, not `X`, which .par_lapply() would take for the list it maps over.
.lta_score_hessian_piece <- function(probes, base, Y, w, layout, par, src,
                                     shared_ok) {
  D <- matrix(0, length(par), length(probes))
  for (i in seq_along(probes)) {
    j <- probes[[i]]
    e <- numeric(length(par)); e[j] <- 1e-5 * pmax(1, abs(par[j]))
    gp <- .lta_score_grad(par + e, base, Y, w, layout, src, shared_ok)
    gm <- .lta_score_grad(par - e, base, Y, w, layout, src, shared_ok)
    if (is.null(gp) || is.null(gm)) return(NULL)
    D[, i] <- (gp - gm) / 2
  }
  D
}

# The occasion each coordinate of a transition-free fit's reduced vector
# reads its data from, for .lta_score_hessian_cols()'s paired passes: the
# initial-status blocks the first, the transition blocks the second, an item
# block the one occasion the item is observed at (the joint model's items are
# each one variable's, the other occasion padded with NA), and 0 for anything
# else. NULL unless the occasions are independent: two of them, one class,
# no random intercept. Item slopes on ordinal items run on the random
# intercept's code with one node at zero and every loading fixed at zero
# (R/lta_dif.R), which links nothing, so that one counts as none.
.lta_shared_occasions <- function(red, X) {
  st <- red$state
  ri <- st$ri
  linked <- !is.null(ri) && (NROW(ri$Dnode) != 1L || any(ri$Dnode != 0) ||
                               any(ri$L != 0) || isTRUE(ri$loading_free))
  if (!identical(as.integer(st$n_times), 2L) || (st$n_classes %||% 1L) != 1L ||
      linked) return(NULL)
  J  <- st$n_items
  at <- lapply(seq_len(J), function(j)
    which(vapply(1:2, function(t) any(!is.na(X[, .time_block_cols(t, J)[j]])),
                 logical(1))))
  g <- unlist(lapply(red$layout, function(b) {
    o <- if (b$kind %in% c("delta", "delta_beta")) 1L
    else if (b$kind %in% c("tau", "tau_beta")) 2L
    else if (!is.null(b$j) && length(b$j) == 1L && length(at[[b$j]]) == 1L)
      at[[b$j]]
    else 0L
    rep(o, b$len)
  }))
  if (length(g) != length(red$src)) return(NULL)
  # A reduced coordinate that several packed columns share keeps an occasion
  # only if they all agree.
  vapply(split(g, red$src), function(v) if (all(v == v[1])) v[1] else 0L,
         integer(1))
}

# The curvature of a transition-free fit's objective on the vector it actually
# has. That model ties every origin row of an occasion to one prevalence
# vector, which the ordinary packing does not describe, so it is read through
# .qn_lta_reduction(): the log-likelihood and the prior are differenced on the
# reduced vector `red$r0`, and `V` is the inverse of that penalised curvature.
# Taken over the response patterns unless the fit reads a covariate (class
# regressions or item slopes), which makes every case its own pattern. `Hp` is
# the prior's share, kept for a sandwich's meat. Used for the step-1 variance
# of the joint model's two-step and for the standard errors of the joint
# model with no association.
#
# The curvature depends on step 1 alone, and the step-2 models fitted on one
# step 1 (the ENPOL joint models m0 ... m2x share theirs) would each pay for
# it again: 166 of m0's 194 score passes. The last one is kept and handed back
# when the same reduced model, data, weights and smoothing come in again,
# compared whole by identical(). Left out of the comparison are only what the
# curvature never reads -- the call, the reported fit summaries (`metrics`,
# `n_params`, `n_iter`) and the joint model's labels, which a step 1 handed
# over to a later fit recounts or carries and a fresh one does not --
# and the data and per-case results the reduced model's parameters and `X`
# already determine. A field missed here costs a recomputation, never a wrong
# answer. Data above 1e7 cells is not kept, as .one_hot_memo() does not keep
# it.
.lta_curvature_cache <- new.env(parent = emptyenv())

.lta_shared_curvature <- function(state, X, alpha, red = .qn_lta_reduction(state),
                                  n_cores = 1L) {
  if (is.null(red)) return(NULL)
  s0  <- unclass(red$state)
  skip <- c("call", "metrics", "n_params", "n_iter", "n_x", "n_y",
            "n_items_x", "n_items_y", "joint_stacked", "joint_key",
            "data", "gamma", "ll_case")
  key <- list(state = s0[sort(setdiff(names(s0), skip))],
              layout = red$layout, r0 = red$r0, src = red$src, X = X,
              w = state$weights_vec, alpha = alpha)
  hit <- .lta_curvature_cache$last
  if (!is.null(hit) && identical(hit$key, key)) {
    out <- hit$out; out$red <- red
    return(out)
  }
  out <- .lta_shared_curvature_fit(state, X, alpha, red, n_cores)
  if (length(X) <= 1e7) .lta_curvature_cache$last <- list(key = key, out = out)
  out
}

.lta_shared_curvature_fit <- function(state, X, alpha, red, n_cores) {
  layout <- red$layout
  s1 <- red$state
  per_case <- !is.null(s1$Z_delta) || !is.null(s1$Z_tau) || !is.null(s1$dif)
  if (per_case) {
    Xc <- X; wc <- state$weights_vec
  } else {
    pat <- .pattern_index(X)
    Xc <- X[pat$rep_row, , drop = FALSE]
    wc <- as.vector(rowsum(state$weights_vec, pat$idx))
  }
  s1$weights_vec <- wc
  ll <- function(r) sum(wc * .lta_ll_case(s1, Xc, r[red$src], layout))
  lp <- function(r)
    .lta_log_prior(.lta_par_unpack(r[red$src], s1, layout, average = FALSE),
                   Xc, alpha)
  lg <- function(r)
    as.vector(rowsum(.lta_penalty(.lta_par_unpack(r[red$src], s1, layout,
                                                  average = FALSE),
                                  Xc, layout, alpha)$gradient, red$src))
  Hp <- if (.lta_prior_is_zero(s1, alpha) || is.na(lp(red$r0))) 0 else
    .lta_prior_hessian(lp, lg, red$r0)
  # The log-likelihood's curvature from the differenced scores, folded onto
  # the reduced vector: 2 x length(r0) score passes in place of the
  # log-likelihood differenced over every pair. The likelihood route stays
  # for a fit the scores do not cover.
  Hd <- tryCatch(.lta_score_hessian_cols(red$state, X, layout, red$r0,
                                         seq_along(red$r0), red$src,
                                         shared_ok = TRUE, n_cores = n_cores,
                                         occasion = .lta_shared_occasions(red, X)),
                 error = function(e) NULL)
  Hd <- if (!is.null(Hd) && all(is.finite(Hd))) (Hd + t(Hd)) / 2 else
    .step1_fd_hessian(ll, red$r0)
  Ht <- Hd + Hp
  V <- .psd_pinv(-Ht)
  list(V = (V + t(V)) / 2, Hp = Hp, Ht = Ht, red = red)
}

# Under a survey design, or with sampling weights other than one, a
# transition-free fit is measured by its own sandwich on the reduced vector,
# as every other step of a stepwise estimator is (.step1_design_vcov(),
# R/step3_variance.R; .lta_twostep_design() below): V (B - Hp) V, with V and
# Hp the penalised curvature's inverse and the prior's share
# (.lta_shared_curvature()), and B the meat of the case scores folded onto the
# reduced vector -- the linearization meat over PSUs within strata under a
# design, the weighted outer product with sampling weights alone. NULL
# otherwise, and when the scores do not line up with the reduction. `cv` is
# a curvature already in hand. The fit's own weights and design are read, so
# a step 1 is measured on every case it was fitted to.
.lta_shared_design_on <- function(state) {
  isTRUE(state$has_survey_design) ||
    (identical(state$weight_type %||% "sampling", "sampling") &&
       any(state$weights_vec != 1))
}

.lta_shared_design_vcov <- function(state, X, alpha, cv = NULL, n_cores = 1L) {
  if (!.lta_shared_design_on(state)) return(NULL)
  if (is.null(cv))
    cv <- tryCatch(.lta_shared_curvature(state, X, alpha, n_cores = n_cores),
                   error = function(e) NULL)
  if (is.null(cv) || !all(is.finite(cv$V))) return(NULL)
  red <- cv$red
  w   <- state$weights_vec
  sc  <- tryCatch(.lta_score_matrix(red$state, X, shared_ok = TRUE),
                  error = function(e) NULL)
  if (is.null(sc) || ncol(sc$S) != length(red$src) || nrow(sc$S) != length(w))
    return(NULL)
  survey <- isTRUE(state$has_survey_design)
  wt <- state$weight_type %||% "sampling"
  Sr <- t(rowsum(t(sc$S), red$src))
  B  <- .score_meat(sweep(Sr, 1, .meat_weights(w, wt), "*"), state$strata,
                    state$cluster, survey, n = .meat_n(w, wt))
  V  <- cv$V %*% (B - cv$Hp) %*% cv$V
  V  <- (V + t(V)) / 2
  if (!all(is.finite(V))) return(NULL)
  list(V = V, survey = survey, cv = cv, Sr = Sr, sc = sc)
}

# Standard errors of a transition-free fit with no transition regression: the
# joint model with no association (fit_joint_classes(association = "none")).
# The variance on the reduced vector is expanded back onto the ordinary
# packing, `V[src, src]`, so every origin row of the shared prevalence vector
# carries the same variance and every block the score matrix names reads the
# columns it always reads. `robust` is the sandwich on the case scores folded
# onto the reduced vector, the prior's curvature taken out of the meat as in
# .lta_standard_errors(). With a transition regression the origin-free design
# packs as it is and .lta_standard_errors() serves the fit directly.
.lta_shared_standard_errors <- function(state, X, robust = FALSE, alpha = 0,
                                        n_cores = 1L) {
  cv <- tryCatch(.lta_shared_curvature(state, X, alpha, n_cores = n_cores),
                 error = function(e) NULL)
  if (is.null(cv) || !all(is.finite(cv$V))) return(NULL)
  red <- cv$red
  sc  <- .lta_score_matrix(red$state, X, shared_ok = TRUE)
  if (is.null(sc) || ncol(sc$S) != length(red$src)) return(NULL)
  Vr <- cv$V
  # A survey design gets the linearization sandwich whether or not `robust`
  # was asked for, as the packable fit does (.lta_standard_errors()); sampling
  # weights alone get the same sandwich with every case its own unit,
  # reported as the robust one.
  design_based <- FALSE
  sampw <- FALSE
  if (.lta_shared_design_on(state)) {
    dv <- .lta_shared_design_vcov(state, X, alpha, cv)
    if (!is.null(dv)) {
      Vr <- dv$V
      design_based <- isTRUE(dv$survey)
      sampw <- !design_based
    }
  }
  if (!design_based && !sampw && isTRUE(robust)) {
    w  <- state$weights_vec
    Sr <- t(rowsum(t(sc$S), red$src))
    n  <- state$n_eff %||% length(w)
    B  <- (n / max(n - 1, 1)) * (t(Sr) %*% sweep(Sr, 1, w, "*"))
    Vr <- Vr %*% (B - cv$Hp) %*% Vr
    Vr <- (Vr + t(Vr)) / 2
  }
  V <- Vr[red$src, red$src, drop = FALSE]
  list(vcov = V, blocks = sc$blocks, prob_se = .lta_prob_se(sc$blocks, V),
       loading_se = NULL, conditional = sc$conditional,
       design_based = design_based,
       robust = !design_based && (isTRUE(robust) || sampw), twostep = FALSE,
       twostep_V2 = NULL,
       method = if (design_based)
         "Survey-linearized sandwich around the observed information"
       else if (isTRUE(robust) || sampw)
         "Robust sandwich around the observed information"
       else "Observed information")
}

# The two-step form of .lta_shared_standard_errors(): a transition-free fit
# with no transition regression (fit_joint_classes(association = "none",
# n_steps = 2), with or without a class regression on `ca`). The curvature of
# the objective on the reduced vector is split into the measurement block,
# which step 2 left at step 1's values, and the structural block step 2
# estimated; the structural block gets the pseudo-ML variance of Bakk and
# Kuha (2018, eq. 5), V2 + V2 H21 S11 H12 V2, with S11 step 1's own variance
# of the measurement parameters, read the way .lta_twostep_vcov() reads a
# transition-free step 1. The measurement block reports S11 and the two
# blocks' covariance is zero, as in .lta_standard_errors(). Everything is
# expanded back onto the ordinary packing through `red$src`. NULL when the
# step-1 fit does not line up with step 2's measurement block.
.lta_shared_twostep_standard_errors <- function(state, X, step1, alpha = 0,
                                                n_cores = 1L) {
  if (is.null(step1) || !inherits(step1, "lta_model")) return(NULL)
  cv <- tryCatch(.lta_shared_curvature(state, X, alpha, n_cores = n_cores),
                 error = function(e) NULL)
  if (is.null(cv) || is.null(cv$Ht) || !all(is.finite(cv$Ht))) return(NULL)
  red <- cv$red
  sc  <- .lta_score_matrix(red$state, X, shared_ok = TRUE)
  if (is.null(sc) || ncol(sc$S) != length(red$src)) return(NULL)
  split <- .lta_par_split(red$layout)
  r1 <- red$src[split$measurement]
  r2 <- sort(unique(red$src[split$structural]))
  if (!length(r1) || !length(r2) || anyDuplicated(r1) || length(intersect(r1, r2)))
    return(NULL)

  # Step 1's variance of the measurement parameters, on its own reduction if
  # it is transition-free too, else on its ordinary packing; the alignment
  # check is .lta_twostep_vcov()'s freeze invariant.
  if (isTRUE(step1$tau_independent)) {
    red1 <- .qn_lta_reduction(step1)
    if (is.null(red1)) return(NULL)
    j1 <- red1$src[.lta_par_split(red1$layout)$measurement]
    if (length(j1) != length(r1) || max(abs(red$r0[r1] - red1$r0[j1])) > 1e-6)
      return(NULL)
    S1r <- .lta_shared_curvature(step1, as.matrix(step1$data), alpha, red1,
                                 n_cores)$V
    S11 <- S1r[j1, j1, drop = FALSE]
  } else {
    if (!.lta_par_packable(step1)) return(NULL)
    layout1 <- .lta_par_layout(step1)
    par1    <- .lta_par_pack(step1, layout1)
    j1      <- .lta_par_split(layout1)$measurement
    if (length(j1) != length(r1) || max(abs(red$r0[r1] - par1[j1])) > 1e-6)
      return(NULL)
    se1 <- step1$se
    if (is.null(se1) || is.null(se1$vcov))
      se1 <- tryCatch(.lta_standard_errors(step1, X, alpha = alpha),
                      error = function(e) NULL)
    if (is.null(se1) || is.null(se1$vcov) || nrow(se1$vcov) != length(par1))
      return(NULL)
    S11 <- se1$vcov[j1, j1, drop = FALSE]
  }

  Ht  <- (cv$Ht + t(cv$Ht)) / 2
  V2  <- .psd_pinv(-Ht[r2, r2, drop = FALSE])
  V2  <- (V2 + t(V2)) / 2
  H12 <- Ht[r1, r2, drop = FALSE]
  D2  <- V2
  # Under a survey design or sampling weights other than one, each step is
  # measured by its own sandwich, as in .lta_twostep_design(): step 2's over
  # its structural scores folded onto the reduced vector, step 1's from
  # .lta_shared_design_vcov() (transition-free) or its fit's own matrix
  # (packable, already the design sandwich under a design).
  design <- .lta_shared_design_on(state)
  survey <- isTRUE(state$has_survey_design)
  own1   <- FALSE
  if (design) {
    w  <- state$weights_vec
    wt <- state$weight_type %||% "sampling"
    Sr <- t(rowsum(t(sc$S), red$src))
    B2 <- .score_meat(sweep(Sr[, r2, drop = FALSE], 1, .meat_weights(w, wt), "*"),
                      state$strata, state$cluster, survey, n = .meat_n(w, wt))
    Hp22 <- if (is.matrix(cv$Hp)) cv$Hp[r2, r2, drop = FALSE] else 0
    D2 <- V2 %*% (B2 - Hp22) %*% V2
    D2 <- (D2 + t(D2)) / 2
    if (isTRUE(step1$tau_independent)) {
      dv <- .lta_shared_design_vcov(step1, as.matrix(step1$data), alpha,
                                    n_cores = n_cores)
      if (!is.null(dv)) {
        S11  <- dv$V[j1, j1, drop = FALSE]
        own1 <- TRUE
      }
    } else own1 <- survey && isTRUE(se1$design_based)
  }
  V   <- D2 + V2 %*% t(H12) %*% S11 %*% H12 %*% V2
  V   <- (V + t(V)) / 2
  if (!all(is.finite(V))) return(NULL)

  nr <- length(red$r0)
  Vr <- matrix(0, nr, nr)
  Vr[r2, r2] <- V
  Vr[r1, r1] <- S11
  V2r <- matrix(0, nr, nr)
  V2r[r2, r2] <- V2
  Vf <- Vr[red$src, red$src, drop = FALSE]
  i2 <- split$structural
  lab <- if (survey) "survey-linearized" else "robust"
  list(vcov = Vf, blocks = sc$blocks, prob_se = .lta_prob_se(sc$blocks, Vf),
       loading_se = NULL, conditional = sc$conditional,
       design_based = design && survey, robust = design && !survey,
       twostep = TRUE,
       twostep_V2 = V2r[red$src[i2], red$src[i2], drop = FALSE],
       method = if (design)
         sprintf("Two-step pseudo-ML (Bakk and Kuha, 2018; %s step 2, %s step 1)",
                 lab, if (own1) lab else "observed-information")
       else "Two-step pseudo-ML (Bakk and Kuha, 2018)")
}

# Pseudo-maximum-likelihood variance of a two-step latent transition fit.
#
# @param state The step-two fit: measurement block at its step-one values,
#   structural block at the joint maximum.
# @param X Indicator matrix both steps were fitted to.
# @param step1 The step-one fit, as carried on the object as `$step1`.
# @param alpha The `smoothing` both steps were fitted with.
#
# @return NULL when the model is outside the packing, or a list of `V` (the
#   structural block's covariance matrix), `V2` (its step-two-only part), `S11`
#   (the step-one variance actually used), the two index vectors and a `method`
#   label. Returning NULL rather than signalling is deliberate: a model the
#   packing cannot describe keeps the estimator it already had, the way
#   .lta_standard_errors()'s robust branch declines.
.lta_twostep_vcov <- function(state, X, step1, alpha = 0, n_cores = 1L) {
  if (is.null(step1) || !inherits(step1, "lta_model")) return(NULL)
  # A transition-free step 1 (the joint model's, fit_joint_classes()) ties
  # every origin row to one prevalence vector, which the ordinary packing does
  # not describe; it is read through the reduction .lta_threestep_vcov() uses.
  indep <- isTRUE(step1$tau_independent)
  if (!.lta_par_packable(state) || (!indep && !.lta_par_packable(step1)))
    return(NULL)

  layout <- .lta_par_layout(state)
  par    <- .lta_par_pack(state, layout)
  split  <- .lta_par_split(layout)
  idx1   <- split$measurement
  idx2   <- split$structural
  if (!length(idx1) || !length(idx2)) return(NULL)

  red <- if (indep) .qn_lta_reduction(step1)
  if (indep && is.null(red)) return(NULL)
  layout1 <- if (indep) red$layout else .lta_par_layout(step1)
  par1    <- if (indep) red$r0[red$src] else .lta_par_pack(step1, layout1)
  idx1_s1 <- .lta_par_split(layout1)$measurement

  # The freeze invariant, used here as an alignment proof. Both vectors come
  # from the same layout code on the same model shape, so their measurement
  # halves are the same blocks in the same order; if step two really did leave
  # the measurement block alone, the two halves are also numerically identical.
  # Anything else -- a status relabelling between the two fits, a layout that
  # does not correspond -- shows up here, and the honest response is to decline
  # rather than to propagate a variance read off the wrong coordinates.
  if (length(idx1_s1) != length(idx1)) return(NULL)
  if (max(abs(par[idx1] - par1[idx1_s1])) > 1e-6) return(NULL)

  # Sigma_11, the sampling variance of the step-one estimate, restricted to the
  # measurement parameters: the corresponding block of the INVERSE step-one
  # information, not the inverse of the block. The step-one fit carries it
  # already when it was asked for standard errors; otherwise it is computed
  # here, once.
  # The transition-free step 1 reports no standard errors, so its variance is
  # the inverse penalised curvature on the reduced vector, with the measurement
  # coordinates read back one-to-one. It is taken over the response patterns
  # unless step 1 reads a covariate (item slopes, and the class regressions
  # that come with them), which makes every case its own pattern.
  if (indep) {
    S1r <- .lta_shared_curvature(step1, as.matrix(step1$data), alpha, red,
                                 n_cores)$V
    j   <- red$src[idx1_s1]
    S11 <- S1r[j, j, drop = FALSE]
  } else {
    se1 <- step1$se
    if (is.null(se1) || is.null(se1$vcov))
      se1 <- tryCatch(.lta_standard_errors(step1, X, alpha = alpha),
                      error = function(e) NULL)
    if (is.null(se1) || is.null(se1$vcov)) return(NULL)
    if (nrow(se1$vcov) != length(par1)) return(NULL)
    S11 <- se1$vcov[idx1_s1, idx1_s1, drop = FALSE]
  }

  # The columns along the structural coordinates of the Hessian, from the
  # differenced scores: 2 x p2 score passes, against 4 x p1 x p2 passes of
  # the log-likelihood for H12 alone, which ran past 80 minutes on the ENPOL
  # joint models (n 60,784, p1 133). The likelihood route stays for a model
  # the scores do not cover.
  M <- tryCatch(.lta_score_hessian_cols(state, X, layout, par, idx2,
                                        n_cores = n_cores),
                error = function(e) NULL)
  info <- if (!is.null(M) && all(is.finite(M))) {
    H22 <- M[idx2, , drop = FALSE]
    list(H22 = (H22 + t(H22)) / 2, H12 = M[idx1, , drop = FALSE])
  } else .lta_twostep_information(state, X, state$weights_vec, layout, par,
                                  idx1, idx2)
  # Step 2 maximises the log-likelihood plus the structural prior, so its
  # information is that objective's: the prior's curvature joins H22. The
  # prior reads the structural vector and the fixed items only, so the cross
  # derivative H12 is the likelihood's alone. S11 above is step 1's own
  # variance, the penalised curvature of the objective step 1 maximised.
  marg <- if (is.null(state$ri))
    tryCatch(.lta_prior_marginals(state, X), error = function(e) NULL)
  lp2 <- function(v) {
    p <- par; p[idx2] <- v
    .lta_log_prior(.lta_par_unpack(p, state, layout, average = FALSE), X,
                   alpha, marg)
  }
  lg2 <- function(v) {
    p <- par; p[idx2] <- v
    .lta_penalty(.lta_par_unpack(p, state, layout, average = FALSE), X, layout,
                 alpha)$gradient[idx2]
  }
  Hp22 <- if (.lta_prior_is_zero(state, alpha) || is.na(lp2(par[idx2]))) 0 else
    .lta_prior_hessian(lp2, lg2, par[idx2])
  V2 <- .psd_pinv(-(info$H22 + Hp22))
  V2 <- (V2 + t(V2)) / 2
  V1 <- V2 %*% t(info$H12) %*% S11 %*% info$H12 %*% V2
  V  <- V2 + V1
  V  <- (V + t(V)) / 2
  if (!all(is.finite(V))) return(NULL)

  list(V = V, V2 = V2, S11 = S11, idx1 = idx1, idx2 = idx2,
       idx1_s1 = idx1_s1, H12 = info$H12, Hp22 = Hp22, indep = indep,
       method = "Two-step pseudo-ML (Bakk and Kuha, 2018)")
}

# A two-step latent transition fit under a survey design, or with sampling
# weights other than one: each step measured by its own sandwich, as the
# cross-sectional two-step (.twostep_design_terms()) and the three-step
# (.lta_threestep_vcov(), R/lta_threestep.R) are. Step 2's term becomes
# V2 (B22 - Hp22) V2 over the structural scores `S[, idx2]` (unweighted, as
# .lta_standard_errors() holds them). Step 1's variance is its fit's own
# matrix, which under a design is already its design sandwich; with weights
# alone that matrix is model-based, so the sandwich is rebuilt around it from
# step 1's case scores and its prior's curvature (`prior_hessian`). A
# transition-free step 1 (`indep`, the joint model's) reports no variance of
# its own, so its sandwich is formed on the reduced vector it was measured on
# (.lta_shared_design_vcov()). A step 1 without those pieces keeps its
# variance as it was, and the method label says so. `ts` is
# .lta_twostep_vcov()'s list, returned updated.
.lta_twostep_design <- function(ts, state, X, S, w, step1, survey, alpha = 0,
                                n_cores = 1L) {
  wt   <- state$weight_type %||% "sampling"
  meat <- function(Sc) .score_meat(sweep(Sc, 1, .meat_weights(w, wt), "*"),
                                   state$strata, state$cluster, isTRUE(survey),
                                   n = .meat_n(w, wt))
  D2 <- ts$V2 %*% (meat(S[, ts$idx2, drop = FALSE]) - ts$Hp22) %*% ts$V2
  S11 <- ts$S11
  own1 <- isTRUE(survey) && !isTRUE(ts$indep)
  if (isTRUE(ts$indep)) {
    # The curvature is .lta_twostep_vcov()'s, kept by .lta_shared_curvature().
    dv <- .lta_shared_design_vcov(step1, as.matrix(step1$data), alpha,
                                  n_cores = n_cores)
    if (!is.null(dv)) {
      j <- dv$cv$red$src[ts$idx1_s1]
      S11 <- dv$V[j, j, drop = FALSE]
      # The measurement block reports it too: this step 1 has no SEs of its
      # own to report, and under a design a packable step 1's are its design
      # sandwich, so the item SEs read the same estimator on both.
      ts$S11 <- S11
      own1 <- TRUE
    }
  } else if (!own1) {
    se1 <- step1$se
    sc1 <- tryCatch(.lta_score_matrix(step1, X), error = function(e) NULL)
    if (!is.null(se1$prior_hessian) && !is.null(sc1) &&
        identical(se1$method, "Observed information") &&
        ncol(sc1$S) == nrow(se1$vcov) && nrow(sc1$S) == length(w) &&
        identical(dim(se1$prior_hessian), dim(se1$vcov))) {
      A  <- se1$vcov
      V1 <- A %*% (meat(sc1$S) - se1$prior_hessian) %*% A
      S11 <- ((V1 + t(V1)) / 2)[ts$idx1_s1, ts$idx1_s1, drop = FALSE]
      own1 <- TRUE
    }
  }
  C  <- ts$V2 %*% t(ts$H12) %*% S11 %*% ts$H12 %*% ts$V2
  V  <- (D2 + t(D2)) / 2 + (C + t(C)) / 2
  if (!all(is.finite(V))) return(ts)
  lab <- if (isTRUE(survey)) "survey-linearized" else "robust"
  ts$V <- V
  ts$method <- sprintf("Two-step pseudo-ML (Bakk and Kuha, 2018; %s step 2, %s step 1)",
                       lab, if (own1) lab else "observed-information")
  ts
}
