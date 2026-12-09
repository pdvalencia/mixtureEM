# ==============================================================================
# Two-step estimation (n_steps = 2; Bakk & Kuha, 2018)
# ==============================================================================
#
# The two-step holds the measurement model at its step-1 estimate and
# maximises the full likelihood over the structural parameters, re-scoring
# every case under the joint model at each iteration. Three exact
# consequences are checked here, none of which needs an external target:
#
# (a) the freeze bites: the measurement parameters and the pooled class sizes
#     are bit-identical to the step-1 fit, for every measurement family and
#     with the priors on or off;
# (b) with near-perfect separation the one-step, two-step and ML three-step
#     agree, because a covariate can then move no class probability;
# (c) freeing the measurement block from the two-step solution and continuing
#     EM lands on the one-step maximum -- the freeze is the only difference.
#
# The remaining assertions check that the estimator is not the uncorrected
# third step it replaced, and that add_covariates(steps = 2) is the same fit.

.ts_sim <- function(measurement = "binary", n = 400, seed = 20260921, rho = 0.85) {
  set.seed(seed)
  z   <- rnorm(n)
  cls <- 1L + rbinom(n, 1, plogis(-0.4 + 0.9 * z))
  X <- switch(measurement,
    binary = matrix(rbinom(n * 6, 1, ifelse(rep(cls, 6) == 1L, rho, 1 - rho)),
                    n, 6),
    continuous = matrix(rnorm(n * 6, ifelse(rep(cls, 6) == 1L, 1, -1)), n, 6),
    categorical = matrix(vapply(rep(cls, 6), function(k)
      sample(1:3, 1, prob = if (k == 1L) c(.7, .2, .1) else c(.1, .2, .7)),
      integer(1)), n, 6))
  y <- rnorm(n, mean = ifelse(cls == 1L, 2, 0))
  list(X = X, Z = data.frame(z = z), y = y)
}

.ts_fit <- function(d, measurement, structural, n_steps, correction = "none",
                    bayes_constants = NULL, n_init = 5, ...) {
  args <- list(d$X, n_classes = 2, measurement = measurement,
               n_steps = n_steps, correction = correction, n_init = n_init,
               random_state = 1, bayes_constants = bayes_constants, ...)
  if (measurement == "continuous") args$variances_equal <- FALSE
  if (structural == "predictors") args$predictors <- d$Z else args$outcome <- d$y
  suppressMessages(do.call(fit_mixture, args))
}

.ts_anchor <- function(fit) {
  B <- fit$sm$parameters$beta
  sweep(B, 2, B[nrow(B), ], "-")[1, ]
}

# ------------------------------------------------------------------------------
# (a) the freeze
# ------------------------------------------------------------------------------

test_that("the two-step leaves the measurement model and class sizes at step 1", {
  # Same seed, same step-1 search: the uncorrected third step (n_steps = 3,
  # correction = "none") never touches the measurement block, so it is the
  # reference for what step 1 produced. A grid, not a fixture: every family
  # the engine fits (categorical is the one outside the L-BFGS polish, so it
  # exercises the EM-only path), with the priors on and off, under a class
  # predictor and under a distal outcome.
  off <- list(latent = 0, categorical = 0, variances = 0)
  for (measurement in c("binary", "continuous", "categorical")) {
    d <- .ts_sim(measurement)
    for (priors in list(NULL, off)) for (structural in c("predictors", "outcome")) {
      fit2 <- .ts_fit(d, measurement, structural, n_steps = 2,
                      bayes_constants = priors)
      fit3 <- .ts_fit(d, measurement, structural, n_steps = 3,
                      bayes_constants = priors)
      info <- sprintf("%s / %s / priors %s", measurement, structural,
                      if (is.null(priors)) "on" else "off")
      expect_true(fit2$converged, info = info)
      expect_identical(fit2$weights, fit3$weights, info = info)
      for (nm in names(fit3$mm$parameters))
        expect_identical(fit2$mm$parameters[[nm]], fit3$mm$parameters[[nm]],
                         info = paste(info, nm))
      expect_null(fit2$frozen, info = info)
      expect_equal(fit2$n_steps, 2L, info = info)
    }
  }
})

# ------------------------------------------------------------------------------
# It is not the uncorrected third step
# ------------------------------------------------------------------------------

test_that("the two-step climbs the joint likelihood the naive third step does not", {
  d   <- .ts_sim("binary")
  off <- list(latent = 0, categorical = 0)
  for (priors in list(NULL, off)) {
    fit2 <- .ts_fit(d, "binary", "predictors", n_steps = 2, bayes_constants = priors)
    fit3 <- .ts_fit(d, "binary", "predictors", n_steps = 3, bayes_constants = priors)
    # Different estimators, different coefficients.
    expect_gt(max(abs(.ts_anchor(fit2) - .ts_anchor(fit3))), 1e-3)
    # metrics$ll is the joint log-likelihood at the two-step point; the
    # naive coefficients score lower on the same objective. With the priors
    # off that objective is exactly what EM maximised, so the inequality is
    # a property of the estimator and not of the penalty.
    if (!is.null(priors)) {
      ll_naive <- sum(fit3$sample_weights *
                        e_step(fit3, fit3$data, fit3$Y)$log_prob_norm)
      expect_gt(fit2$metrics$ll, ll_naive)
      ll_self <- sum(fit2$sample_weights *
                       e_step(fit2, fit2$data, fit2$Y)$log_prob_norm)
      expect_equal(fit2$metrics$ll, ll_self, tolerance = 1e-10)
    }
  }
  # A two-step fit reports a step 1 of its own.
  expect_false(is.null(fit2$step1_metrics))
})

# ------------------------------------------------------------------------------
# (b) near-perfect separation
# ------------------------------------------------------------------------------

test_that("with entropy near 1 the one-, two- and three-step agree", {
  d    <- .ts_sim("binary", rho = 0.98)
  fit1 <- .ts_fit(d, "binary", "predictors", n_steps = 1)
  fit2 <- .ts_fit(d, "binary", "predictors", n_steps = 2)
  fit3 <- .ts_fit(d, "binary", "predictors", n_steps = 3, correction = "ML")
  expect_gt(fit2$metrics$entropy, 0.95)
  b1 <- .ts_anchor(fit1); b2 <- .ts_anchor(fit2); b3 <- .ts_anchor(fit3)
  # Classes may be labelled the other way round in a different fit: align on
  # the sign of the slope.
  if (sign(b1["z"]) != sign(b2["z"])) b2 <- -b2
  if (sign(b1["z"]) != sign(b3["z"])) b3 <- -b3
  expect_lt(max(abs(b2 - b1)), 0.1)
  expect_lt(max(abs(b3 - b1)), 0.1)
})

# ------------------------------------------------------------------------------
# (c) the freeze is the only difference from one-step
# ------------------------------------------------------------------------------

test_that("freeing the measurement block from the two-step solution recovers one-step", {
  d    <- .ts_sim("binary")
  fit1 <- .ts_fit(d, "binary", "predictors", n_steps = 1, n_init = 10)
  fit2 <- .ts_fit(d, "binary", "predictors", n_steps = 2)
  # Resume the engine's own loop from the two-step state with nothing frozen:
  # the same EM the one-step fit runs, started where the two-step stopped.
  st <- fit2
  st$frozen <- NULL
  st <- fit_single_init(st, fit2$data, fit2$Y, max_iter = 2000,
                        refine = FALSE, init_state = st)
  ll_freed <- sum(st$sample_weights * st$lower_bound)
  expect_true(st$converged)
  expect_lt(abs(ll_freed - fit1$metrics$ll), 1e-2)
})

# ------------------------------------------------------------------------------
# The add_*() interface
# ------------------------------------------------------------------------------

test_that("add_covariates(steps = 2) is the two-step on the fitted model", {
  d    <- .ts_sim("binary")
  fit2 <- .ts_fit(d, "binary", "predictors", n_steps = 2)
  fit0 <- suppressMessages(fit_mixture(d$X, n_classes = 2, measurement = "binary",
                                       n_init = 5, random_state = 1))
  fita <- suppressMessages(add_covariates(fit0, d$Z, steps = 2))
  expect_equal(fita$n_steps, 2L)
  expect_equal(fita$correction, "none")
  expect_equal(.ts_anchor(fita), .ts_anchor(fit2), tolerance = 1e-6)
  expect_equal(fita$metrics$ll, fit2$metrics$ll, tolerance = 1e-8)
  expect_false(is.null(fita$Y))

  expect_error(add_covariates(fit0, d$Z, steps = 2, correction = "ML"),
               "three-step only")
  expect_error(add_outcome(fit0, d$y, steps = 2, correction = "BCH"),
               "three-step only")
  expect_error(add_covariates(fit0, d$Z, steps = 4), "must be 3")

  # The same covariance whichever entry point built the fit, and the printed
  # estimator names it. The two routes converge separately, so the sandwich
  # agrees to about 1e-4 across platforms (macOS arm64), not to 1e-5.
  expect_equal(fita$sm$parameters$V_robust, fit2$sm$parameters$V_robust,
               tolerance = 1e-3)
  out <- capture.output(summary(fita))
  expect_true(any(grepl("Two-step pseudo-ML", out, fixed = TRUE)))

  fitb <- suppressMessages(add_outcome(fit0, d$y, steps = 2))
  expect_equal(fitb$n_steps, 2L)
  expect_identical(fitb$weights, fit0$weights)
  expect_identical(fitb$mm$parameters$pis, fit0$mm$parameters$pis)
})

test_that("lr_test() takes two-step fits that share step 1 and refuses others", {
  d    <- .ts_sim("binary")
  Z2   <- data.frame(z = d$Z$z, w = rnorm(nrow(d$Z)))
  fit0 <- suppressMessages(fit_mixture(d$X, n_classes = 2, measurement = "binary",
                                       n_init = 5, random_state = 1))
  fitz  <- suppressMessages(add_covariates(fit0, d$Z, steps = 2))
  fitzw <- suppressMessages(add_covariates(fit0, Z2, steps = 2))

  # Step 1 beside its two-step: the frozen pooled weights are not counted on
  # the two-step side, so df is the slope count, K - 1 per predictor.
  r <- lr_test(fit0, fitzw)
  expect_equal(r$df, 2)
  expect_equal(r$statistic, -2 * (fit0$metrics$ll - fitzw$metrics$ll),
               tolerance = 1e-10)
  r <- lr_test(fitz, fitzw)
  expect_equal(r$df, 1)
  expect_gte(r$statistic, 0)

  # A one-step joint fit sits at a different measurement block.
  fit1 <- .ts_fit(d, "binary", "predictors", n_steps = 1)
  expect_error(lr_test(fitz, fit1), "do not nest")
  # So does a two-step built on another step-1 fit.
  other <- suppressMessages(fit_mixture(d$X[-1, ], n_classes = 2,
                                        measurement = "binary", n_init = 5,
                                        random_state = 1))
  expect_error(lr_test(other, fitzw), "do not nest")
})

# ------------------------------------------------------------------------------
# (d) standard errors: the pseudo-ML variance of Bakk & Kuha (2018, eq. 5)
# ------------------------------------------------------------------------------

test_that("the two-step V2 is the inverse observed information of the joint likelihood", {
  # se = "hessian" is I22^{-1}, differenced block-wise in
  # .twostep_information(). Check it against a from-scratch joint
  # log-likelihood differentiated by optimHess(), which shares no code with it.
  d   <- .ts_sim("binary", rho = 0.7)
  fit <- .ts_fit(d, "binary", "predictors", n_steps = 2, se = "hessian")
  expect_match(fit$sm$parameters$V_method, "step 2 only")

  # The structural coefficients are fitted with the latent prior (alpha = 1,
  # spread over the unique covariate patterns), so the information is that of
  # the likelihood plus the prior.
  A  <- log_likelihood(fit$mm, d$X)
  Zm <- cbind(1, as.matrix(d$Z))
  U  <- unique(Zm)
  nll <- function(b) {
    eta <- Zm %*% t(rbind(b, 0))
    lp  <- (1 / (2 * nrow(U))) * sum(log(softmax_rows(U %*% t(rbind(b, 0)))))
    -sum(logsumexp(A + eta - log(rowSums(exp(eta))), MARGIN = 1)) - lp
  }
  B  <- fit$sm$parameters$beta
  b0 <- B[1, ] - B[2, ]
  ref <- solve(optimHess(b0, nll))
  # sort_model_classes() may have moved the anchor; compare on the free block
  # after re-anchoring on row 2, which is where optimHess()'s vector lives.
  V <- .recenter_covariate_beta(fit$sm, 2L)$parameters$V_robust[1:2, 1:2]
  # I22 is a four-point second difference of the total log-likelihood at
  # .step1_fd_step, so its rounding error depends on the platform's arithmetic:
  # against a Richardson-extrapolated Hessian it is about 2e-5 on Windows and
  # reached 1.7e-4 on macOS arm64. 1e-3 still separates a correct information
  # matrix from a wrong one by orders of magnitude.
  expect_equal(V, ref, tolerance = 1e-3, ignore_attr = TRUE)
})

test_that("the step-1 term is large at weak separation and vanishes at strong", {
  ratio <- function(rho) {
    d  <- .ts_sim("binary", rho = rho)
    fc <- .ts_fit(d, "binary", "predictors", n_steps = 2, se = "corrected")
    fh <- .ts_fit(d, "binary", "predictors", n_steps = 2, se = "hessian")
    expect_match(fc$sm$parameters$V_method, "Two-step pseudo-ML")
    Vc <- fc$sm$parameters$V_robust
    Vh <- fh$sm$parameters$V_robust
    # V = V2 + V1 with V1 positive semi-definite, so the corrected variance
    # dominates the step-2-only one in every direction.
    ev <- eigen(Vc - Vh, symmetric = TRUE, only.values = TRUE)$values
    expect_gte(min(ev), -1e-8 * max(abs(ev)))
    free <- which(diag(Vh) > 0)          # the anchored class's block is zero
    expect_length(free, 2L)
    list(entropy = fc$metrics$entropy,
         ratio   = sqrt(diag(Vh))[free] / sqrt(diag(Vc))[free])
  }
  # Weak separation: the step-2-only standard errors capture well under the
  # whole (Bakk & Kuha, Table 2). Measured on this fixture at entropy 0.60:
  # 0.60 on the intercept, 0.97 on the slope.
  weak <- ratio(0.7)
  expect_lt(weak$entropy, 0.7)
  expect_lt(min(weak$ratio), 0.75)
  expect_lt(max(weak$ratio), 0.995)
  # Near-perfect separation: the step-1 estimate no longer moves the class
  # probabilities, so the step-1 term is nil and the two agree.
  strong <- ratio(0.98)
  expect_gt(strong$entropy, 0.99)
  expect_gt(min(strong$ratio), 0.99)
})

test_that("a distal two-step takes V2 from the joint likelihood and adds step 1's term", {
  # With a distal outcome the class sizes are step 1's, so step 2's joint
  # log-likelihood is sum_i log sum_k pi_k P(x_i | k) f(y_i | k) with only the
  # outcome free. Its inverse observed information, by optimHess() on the
  # natural (mean, variance) scale, is the se = "hessian" covariance. Step 2
  # maximises it plus the outcome's variance prior at the default constant,
  # 1/K pseudo-cases per class at the outcome's observed variance, so the
  # prior's curvature belongs in the information too.
  d  <- .ts_sim("binary", rho = 0.7)
  fh <- .ts_fit(d, "binary", "outcome", n_steps = 2, se = "hessian",
                outcome_variances = "class_specific")
  fc <- .ts_fit(d, "binary", "outcome", n_steps = 2, se = "corrected",
                outcome_variances = "class_specific")
  expect_match(fh$sm$parameters$V_method, "step 2 only")
  expect_match(fc$sm$parameters$V_method, "Two-step pseudo-ML")
  A   <- sweep(log_likelihood(fh$mm, d$X), 2, log(fh$weights), "+")
  s2  <- mean((d$y - mean(d$y))^2)
  nll <- function(t) -sum(logsumexp(A + cbind(
    dnorm(d$y, t[1], sqrt(t[3]), log = TRUE),
    dnorm(d$y, t[2], sqrt(t[4]), log = TRUE)), MARGIN = 1)) +
    0.25 * sum(log(t[3:4]) + s2 / t[3:4])
  p   <- fh$sm$parameters
  ref <- solve(optimHess(c(p$means, p$covariances), nll))
  # V_pmv is (sizes, means, variances); step 1 known leaves the size block zero.
  expect_equal(p$V_pmv[3:6, 3:6], ref, tolerance = 1e-3, ignore_attr = TRUE)
  expect_equal(p$Sigma_mu, ref[1:2, 1:2], tolerance = 1e-3, ignore_attr = TRUE)
  # V = V2 + G S11 G' dominates V2, and at this separation visibly.
  Vc <- fc$sm$parameters$V_pmv[3:6, 3:6]
  ev <- eigen(Vc - p$V_pmv[3:6, 3:6], symmetric = TRUE, only.values = TRUE)$values
  expect_gte(min(ev), -1e-8 * max(abs(ev)))
  expect_lt(min(sqrt(diag(ref)) / sqrt(diag(Vc))), 0.95)
  # The sizes now carry step 1's variance into the effect-size matrix.
  expect_gt(fc$sm$parameters$V_pmv[1, 1], 0)
})

test_that("a distal two-step with a covariate takes V2 from the joint likelihood too", {
  d  <- .ts_sim("binary", rho = 0.7)
  f1 <- suppressMessages(fit_mixture(d$X, n_classes = 2, measurement = "binary",
                                     n_init = 5, random_state = 1))
  z  <- d$Z$z
  add <- function(se) suppressMessages(add_outcome(
    f1, d$y, covariates = data.frame(z = z), slopes = "class_specific",
    steps = 2, se = se))
  fh <- add("hessian"); fc <- add("corrected")
  expect_match(fh$sm$parameters$V_method, "step 2 only")
  expect_match(fc$sm$parameters$V_method, "Two-step pseudo-ML")
  p  <- fh$sm$parameters
  A  <- sweep(log_likelihood(f1$mm, d$X), 2, log(f1$weights), "+")
  # (a1, a2, b1, b2, v): class intercepts, class slopes on z, one variance,
  # which carries the default variance prior: one pseudo-case at the
  # outcome's marginal variance.
  s2  <- mean((d$y - mean(d$y))^2)
  nll <- function(t) -sum(logsumexp(A + cbind(
    dnorm(d$y, t[1] + t[3] * z, sqrt(t[5]), log = TRUE),
    dnorm(d$y, t[2] + t[4] * z, sqrt(t[5]), log = TRUE)), MARGIN = 1)) +
    0.5 * (log(t[5]) + s2 / t[5])
  ref <- solve(optimHess(c(as.vector(p$beta_pooled), p$covariances[1]), nll))
  expect_equal(p$cov_theta, ref[1:4, 1:4], tolerance = 1e-3, ignore_attr = TRUE)
  expect_equal(as.vector(p$ses), sqrt(diag(ref))[1:4], tolerance = 1e-3)
  expect_true(all(fc$sm$parameters$ses >= p$ses - 1e-10))
})

test_that("a categorical outcome's Hessian is stored in the layout its readers index", {
  # Three categories: beta_pooled is 2 x K, and .qn_pack_sm()'s column-major
  # vector differs from the readers' row-major one.
  B  <- matrix(c(1, 2, 3, 4, 5, 6), 2, 3)
  sm <- structure(list(parameters = list(beta_pooled = B), n_components = 3L),
                  class = c("distal_pooled", "emission"))
  o  <- .distal_reader_order(sm)
  expect_equal(as.vector(B)[o], as.vector(t(B)))
  st <- .store_categorical_vcov(sm, diag(as.vector(B)))
  expect_equal(diag(pinv(-st$parameters$hessian)), as.vector(t(B)))
  Bk <- array(1:12, c(2, 2, 3))                  # K = 2, M - 1 = 2, D = 3
  sr <- structure(list(parameters = list(betas = Bk), n_components = 2L),
                  class = c("distal_regression", "emission"))
  sr <- .store_categorical_vcov(sr, diag(as.vector(Bk)))
  for (k in 1:2)
    expect_equal(diag(pinv(-sr$parameters$hessians[[k]])),
                 as.vector(t(matrix(Bk[k, , ], 2, 3))))

  # End to end: the two-step V2 of a three-category outcome, against the
  # inverse observed information in the readers' layout (b2 by class, then b3).
  d  <- .ts_sim("binary", rho = 0.75)
  set.seed(5)
  u  <- vapply(d$y, function(v) sample(1:3, 1, prob = if (v > 1) c(.5, .3, .2)
                                         else c(.2, .3, .5)), 1L)
  # Priors off: with them, step 2's curvature includes the outcome prior's.
  f1 <- suppressMessages(fit_mixture(d$X, n_classes = 2, measurement = "binary",
                                     n_init = 5, random_state = 1,
                                     bayes_constants = list(categorical = 0,
                                                            latent = 0)))
  fh <- suppressMessages(add_outcome(f1, u, outcome_type = "categorical",
                                     steps = 2, se = "hessian"))
  Bh <- fh$sm$parameters$beta_pooled
  A  <- sweep(log_likelihood(f1$mm, d$X), 2, log(f1$weights), "+")
  lp <- function(b2, b3) { L <- c(0, b2, b3); (L - log(sum(exp(L))))[u] }
  nll <- function(t) -sum(logsumexp(A + cbind(lp(t[1], t[3]), lp(t[2], t[4])),
                                    MARGIN = 1))
  ref <- solve(optimHess(as.vector(t(Bh)), nll))
  expect_equal(pinv(-fh$sm$parameters$hessian), ref, tolerance = 1e-3,
               ignore_attr = TRUE)
})

test_that("the three se values give three estimators that confint() reads", {
  d  <- .ts_sim("binary", rho = 0.8)
  fr <- .ts_fit(d, "binary", "predictors", n_steps = 2, se = "robust")
  expect_match(fr$sm$parameters$V_method, "Two-step sandwich")
  ci <- confint(fr)
  expect_match(attr(ci, "method"), "Two-step sandwich")
  expect_equal(dim(vcov(fr)), c(2L, 2L))   # the free block only
  # The sandwich and the observed information agree in order of magnitude on
  # a correctly specified model; neither is the Q-function Hessian.
  fh <- .ts_fit(d, "binary", "predictors", n_steps = 2, se = "hessian")
  sr <- sqrt(diag(fr$sm$parameters$V_robust))
  sh <- sqrt(diag(fh$sm$parameters$V_robust))
  ok <- sh > 0
  expect_lt(max(abs(sr[ok] / sh[ok] - 1)), 0.25)
})
