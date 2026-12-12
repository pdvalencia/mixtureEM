# ==============================================================================
# add_outcome() on a latent transition model with distal_on = "last": the
# status at the last wave, on a one-chain LTA, a mixture LTA, and an LTA with
# a random intercept.
#
# The stand-in fit (R/lta_stepwise.R) must hand the step-3 machinery exactly
# the LTA's own posterior of the last status: weights x exp(L), normalised,
# is P(S_T = k | x_i). Everything downstream (BCH, ML, the two-step) is the
# cross-sectional code, so the checks are that posterior, a BCH mean by hand,
# the two-step's fixed point, and the reuse of the LTA's own covariance.
# ==============================================================================

.ol_cache <- new.env(parent = emptyenv())

.ol_data <- function(ri = FALSE) {
  key <- if (ri) "ri" else "plain"
  if (!is.null(.ol_cache[[key]])) return(.ol_cache[[key]])
  set.seed(if (ri) 31 else 30)
  n <- 400; Tn <- 2; J <- 5
  f <- if (ri) rnorm(n) else rep(0, n)
  S <- matrix(0L, n, Tn)
  S[, 1] <- sample.int(2, n, TRUE)
  S[, 2] <- ifelse(runif(n) < .8, S[, 1], 3L - S[, 1])
  X <- matrix(0L, n, J * Tn)
  for (t in 1:Tn) for (j in 1:J)
    X[, (t - 1) * J + j] <- rbinom(n, 1, plogis(c(1.5, -1.5)[S[, t]] + 0.8 * f))
  y <- rnorm(n, c(0, 1)[S[, Tn]])
  fit <- fit_lta(X, n_statuses = 2, times = Tn, measurement = "binary",
                 random_intercept = if (ri) "continuous" else "none",
                 n_quadrature = 7, n_init = 2, random_state = 1, n_cores = 1)
  .ol_cache[[key]] <- list(fit = fit, y = y)
  .ol_cache[[key]]
}

# A covariate on the initial status and the transitions (or a group on
# both), so each case's last-status probabilities are its own.
.ol_data_cov <- function(kind = c("x", "group", "ri")) {
  kind <- match.arg(kind)
  key <- paste0("cov_", kind)
  if (!is.null(.ol_cache[[key]])) return(.ol_cache[[key]])
  set.seed(33)
  n <- 400; Tn <- 2; J <- 5
  x <- rnorm(n); g <- sample(1:2, n, TRUE)
  z <- if (kind == "group") c(-.7, .7)[g] else x
  f <- if (kind == "ri") rnorm(n) else rep(0, n)
  S <- matrix(0L, n, Tn)
  S[, 1] <- 1L + (runif(n) < plogis(z))
  S[, 2] <- ifelse(runif(n) < plogis(1.4 + .8 * z * (S[, 1] == 1)), S[, 1], 3L - S[, 1])
  X <- matrix(0L, n, J * Tn)
  for (t in 1:Tn) for (j in 1:J)
    X[, (t - 1) * J + j] <- rbinom(n, 1, plogis(c(1.5, -1.5)[S[, t]] + 0.8 * f))
  y <- rnorm(n, c(0, 1)[S[, Tn]])
  cov <- if (kind == "group") list(group = g) else
    list(predictors_initial = data.frame(x = x),
         predictors_transition = data.frame(x = x))
  fit <- do.call(fit_lta, c(list(X, n_statuses = 2, times = Tn,
    measurement = "binary", random_intercept = if (kind == "ri") "continuous" else "none",
    n_quadrature = 7, n_init = 2, random_state = 1, n_cores = 1), cov))
  .ol_cache[[key]] <- list(fit = fit, y = y, x = x, g = g, X = X)
  .ol_cache[[key]]
}

.ol_post <- function(proxy) {
  lp <- sweep(proxy$mm$L, 2, log(proxy$weights), "+")
  exp(lp - apply(lp, 1, function(r) max(r) + log(sum(exp(r - max(r))))))
}

test_that("the stand-in's posterior is the LTA's own, plain or with a random intercept", {
  for (ri in c(FALSE, TRUE)) {
    d <- .ol_data(ri)
    px <- mixtureEM:::.lta_stepwise_proxy(d$fit, NULL)
    expect_identical(px$distal_on, "last")
    expect_equal(unname(.ol_post(px)), unname(d$fit$gamma[[2]]),
                 tolerance = 1e-8)
  }
})

test_that("the BCH means are the one-variable BCH on the last status", {
  d <- .ol_data(FALSE)
  o <- suppressWarnings(suppressMessages(
    add_outcome(d$fit, d$y, correction = "BCH", se = "robust")))
  r <- d$fit$gamma[[2]]
  C <- sweep(crossprod(r, r), 2, colSums(r), "/")
  b <- r %*% t(solve(C))
  expect_equal(as.vector(o$sm$parameters$means),
               as.vector(crossprod(b, d$y) / colSums(b)), tolerance = 1e-6)
  expect_output(print(o), "state at the last wave")
  expect_output(print(o), "Last status 2")
})

test_that("the two-step sits at its own fixed point with the LTA held", {
  d <- .ol_data(TRUE)
  o <- suppressWarnings(suppressMessages(
    add_outcome(d$fit, d$y, steps = 2, variances = "class_specific",
                se = "hessian")))
  p <- o$sm$parameters
  m <- as.vector(p$means); v <- as.vector(p$covariances)
  g <- d$fit$gamma[[2]] * sapply(1:2, function(k) dnorm(d$y, m[k], sqrt(v[k])))
  g <- g / rowSums(g)
  expect_equal(m, as.vector(crossprod(g, d$y) / colSums(g)), tolerance = 1e-5)
  expect_output(print(o), "random intercept; two-step")
})

test_that("step 1's covariance is the LTA's own, and only when model-based", {
  d  <- .ol_data(TRUE)
  px <- mixtureEM:::.lta_stepwise_proxy(d$fit, NULL)
  V  <- mixtureEM:::.lta_frozen_vcov(px, px$mm$par)
  expect_equal(V, unname(d$fit$se$vcov), tolerance = 1e-12)
  px$mm$se$robust <- px$mm$lta$se$robust <- TRUE
  expect_null(mixtureEM:::.lta_frozen_vcov(px, px$mm$par))
  expect_null(mixtureEM:::.lta_frozen_vcov(px, px$mm$par + 1e-3))
})

test_that("the last status's derivatives are the LTA's scores with it held", {
  # d log P(y_i, S_T = k) / d theta, analytic (one score pass per status),
  # against central differences of the stand-in rebuilt at theta +- h; and
  # the unclamped pass against the differenced step-1 case scores.
  ns <- asNamespace("mixtureEM")
  for (fx in list(.ol_data(FALSE), .ol_data(TRUE), .ol_data_cov("x"),
                  .ol_data_cov("ri"))) {
    px  <- ns$.lta_stepwise_proxy(fx$fit, NULL)
    th  <- px$mm$par
    X   <- px$data
    dA  <- ns$.lta_frozen_dA(px)
    expect_identical(dim(dA), c(nrow(X), 2L, length(th)))
    A_of <- function(v) {
      m <- ns$.step1_unpack(px, v)
      sweep(m$mm$L[X[, 1], , drop = FALSE], 2, log(m$weights), "+")
    }
    h <- 1e-4
    for (a in seq_along(th)) {
      u <- th; u[a] <- u[a] + h; d <- th; d[a] <- d[a] - h
      expect_lt(max(abs((A_of(u) - A_of(d)) / (2 * h) - dA[, , a])), 1e-6)
    }
    S1 <- ns$.step1_case_scores(px, X, th, rep(1, nrow(X)))
    lc <- function(v) ns$.step1_ll_case(px, X, v)
    Sd <- vapply(seq_along(th), function(a) {
      u <- th; u[a] <- u[a] + h; d <- th; d[a] <- d[a] - h
      (lc(u) - lc(d)) / (2 * h)
    }, numeric(nrow(X)))
    expect_lt(max(abs(S1 - Sd)), 1e-6)
  }
})

test_that("a type-of-change cell needs a mixture, and says what to use", {
  d <- .ol_data(FALSE)
  expect_error(add_outcome(d$fit, d$y, distal_on = "chain"),
               "use `distal_on = \"last\"`")
  expect_error(add_outcome(d$fit, d$y, distal_on = "path"),
               "must be \"last\", \"chain\" or \"both\"")
})

test_that("with covariates or a group the stand-in's posterior is each case's own", {
  for (kind in c("x", "group", "ri")) {
    d  <- .ol_data_cov(kind)
    px <- mixtureEM:::.lta_stepwise_proxy(d$fit, NULL)
    expect_equal(unname(.ol_post(px)), unname(d$fit$gamma[[2]]),
                 tolerance = 1e-8)
    # The weights are the sample's average last-status probabilities.
    expect_equal(sum(px$weights), 1, tolerance = 1e-12)
  }
})

test_that("the two-step holds each case's own status probabilities", {
  d <- .ol_data_cov("x")
  o <- suppressWarnings(suppressMessages(
    add_outcome(d$fit, d$y, steps = 2, variances = "class_specific",
                se = "hessian")))
  p <- o$sm$parameters
  m <- as.vector(p$means); v <- as.vector(p$covariances)
  g <- d$fit$gamma[[2]] * sapply(1:2, function(k) dnorm(d$y, m[k], sqrt(v[k])))
  g <- g / rowSums(g)
  expect_equal(m, as.vector(crossprod(g, d$y) / colSums(g)), tolerance = 1e-5)
})

test_that("an ML step 3 regresses the last status on the LTA's covariates", {
  for (kind in c("x", "group")) {
    d <- .ol_data_cov(kind)
    o <- suppressWarnings(suppressMessages(
      add_outcome(d$fit, d$y, correction = "ML", se = "robust")))
    expect_s3_class(o$sm, "nested")
    B <- o$sm$models$predictor$parameters$beta
    expect_identical(ncol(B), 2L)
    expect_output(print(o), "Last status regressed on")
    expect_output(print(o), "Last status 2")
    # BCH reads the posteriors alone: no class regression.
    b <- suppressWarnings(suppressMessages(
      add_outcome(d$fit, d$y, correction = "BCH", se = "robust")))
    expect_false(inherits(b$sm, "nested"))
  }
})

test_that("an outcome on an LTA fitted under a survey design takes the design", {
  d <- .ol_data_cov("x")
  set.seed(7)
  n  <- length(d$y)
  st <- sample(1:3, n, TRUE); cl <- st * 100 + sample(1:40, n, TRUE)
  wt <- exp(0.3 * d$x + rnorm(n, 0, .3)); wt <- wt / mean(wt)
  fit <- suppressWarnings(fit_lta(
    d$X, n_statuses = 2, times = 2,
    measurement = "binary", predictors_initial = data.frame(x = d$x),
    predictors_transition = data.frame(x = d$x), weights = wt, strata = st,
    cluster = cl, n_init = 2, random_state = 1, n_cores = 1))
  expect_true(isTRUE(fit$se$design_based))
  expect_false(is.null(fit$se$vcov_model))
  # BCH: the posteriors' error table and the outcome's means are both taken
  # with the sampling weights.
  b <- suppressWarnings(suppressMessages(
    add_outcome(fit, d$y, correction = "BCH", se = "robust")))
  r <- fit$gamma[[2]]
  D <- crossprod(r, r * wt); D <- sweep(D, 2, colSums(r * wt), "/")
  a <- r %*% t(solve(D))
  expect_equal(as.vector(b$sm$parameters$means),
               as.vector(colSums(a * wt * d$y) / colSums(a * wt)),
               tolerance = 1e-8)
  # The default's step-1 term reads the model-based covariance the design's
  # sandwich was built around, as differencing step 1 would.
  f0 <- fit; f0$se$vcov_model <- NULL
  s_new <- suppressWarnings(suppressMessages(add_outcome(fit, d$y, steps = 2)))
  s_old <- suppressWarnings(suppressMessages(add_outcome(f0, d$y, steps = 2)))
  expect_equal(s_new$sm$parameters$ses, s_old$sm$parameters$ses,
               tolerance = 1e-6)
})

# A covariate acting on two items directly (`predictors_items`), so each
# case's emission, and its last-status probabilities, depend on it.
.ol_data_dif <- function() {
  if (!is.null(.ol_cache$dif)) return(.ol_cache$dif)
  set.seed(34)
  n <- 400; Tn <- 2; J <- 5
  b <- rbinom(n, 1, .4)
  S <- matrix(0L, n, Tn)
  S[, 1] <- sample.int(2, n, TRUE)
  S[, 2] <- ifelse(runif(n) < .8, S[, 1], 3L - S[, 1])
  X <- matrix(0L, n, J * Tn)
  for (t in 1:Tn) for (j in 1:J)
    X[, (t - 1) * J + j] <- 1L + rbinom(n, 1, plogis(c(1.5, -1.5)[S[, t]] +
                                                      (j <= 2) * 0.9 * b))
  colnames(X) <- paste0(rep(paste0("u", 1:J), Tn), "_t", rep(1:Tn, each = J))
  y <- rnorm(n, c(0, 1)[S[, Tn]])
  fit <- fit_lta(X, n_statuses = 2, times = Tn, measurement = "ordinal",
                 predictors_items = list(u1 = data.frame(b = b),
                                         u2 = data.frame(b = b)),
                 n_init = 2, random_state = 1, n_cores = 1)
  .ol_cache$dif <- list(fit = fit, y = y, b = b)
  .ol_cache$dif
}

test_that("with covariates on the items the stand-in's posterior is each case's own", {
  d  <- .ol_data_dif()
  px <- mixtureEM:::.lta_stepwise_proxy(d$fit, NULL)
  expect_equal(unname(.ol_post(px)), unname(d$fit$gamma[[2]]), tolerance = 1e-8)
  # Step 1's vector is the whole LTA, the item slopes included, and every
  # coordinate moves the case likelihoods the step-1 term differentiates.
  th <- mixtureEM:::.step1_pack(px)
  expect_identical(length(th), as.integer(d$fit$n_params))
  moved <- vapply(seq_along(th), function(m) {
    v <- th; v[m] <- v[m] + 1e-3
    max(abs(mixtureEM:::.step1_unpack(px, v)$mm$L - px$mm$L))
  }, numeric(1))
  expect_true(all(moved > 1e-6))
})

test_that("an outcome on an LTA with covariates on the items runs every route", {
  d <- .ol_data_dif()
  two <- suppressWarnings(suppressMessages(
    add_outcome(d$fit, d$y, steps = 2, variances = "class_specific",
                se = "hessian")))
  p <- two$sm$parameters
  m <- as.vector(p$means); v <- as.vector(p$covariances)
  g <- d$fit$gamma[[2]] * sapply(1:2, function(k) dnorm(d$y, m[k], sqrt(v[k])))
  g <- g / rowSums(g)
  expect_equal(m, as.vector(crossprod(g, d$y) / colSums(g)), tolerance = 1e-5)
  for (cr in c("BCH", "ML")) {
    o <- suppressWarnings(suppressMessages(add_outcome(d$fit, d$y, correction = cr)))
    se <- o$sm$parameters$ses
    expect_true(all(is.finite(se)) && all(se > 0))
    # The covariate acts on the items, not the statuses: an ML step 3 has no
    # status regression to carry it into.
    expect_false(inherits(o$sm, "nested"))
  }
})
