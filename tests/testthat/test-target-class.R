# ==============================================================================
# Binomial (target vs the rest) class regression: fit_mixture(target_class = )
# ==============================================================================
#
# The predictors move one class's odds against all the others and leave the
# others' shares relative to each other alone (Collins & Lanza, 2010, sec.
# 6.12): the multinomial logit with every non-target class's slopes held at
# zero against a non-target reference. Checked here:
#
# 1. The fitter. `.fit_mnl(fixed = )` with nothing fixed is the fit it always
#    was, to the bit, and a fixed coefficient stays exactly where it was put.
# 2. The maximum. A one-step target fit is a stationary point of the
#    constrained marginal log-likelihood written out by hand below,
#    independently of the package: an optimiser started there finds nothing
#    higher.
# 3. The bookkeeping: parameter count, zero variance at the fixed slopes, the
#    omnibus test's df, class labels kept under `start_from`, and refusals.

.tc_sim <- function(n = 400, seed = 20261115, b = 1) {
  set.seed(seed)
  P <- rbind(c(.85, .8, .8, .2, .2), c(.2, .25, .8, .8, .75),
             c(.15, .1, .15, .2, .15))
  x <- rnorm(n)
  eta <- cbind(-.3 + b * x, 0, 0)
  pr <- exp(eta); pr <- pr / rowSums(pr)
  z <- apply(pr, 1, function(p) sample.int(3, 1, prob = p))
  u <- t(sapply(z, function(k) rbinom(5, 1, P[k, ])))
  colnames(u) <- paste0("u", 1:5)
  list(u = u, x = x)
}

.tc_bc <- list(categorical = 0, latent = 0)

.tc_fit <- function(d, target = 1L, ...)
  suppressMessages(fit_mixture(d$u, n_classes = 3, measurement = "binary",
                               predictors = data.frame(x = d$x),
                               target_class = target, bayes_constants = .tc_bc,
                               n_init = 8, random_state = 3, n_cores = 1, ...))

test_that(".fit_mnl() with nothing fixed is bit-identical to the plain fit", {
  set.seed(7)
  Z <- cbind(1, rnorm(200), rbinom(200, 1, .5))
  R <- matrix(runif(600), 200); R <- R / rowSums(R)
  for (nw in list(TRUE, FALSE, "warm")) {
    a <- .fit_mnl(Z, R, augment = FALSE, newton = nw)
    b <- .fit_mnl(Z, R, augment = FALSE, newton = nw,
                  fixed = matrix(NA_real_, 3, 3))
    expect_identical(a, b)
  }
  fx <- matrix(NA_real_, 3, 3); fx[2, 2:3] <- 0
  f <- .fit_mnl(Z, R, augment = FALSE, newton = TRUE, fixed = fx)
  expect_identical(f$beta[2, 2:3], c(0, 0))
  expect_true(all(f$hessian[5:6, ] == 0))
})

test_that("a target fit is a maximum of the constrained likelihood", {
  d   <- .tc_sim()
  fit <- .tc_fit(d)
  B   <- fit$sm$parameters$beta
  t   <- fit$sm$target
  r   <- if (t == 3L) 2L else 3L
  expect_equal(unname(B[setdiff(1:3, c(t, r)), "x"] - B[r, "x"]), 0)

  # The constrained model by hand: item probabilities on the logit scale,
  # two free intercepts against `r`, and one slope on the target.
  u <- d$u; x <- d$x
  oth <- setdiff(1:3, r)
  ll <- function(th) {
    L  <- matrix(th[1:15], 3, 5)
    a  <- numeric(3); a[oth] <- th[16:17]
    eta <- matrix(a, length(x), 3, byrow = TRUE)
    eta[, t] <- eta[, t] + th[18] * x
    lp <- eta - log(rowSums(exp(eta)))
    for (k in 1:3)
      lp[, k] <- lp[, k] + u %*% plogis(L[k, ], log.p = TRUE) +
        (1 - u) %*% plogis(-L[k, ], log.p = TRUE)
    m <- apply(lp, 1, max)
    sum(m + log(rowSums(exp(lp - m))))
  }
  # Start at the fit itself.
  pk   <- fit$mm$parameters$pis
  th0  <- c(qlogis(pk), B[oth, "Intercept"] - B[r, "Intercept"],
            B[t, "x"] - B[r, "x"])
  expect_equal(ll(th0), fit$metrics$ll, tolerance = 1e-8)
  opt <- optim(th0, ll, method = "BFGS", control = list(fnscale = -1, reltol = 1e-12))
  expect_lt(opt$value - fit$metrics$ll, 1e-5)
})

test_that("parameter count, fixed variances and the omnibus df follow the target", {
  d    <- .tc_sim()
  fit  <- .tc_fit(d)
  free <- suppressMessages(fit_mixture(d$u, n_classes = 3, measurement = "binary",
            predictors = data.frame(x = d$x), n_steps = 1,
            bayes_constants = .tc_bc, n_init = 8, random_state = 3, n_cores = 1))
  expect_equal(fit$metrics$n_params, free$metrics$n_params - 1)
  expect_lte(fit$metrics$ll, free$metrics$ll + 1e-6)

  V <- vcov(fit)
  t <- fit$sm$target
  ref <- attr(V, "ref_class")
  expect_false(ref == t)
  zero <- sprintf("Class %d:x", setdiff(1:3, c(t, ref)))
  expect_identical(unname(V[zero, ]), rep(0, ncol(V)))
  expect_gt(V[sprintf("Class %d:x", t), sprintf("Class %d:x", t)], 0)

  w <- analytical_wald_test(fit, "x", ref_class = ref)
  expect_identical(w$df, 1L)
  # Against the target itself the slope is the same one number.
  wt <- analytical_wald_test(fit, "x", ref_class = t)
  expect_identical(wt$df, 1L)
  expect_equal(wt$Wald_Chi2, w$Wald_Chi2)
  out <- capture.output(s <- summary(fit))
  expect_true(any(grepl("vs the rest", out)))
  expect_true(any(grepl("(fixed)", out, fixed = TRUE)))
  rm <- paste(capture.output(print(report_methods(fit))), collapse = " ")
  expect_match(rm, "binomial logistic regression")
})

test_that("start_from keeps the named class's label", {
  d  <- .tc_sim()
  m0 <- suppressMessages(fit_mixture(d$u, n_classes = 3, measurement = "binary",
          bayes_constants = .tc_bc, n_init = 8, random_state = 3, n_cores = 1))
  # The class whose first three items are high is the generating target.
  k   <- which.max(rowMeans(m0$mm$parameters$pis[, 1:3, drop = FALSE]))
  fit <- suppressMessages(fit_mixture(d$u, n_classes = 3, measurement = "binary",
           predictors = data.frame(x = d$x), target_class = k, start_from = m0,
           bayes_constants = .tc_bc, n_cores = 1))
  expect_identical(fit$sm$target, as.integer(k))
  pk <- fit$mm$parameters$pis
  expect_identical(which.max(rowMeans(pk[, 1:3, drop = FALSE])), k)
  # The anchored fit reaches the same maximum the search does here.
  expect_equal(fit$metrics$ll, .tc_fit(d)$metrics$ll, tolerance = 1e-6)
})

test_that("target_class refuses what it does not cover yet", {
  d <- .tc_sim(n = 150)
  Z <- data.frame(x = d$x)
  expect_error(fit_mixture(d$u, n_classes = 3, measurement = "binary",
                           target_class = 1), "name the predictors")
  expect_error(fit_mixture(d$u, n_classes = 3, measurement = "binary",
                           predictors = Z, target_class = 4), "between 1 and 3")
  expect_error(fit_mixture(d$u, n_classes = 3, measurement = "binary",
                           predictors = Z, target_class = 1, n_steps = 3),
               "one-step")
  expect_message(fit_mixture(d$u, n_classes = 2, measurement = "binary",
                             predictors = Z, target_class = 1, n_init = 2,
                             n_cores = 1), "ordinary logit")
})
