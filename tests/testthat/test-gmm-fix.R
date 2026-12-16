# Fixed growth-factor (co)variances in fit_gmm(fix = ).

sim_fix <- function(n = 400, seed = 11) {
  set.seed(seed)
  z <- rbinom(n, 1, 0.4) + 1
  i <- ifelse(z == 1, rnorm(n, 2, 1), 4)
  s <- ifelse(z == 1, rnorm(n, 0.5, 0.5), -0.3)
  outer(i, rep(1, 4)) + outer(s, 0:3) + matrix(rnorm(n * 4, 0, 0.7), n, 4)
}
zero_class <- function(k)
  data.frame(parameter = c("growth_variance", "growth_variance", "growth_covariance"),
             item = c("intercept", "linear", "intercept with linear"),
             class = k, value = 0)

test_that("a class with its growth-factor variances fixed at zero keeps them there", {
  y <- sim_fix()
  f <- fit_gmm(y, times = 4, n_classes = 2, fix = zero_class(2), n_init = 5,
               random_state = 1, family = "gaussian")
  free <- fit_gmm(y, times = 4, n_classes = 2, n_init = 5, random_state = 1, family = "gaussian")
  # Psi held equal has three free elements; fixing class 2 leaves class 1's
  # three, so the count is unchanged.
  expect_equal(f$metrics$n_params, free$metrics$n_params)
  k0 <- unique(f$growth$fix$class)
  expect_length(k0, 1L)
  expect_true(all(f$growth$psi[[k0]] == 0))
  expect_true(all(f$growth$psi[[3L - k0]] != 0))
  expect_length(f$growth$boundary, 0L)

  est <- growth_estimates(f, se = "hessian")
  fixed <- est$class == k0 & est$parameter %in% c("growth_variance", "growth_covariance")
  expect_true(all(is.na(est$se[fixed])))
  expect_true(all(is.finite(est$se[!fixed & est$parameter == "growth_mean"])))
})

test_that("fixing a factor's variance at zero in every class is random_effects without it", {
  y <- sim_fix(seed = 12)
  fx <- do.call(rbind, lapply(1:2, function(k)
    data.frame(parameter = c("growth_variance", "growth_covariance"),
               item = c("linear", "intercept with linear"), class = k, value = 0)))
  a <- fit_gmm(y, times = 4, n_classes = 2, fix = fx, n_init = 5, random_state = 2, family = "gaussian")
  b <- fit_gmm(y, times = 4, n_classes = 2, random_effects = "intercept",
               n_init = 5, random_state = 2, family = "gaussian")
  expect_lt(abs(a$metrics$ll - b$metrics$ll), 1e-3)
  expect_equal(a$metrics$n_params, b$metrics$n_params)
})

test_that("fix refuses what it cannot hold", {
  y <- sim_fix(n = 100)
  go <- function(fix, ...) fit_gmm(y, times = 4, n_classes = 2, fix = fix,
                                   n_init = 1, family = "gaussian", ...)
  expect_error(go(data.frame(parameter = "growth_variance", item = "linear",
                             class = 2, value = 0)), "covariance with intercept")
  expect_error(go(data.frame(parameter = "loading", item = "linear",
                             class = 2, value = 0)), "growth_mean, growth_variance")
  expect_error(go(data.frame(parameter = "growth_variance", item = "slope",
                             class = 1, value = 1)), "not a random growth factor")
  expect_error(go(zero_class(3)), "between 1 and 2")
  expect_error(go(data.frame(parameter = "growth_variance", item = "linear",
                             class = 1, value = -1)), "cannot be negative")
  expect_error(go(zero_class(2), random_effects = "none"), "there are none")
  expect_error(go(list(a = 1)), "data frame")
})

test_that("blrt() refuses a fit with fixed values", {
  y <- sim_fix(n = 150)
  f <- fit_gmm(y, times = 4, n_classes = 2, fix = zero_class(2), n_init = 2,
               random_state = 3, family = "gaussian")
  expect_error(blrt(k_small = 1, k_large = 2, from_fit = f, n_reps = 2,
                    verbose = FALSE), "fixed values")
})

# Growth means and residual variances: fixed values and labels.

off_prior <- list(categorical = 0, latent = 0, poisson = 0, variances = 0)
fit_cells <- function(y, fix = NULL, ...)
  fit_gmm(y, times = 4, n_classes = 2, fix = fix, n_init = 5, random_state = 3,
          family = "gaussian", bayes_constants = off_prior, ...)

test_that("a mean or residual variance fixed at its own estimate leaves the maximum where it was", {
  y <- sim_fix(seed = 21)
  free <- fit_cells(y)
  est <- growth_estimates(free, se = "hessian")
  at <- function(p, i, k) est$estimate[est$parameter == p & est$item == i & est$class == k]
  m <- fit_cells(y, data.frame(parameter = "growth_mean", item = "linear", class = 2,
                               value = at("growth_mean", "linear", 2)))
  r <- fit_cells(y, data.frame(parameter = "residual_variance", item = "T2",
                               value = at("residual_variance", "T2", 1)))
  for (f in list(m, r)) {
    expect_equal(as.numeric(logLik(f)), as.numeric(logLik(free)), tolerance = 1e-6)
    expect_equal(attr(logLik(f), "df"), attr(logLik(free), "df") - 1)
  }
  em <- growth_estimates(m, se = "hessian")
  cell <- em$parameter == "growth_mean" & em$item == "linear" & em$class == 2
  expect_equal(em$estimate[cell], at("growth_mean", "linear", 2))
  expect_true(is.na(em$se[cell]))
})

test_that("rows sharing a label are one parameter", {
  y <- sim_fix(seed = 22)
  free <- fit_cells(y)
  tied <- fit_cells(y, data.frame(parameter = "growth_mean", item = "linear",
                                  class = 1:2, label = "s"))
  e <- growth_estimates(tied, se = "hessian")
  s <- e[e$parameter == "growth_mean" & e$item == "linear", ]
  expect_equal(s$estimate[1], s$estimate[2])
  expect_equal(s$se[1], s$se[2])
  expect_equal(attr(logLik(tied), "df"), attr(logLik(free), "df") - 1)
  expect_lte(as.numeric(logLik(tied)), as.numeric(logLik(free)) + 1e-6)
  # The same table under fit_mixture()'s name for it.
  alias <- fit_gmm(y, times = 4, n_classes = 2, n_init = 5, random_state = 3,
                   family = "gaussian", bayes_constants = off_prior,
                   constraints = data.frame(parameter = "growth_mean", item = "linear",
                                            class = 1:2, label = "s"))
  expect_equal(as.numeric(logLik(alias)), as.numeric(logLik(tied)))

  rv <- fit_cells(y, data.frame(parameter = "residual_variance", item = c("T1", "T2"),
                                label = "e12"))
  th <- rv$growth$residual_variance
  expect_equal(th[, 1], th[, 2])
  expect_equal(attr(logLik(rv), "df"), attr(logLik(free), "df") - 1)
})

test_that("fix refuses growth mean and residual rows it cannot hold", {
  y <- sim_fix(seed = 23)
  expect_error(fit_cells(y, data.frame(parameter = "growth_mean", item = "linear",
                                       class = 1, value = 0, label = "a")),
               "not both")
  expect_error(fit_cells(y, data.frame(parameter = "residual_variance", item = "T1",
                                       class = 1, value = 1)),
               "names no\\s+class")
  expect_error(fit_cells(y, data.frame(parameter = "growth_mean", item = "cubic",
                                       class = 1, value = 0)),
               "growth factor")
  expect_error(fit_cells(y, data.frame(parameter = "residual_variance", item = "T1",
                                       value = 1), residual = "constant"),
               "one residual variance")
  expect_error(fit_gmm(y > 3, times = 4, n_classes = 2, family = "binomial",
                       fix = data.frame(parameter = "growth_mean", item = "linear",
                                        class = 1, value = 0)),
               "gaussian")
})
