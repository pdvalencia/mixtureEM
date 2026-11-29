# ==============================================================================
# One name per argument across the families, old names kept as aliases
# ==============================================================================
#
# `n_steps` (add_covariates, add_outcome; was `steps`), `indicators` (fit_lcga,
# fit_gmm; was `indicator`) and `se` (fit_lta, fit_joint_classes, link_models;
# was `standard_errors`). An alias is the same argument under another name, so
# the two calls must return the same fit; only the stored call differs.

.same_fit <- function(a, b) {
  a$call <- NULL; b$call <- NULL
  a$step3_call <- NULL; b$step3_call <- NULL
  a$timing <- NULL; b$timing <- NULL
  a$elapsed <- NULL; b$elapsed <- NULL
  expect_equal(unclass(a), unclass(b), tolerance = 0)
}

.alias_lca <- function(n = 400, seed = 3) {
  set.seed(seed)
  cl <- rbinom(n, 1, 0.4) + 1L
  U  <- sapply(1:5, function(j) rbinom(n, 1, c(0.85, 0.2)[cl]))
  list(U = U, y = rnorm(n, c(0, 1)[cl]), z = rnorm(n))
}

.alias_lta <- function(n = 300, seed = 5) {
  set.seed(seed)
  s1 <- sample(1:2, n, TRUE)
  s2 <- ifelse(runif(n) < 0.8, s1, 3L - s1)
  mk <- function(s) sapply(1:4, function(j) rbinom(n, 1, c(0.85, 0.15)[s]))
  cbind(mk(s1), mk(s2))
}

test_that("add_outcome() and add_covariates(): `steps` is `n_steps`", {
  d <- .alias_lca()
  fit <- suppressWarnings(fit_mixture(d$U, n_classes = 2, measurement = "binary",
                                      n_init = 3, random_state = 1))
  .same_fit(add_outcome(fit, d$y, n_steps = 2), add_outcome(fit, d$y, steps = 2))
  .same_fit(add_covariates(fit, d$z, n_steps = 2),
            add_covariates(fit, d$z, steps = 2))
  expect_error(add_outcome(fit, d$y, n_steps = 3, steps = 2),
               "`steps` is the old name of `n_steps`")
  # The same value under both names is not a conflict.
  expect_no_error(add_outcome(fit, d$y, n_steps = 2, steps = 2))
})

test_that("fit_lcga() and fit_gmm(): `indicator` is `indicators`", {
  set.seed(8)
  n <- 200; cl <- rbinom(n, 1, 0.5)
  yb <- sapply(0:3, function(t) rbinom(n, 1, plogis(-1 + cl * 2 + 0.3 * t)))
  .same_fit(fit_lcga(indicators = yb, n_classes = 2, times = 4,
                     family = "binomial", n_init = 2, random_state = 1),
            fit_lcga(indicator = yb, n_classes = 2, times = 4,
                     family = "binomial", n_init = 2, random_state = 1))
  yc <- sapply(0:3, function(t) rnorm(n, cl * 2 + 0.5 * t))
  .same_fit(fit_gmm(indicators = yc, n_classes = 2, times = 4,
                    family = "gaussian", random_effects = "intercept", n_init = 2, random_state = 1),
            fit_gmm(indicator = yc, n_classes = 2, times = 4,
                    family = "gaussian", random_effects = "intercept", n_init = 2, random_state = 1))
  expect_error(fit_gmm(yc, indicator = yb, n_classes = 2, times = 4,
                       family = "gaussian"),
               "`indicator` is the old name of `indicators`")
})

test_that("fit_lta(): `standard_errors` is `se`, and \"hessian\" is TRUE", {
  X <- .alias_lta()
  one <- function(...) fit_lta(X, n_statuses = 2, times = 2,
                               measurement = "binary", n_init = 2,
                               random_state = 1, n_cores = 1, ...)
  .same_fit(one(se = FALSE), one(standard_errors = FALSE))
  .same_fit(one(se = "robust"), one(standard_errors = "robust"))
  .same_fit(one(se = "hessian"), one())
  expect_error(one(se = "robust", standard_errors = FALSE),
               "`standard_errors` is the old name of `se`")
  expect_error(one(se = "opg"), "`se` must be TRUE")
})

test_that("fit_joint_classes(): `standard_errors` is `se`", {
  set.seed(4)
  n <- 300; x <- sample(1:2, n, TRUE); y <- ifelse(runif(n) < .8, x, 3L - x)
  A <- sapply(1:4, function(j) rbinom(n, 1, c(0.85, 0.15)[x]))
  S <- sapply(1:4, function(j) rbinom(n, 1, c(0.85, 0.15)[y]))
  .same_fit(fit_joint_classes(A, S, n_init = 2, random_state = 1, n_cores = 1,
                              se = FALSE),
            fit_joint_classes(A, S, n_init = 2, random_state = 1, n_cores = 1,
                              standard_errors = FALSE))
})

test_that("link_models(): `se = FALSE` is `standard_errors = FALSE`", {
  d1 <- .alias_lca(seed = 11); d2 <- .alias_lca(seed = 12)
  f <- function(U) suppressWarnings(fit_mixture(U, n_classes = 2,
         measurement = "binary", n_init = 2, random_state = 1))
  m <- list(f(d1$U), f(d2$U))
  a <- link_models(m, se = FALSE, random_state = 1)
  .same_fit(a, link_models(m, standard_errors = FALSE, random_state = 1))
  expect_null(a$vcov)
  .same_fit(link_models(m, random_state = 1),
            link_models(m, standard_errors = TRUE, random_state = 1))
  expect_error(link_models(m, se = "hessian", standard_errors = FALSE),
               "old name of `se = FALSE`")
})

test_that("fit_lta() and fit_rmlca() need `measurement`", {
  X <- .alias_lta()
  expect_error(fit_lta(X, n_statuses = 2, times = 2),
               "`measurement` is required in fit_lta\\(\\).*\"binary\"")
  expect_error(fit_rmlca(X, n_classes = 2, times = 2),
               "`measurement` is required in fit_rmlca\\(\\)")
  expect_error(compare_longitudinal(X, k_range = 2, times = 2),
               "`measurement` is required in fit_lta\\(\\)")
  expect_error(compare_longitudinal(X, k_range = 2, model = "rmlca",
                                    times = 2),
               "`measurement` is required in fit_rmlca\\(\\)")
})

test_that("a misspelled argument to a wrapper is named, not silently dropped", {
  X <- .alias_lta()
  f <- function(...) fit_rmlca(X, n_classes = 2, times = 2, measurement = "binary",
                               n_init = 2, random_state = 1, n_cores = 1, ...)
  expect_warning(f(time_invariance = "full"),
                 "no argument `time_invariance`.*Did you mean `measurement_invariance`")
  expect_warning(f(n_inti = 5), "Did you mean `n_init`")
  # names the layers below read from `...` pass quietly
  w <- character()
  withCallingHandlers(suppressMessages(f(weight_type = "frequency")),
                      warning = function(c) {
                        w <<- c(w, conditionMessage(c)); invokeRestart("muffleWarning") })
  expect_false(any(grepl("no argument", w)))
})
