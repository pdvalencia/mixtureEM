# ==============================================================================
# pool_imputations() and bch_weights().
#
# Rubin's rules are checked by hand from the fits' own coef() and vcov(); the
# reference-class change is checked as a linear map (estimates of a
# two-class model change sign, standard errors do not); a fit that numbers
# the classes differently is refused; bch_weights() reproduces add_outcome()'s
# BCH means as weighted means.
# ==============================================================================

.pi_cache <- new.env(parent = emptyenv())
.pi_strip <- function(m) matrix(as.numeric(m), nrow(m))

.pi_setup <- function() {
  if (!is.null(.pi_cache$s)) return(.pi_cache$s)
  set.seed(9)
  n <- 400
  x2 <- rnorm(n)
  x1 <- 0.5 * x2 + rnorm(n, 0, .8)
  cls <- rbinom(n, 1, plogis(0.8 * x1 - 0.5 * x2)) + 1L
  X <- matrix(rbinom(n * 5, 1, ifelse(cls == 1, .8, .2)), n)
  y <- rnorm(n, c(0, 1)[cls])
  fit <- fit_mixture(X, n_classes = 2, measurement = "binary", n_init = 4,
                     random_state = 1, n_cores = 1)
  miss <- runif(n) < plogis(-1.5 + x2)
  # Three crude completions of x1: enough to make the imputations differ.
  imps <- lapply(1:3, function(m) {
    set.seed(100 + m)
    z <- x1
    z[miss] <- 0.5 * x2[miss] + rnorm(sum(miss), 0, .8)
    data.frame(x1 = z, x2 = x2)
  })
  fits <- lapply(imps, function(d) suppressWarnings(
    add_covariates(fit, d, correction = "BCH", se = "robust")))
  .pi_cache$s <- list(fit = fit, fits = fits, y = y, n = n)
  .pi_cache$s
}

test_that("the pooled estimates and variances are Rubin's rules", {
  s <- .pi_setup()
  p <- pool_imputations(s$fits)
  ref <- attr(vcov(s$fits[[1]]), "ref_class")
  free <- setdiff(1:2, ref)
  Q <- t(sapply(s$fits, function(f)
    coef(f, exponentiate = FALSE, ref_class = ref)[free, ]))
  U <- lapply(s$fits, function(f) .pi_strip(vcov(f)))
  M <- 3
  Tm <- Reduce(`+`, U) / M + (1 + 1 / M) * stats::cov(Q)
  expect_equal(unname(coef(p)), unname(colMeans(Q)), tolerance = 1e-10)
  expect_equal(.pi_strip(vcov(p)), .pi_strip(Tm), tolerance = 1e-10)
  expect_equal(p$estimates$se, unname(sqrt(diag(Tm))), tolerance = 1e-10)
  expect_identical(p$m, 3L)
  expect_identical(p$ref_class, ref)
})

test_that("identical imputations add no between-imputation variance", {
  s <- .pi_setup()
  f <- s$fits[[1]]
  p <- pool_imputations(list(f, f, f))
  expect_equal(.pi_strip(vcov(p)), .pi_strip(vcov(f)), tolerance = 1e-12)
  expect_true(all(p$estimates$riv == 0))
  # With nothing missing the degrees of freedom are the complete-data ones,
  # shrunk only by Barnard and Rubin's small-sample factor.
  dfc <- s$n - 3
  expect_equal(p$estimates$df, rep((dfc + 1) / (dfc + 3) * dfc, 3),
               tolerance = 1e-10)
})

test_that("a different reference class is a linear map of the same fit", {
  s <- .pi_setup()
  p1 <- pool_imputations(s$fits, ref_class = 1)
  p2 <- pool_imputations(s$fits, ref_class = 2)
  expect_equal(unname(coef(p1)), -unname(coef(p2)), tolerance = 1e-10)
  expect_equal(p1$estimates$se, p2$estimates$se, tolerance = 1e-10)
  expect_match(p1$estimates$term[1], "^Class 2: ")
  expect_match(p2$estimates$term[1], "^Class 1: ")
  expect_output(print(p1), "Pooled over 3 imputations")
})

test_that("a fit that numbers the classes otherwise is refused", {
  s <- .pi_setup()
  f2 <- s$fits[[2]]
  f2$log_resp <- f2$log_resp[, 2:1]
  expect_error(pool_imputations(list(s$fits[[1]], f2, s$fits[[3]])),
               "numbers the classes differently")
  expect_error(pool_imputations(s$fits[1]), "at least two fits")
  expect_error(pool_imputations(list(s$fit, s$fit)), "has neither")
})

test_that("outcome means pool, and BCH weights reproduce the BCH means", {
  s <- .pi_setup()
  o <- suppressWarnings(suppressMessages(
    add_outcome(s$fit, s$y, correction = "BCH")))
  b <- bch_weights(s$fit)
  expect_equal(range(rowSums(b)), c(1, 1), tolerance = 1e-10)
  expect_equal(as.vector(o$sm$parameters$means),
               as.vector(crossprod(b, s$y) / colSums(b)), tolerance = 1e-6)
  p <- pool_imputations(list(o, o))
  expect_identical(p$what, "outcome means")
  expect_equal(unname(coef(p)), as.vector(o$sm$parameters$means))
  bm <- bch_weights(s$fit, assignment = "modal")
  expect_false(isTRUE(all.equal(b, bm)))
})
