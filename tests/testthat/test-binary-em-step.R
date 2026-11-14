# ==============================================================================
# The binary EM step written without sweep() (R/categorical.R, R/em_core.R)
# ==============================================================================
#
# The M-step, the likelihood clamp and the polish objective were rewritten as
# the plain arithmetic each sweep(), pmax() and pmin() stood for. These pin the
# rewritten forms to the original formulas, to the last bit.

.sweep_m_step <- function(pis_shape, X, resp, weights, prior_obs) {
  if (!is.null(weights)) {
    resp <- sweep(resp, 1, weights, "*")
    m <- colSums(sweep(X, 1, weights, "*"), na.rm = TRUE) / sum(weights)
  } else m <- colMeans(X, na.rm = TRUE)
  p <- crossprod(resp, X)
  p <- sweep(p, 2, prior_obs * m, "+")
  sweep(p, 1, colSums(resp) + prior_obs, "/")
}

test_that("the binary M-step equals the sweep() formula to the last bit", {
  set.seed(1)
  for (r in 1:20) {
    n <- 50; J <- 5; K <- 3
    X <- matrix(rbinom(n * J, 1, runif(J)), n) * 1
    resp <- matrix(runif(n * K), n); resp <- resp / rowSums(resp)
    w <- if (r %% 2) NULL else rexp(n)
    a <- r %% 3
    ms <- structure(list(n_components = K,
                         parameters = list(pis = matrix(.5, K, J)),
                         bayes_constants = list(categorical = a)),
                    class = c("bernoulli", "list"))
    got <- m_step.bernoulli(ms, X, resp, weights = w)$parameters$pis
    expect_identical(got, .sweep_m_step(NULL, X, resp, w, a / K))
  }
})

test_that("the probability clamp equals pmax(pmin()) and keeps NaN", {
  p <- matrix(c(0, 1e-20, .3, 1, 1 - 1e-17, NaN), 2)
  expect_identical(.clamp_prob(p), pmax(pmin(p, 1 - 1e-15), 1e-15))
  X <- matrix(c(1, 0, NA, 1, 1, 0), 3)
  ms <- structure(list(n_components = 2L,
                       parameters = list(pis = matrix(c(0, .4, 1, .7), 2))),
                  class = c("bernoulli_nan", "list"))
  expect_true(all(is.finite(log_likelihood(ms, X))))
})

test_that("plain ML in its documented three-zero form skips the prior", {
  set.seed(2)
  X <- matrix(rbinom(120 * 4, 1, .5), ncol = 4)
  zero <- fit_mixture(X, 2, measurement = "binary", n_init = 2, verbose = FALSE,
                      bayes_constants = list(categorical = 0, latent = 0,
                                             variances = 0))
  expect_true(.em_prior_is_zero(zero))
  on <- fit_mixture(X, 2, measurement = "binary", n_init = 2, verbose = FALSE,
                    bayes_constants = list(categorical = 1, latent = 0,
                                           variances = 0))
  expect_false(.em_prior_is_zero(on))
  cnt <- matrix(rpois(120 * 3, 2), ncol = 3)
  c0 <- fit_mixture(cnt, 2, measurement = "count", n_init = 2, verbose = FALSE,
                    bayes_constants = list(categorical = 0, latent = 0,
                                           poisson = 0))
  expect_true(.em_prior_is_zero(c0))
  c1 <- fit_mixture(cnt, 2, measurement = "count", n_init = 2, verbose = FALSE,
                    bayes_constants = list(categorical = 0, latent = 0,
                                           variances = 0))
  expect_false(.em_prior_is_zero(c1))
})
