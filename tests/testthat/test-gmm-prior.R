# The residual variance prior of a Gaussian growth model (one outcome): each
# class's `variances / K` pseudo-cases spread over the occasions, at the
# pooled variance of every observed score, on the residual variances only.

.gmm_prior_data <- function(n = 300, seed = 5) {
  set.seed(seed)
  X <- sample(1:2, n, TRUE, prob = c(.6, .4))
  a0 <- c(1, 3)[X] + rnorm(n, 0, .6); a1 <- c(.5, -.3)[X]
  Y <- outer(a0, rep(1, 5)) + outer(a1, 0:4) +
    matrix(rnorm(n * 5), n) * sqrt(c(1, .5)[X])
  Y[sample(length(Y), 60)] <- NA
  Y
}

local({
  Y <- .gmm_prior_data()
  v1 <- list(latent = 0, categorical = 0, poisson = 0, variances = 1)
  v0 <- list(latent = 0, categorical = 0, poisson = 0, variances = 0)

  test_that("the latent class growth model and the mixture regression agree", {
    a <- suppressWarnings(suppressMessages(fit_lcga(Y, n_classes = 2, times = 5,
      family = "gaussian", degree = 1, residual = "constant",
      residual_equal = FALSE, n_init = 10, random_state = 1,
      bayes_constants = v1)))
    d <- data.frame(id = rep(seq_len(nrow(Y)), each = 5), time = rep(0:4, nrow(Y)),
                    y = as.vector(t(Y)))
    d <- d[!is.na(d$y), ]
    b <- suppressWarnings(suppressMessages(fit_mixture_regression(d, id = "id",
      n_classes = 2, n_init = 10, random_state = 1, bayes_constants = v1,
      outcomes = list(y = list(family = "gaussian", by_class = ~ time)))))
    expect_lt(abs(a$metrics$ll - b$metrics$ll), 1e-6)
  })

  test_that("the prior sits on the residual variances, centred on the pooled one", {
    f <- suppressWarnings(suppressMessages(fit_gmm(Y, n_classes = 2, times = 5,
      family = "gaussian", random_effects = "intercept", residual = "constant",
      residual_equal = FALSE, n_init = 10, random_state = 1, bayes_constants = v1)))
    mm <- f$mm
    expect_true(isTRUE(mm$theta_prior_resid))
    s <- mean((Y[!is.na(Y)] - mean(Y, na.rm = TRUE))^2)
    expect_equal(.sn_prior_centre(mm, Y), rep(s, 5))
    # Its log-prior is that of the residual variances alone: alpha / K per
    # class, the variance constant over the five occasions.
    th <- mm$parameters$theta[, 1]
    expect_equal(.sn_theta_log_prior(mm, rep(s, 5)),
                 sum(-0.5 * 0.5 * (log(th) + s / th)), tolerance = 1e-10)
    g <- suppressWarnings(suppressMessages(fit_gmm(Y, n_classes = 2, times = 5,
      family = "gaussian", random_effects = "intercept", residual = "constant",
      residual_equal = FALSE, n_init = 10, random_state = 1, bayes_constants = v0)))
    expect_gt(f$metrics$ll, g$metrics$ll - 1)
    expect_false(isTRUE(all.equal(f$mm$parameters$theta, g$mm$parameters$theta)))
  })
})
