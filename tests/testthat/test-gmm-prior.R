# The variance prior of a Gaussian growth model (one outcome): each class's
# `variances / K` pseudo-cases on the class's whole covariance over the
# occasions (growth factors and residuals together), each occasion centred on
# its own observed variance.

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

  test_that("without priors the latent class growth model and the mixture regression agree", {
    fit2 <- function(bc) {
      a <- suppressWarnings(suppressMessages(fit_lcga(Y, n_classes = 2, times = 5,
        family = "gaussian", degree = 1, residual = "constant",
        residual_equal = FALSE, n_init = 10, random_state = 1, bayes_constants = bc)))
      d <- data.frame(id = rep(seq_len(nrow(Y)), each = 5), time = rep(0:4, nrow(Y)),
                      y = as.vector(t(Y)))
      d <- d[!is.na(d$y), ]
      b <- suppressWarnings(suppressMessages(fit_mixture_regression(d, id = "id",
        n_classes = 2, n_init = 10, random_state = 1, bayes_constants = bc,
        outcomes = list(y = list(family = "gaussian", by_class = ~ time)))))
      c(a$metrics$ll, b$metrics$ll)
    }
    ll <- fit2(v0)
    expect_lt(abs(ll[1] - ll[2]), 1e-6)
    # With the prior they differ: the growth model centres each occasion on
    # its own variance, the long-data regression on the pooled one.
    ll <- fit2(v1)
    expect_gt(abs(ll[1] - ll[2]), 1e-6)
  })

  test_that("the prior sits on the whole covariance, centred on each occasion's variance", {
    f <- suppressWarnings(suppressMessages(fit_gmm(Y, n_classes = 2, times = 5,
      family = "gaussian", random_effects = "intercept", residual = "constant",
      residual_equal = FALSE, n_init = 10, random_state = 1, bayes_constants = v1)))
    mm <- f$mm
    expect_true(isTRUE(mm$theta_prior))
    expect_false(isTRUE(mm$theta_prior_resid))
    s <- apply(Y, 2, function(y) { y <- y[!is.na(y)]; mean((y - mean(y))^2) })
    expect_equal(.sn_prior_centre(mm, Y), s, ignore_attr = TRUE)
    # Its log-prior: alpha / K per class on log|Sigma_k| + tr(D Sigma_k^-1).
    lp <- sum(vapply(1:2, function(k) {
      S <- .sn_sigma(mm, k)
      -0.5 * 0.5 * (as.numeric(determinant(S)$modulus) + sum(diag(solve(S)) * s))
    }, 0))
    expect_equal(.sn_theta_log_prior(mm, s), lp, tolerance = 1e-10)
    # Its gradient covers the growth factor's variance as well as Theta.
    par <- .qn_pack_sn_full(mm)$par
    g <- .sn_theta_prior_gh_full(mm, s)$g
    fd <- vapply(seq_along(par), function(j) {
      h <- 1e-6 * max(1, abs(par[j])); a <- b <- par; a[j] <- a[j] + h; b[j] <- b[j] - h
      (.sn_theta_log_prior(.qn_unpack_sn_full(mm, a), s) -
         .sn_theta_log_prior(.qn_unpack_sn_full(mm, b), s)) / (2 * h)
    }, 0)
    expect_lt(max(abs(g - fd)), 1e-6)
    expect_gt(sum(abs(fd) > 1e-6), length(unique(mm$parameters$theta[, 1])))
    g0 <- suppressWarnings(suppressMessages(fit_gmm(Y, n_classes = 2, times = 5,
      family = "gaussian", random_effects = "intercept", residual = "constant",
      residual_equal = FALSE, n_init = 10, random_state = 1, bayes_constants = v0)))
    expect_gt(f$metrics$ll, g0$metrics$ll - 1)
    expect_false(isTRUE(all.equal(f$mm$parameters$theta, g0$mm$parameters$theta)))
  })
})
