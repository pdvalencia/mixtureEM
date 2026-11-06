# Latent profile models with within-class residual covariances
# (fit_mixture(residual_covariances =), R/lpa_covariances.R).

lpa_cov_sim <- function(n = 300, seed = 1, miss = 0) {
  set.seed(seed)
  cl <- sample(2, n, TRUE, c(.55, .45))
  M  <- rbind(c(0, 0, 0, 0), c(2, 1.6, 2.2, 1.5))
  S  <- list(matrix(c(1, .5, 0, 0, .5, 1, 0, 0, 0, 0, 1, 0, 0, 0, 0, 1), 4),
             matrix(c(1.4, -.4, 0, 0, -.4, .8, 0, 0, 0, 0, .7, 0, 0, 0, 0, 1.2), 4))
  X <- t(vapply(cl, function(k) M[k, ] + as.vector(rnorm(4) %*% chol(S[[k]])),
                numeric(4)))
  colnames(X) <- paste0("y", 1:4)
  if (miss > 0) {
    X[cbind(seq_len(n), sample(4, n, TRUE))[runif(n) < miss, , drop = FALSE]] <- NA
  }
  X
}

# The mixture log-likelihood written out directly, missing items marginalised.
lpa_cov_ll <- function(X, w, M, S) {
  sum(vapply(seq_len(nrow(X)), function(i) {
    o <- !is.na(X[i, ])
    f <- vapply(seq_along(w), function(k) {
      Sk <- S[[k]][o, o, drop = FALSE]
      r  <- X[i, o] - M[k, o]
      log(w[k]) - 0.5 * (sum(o) * log(2 * pi) +
                           as.numeric(determinant(Sk)$modulus) +
                           sum(r * solve(Sk, r)))
    }, numeric(1))
    max(f) + log(sum(exp(f - max(f))))
  }, numeric(1)))
}

lpa_cov_matrices <- function(fit) {
  rc <- fit$residual_covariances
  pr <- fit$mm$theta_pairs
  lapply(seq_len(fit$n_components), function(k) {
    S <- diag(rc$variances[k, ])
    S[pr] <- S[pr[, 2:1, drop = FALSE]] <- rc$covariances[k, ]
    S
  })
}

test_that("pairs are read in every documented form", {
  items <- paste0("y", 1:4)
  expect_equal(.lpa_residual_pairs("all", items), t(utils::combn(4, 2)))
  expect_equal(.lpa_residual_pairs(c("y2", "y1"), items), matrix(1:2, 1))
  expect_equal(.lpa_residual_pairs("y3 with y1", items), matrix(c(1L, 3L), 1))
  expect_equal(.lpa_residual_pairs(list(c("y4", "y2"), "y1 with y2", c("y2", "y4")),
                                   items),
               rbind(c(1L, 2L), c(2L, 4L)))
  expect_error(.lpa_residual_pairs(c("y1", "z9"), items), "z9")
  expect_error(.lpa_residual_pairs("y1 with y1", items), "itself")
})

test_that("with no free covariance the route reproduces the diagonal model", {
  for (miss in c(0, .15)) for (ve in c(TRUE, FALSE)) {
    X <- lpa_cov_sim(miss = miss)
    D <- diag(4); dimnames(D) <- list(colnames(X), colnames(X))
    a <- fit_mixture(X, n_classes = 2, measurement = "continuous",
                     variances_equal = ve, n_init = 5, random_state = 2,
                     n_cores = 1)
    b <- suppressWarnings(fit_mixture(
      X, n_classes = 2, measurement = "structured_normal", design = D,
      random_effects = "none", residual_equal = ve, theta_prior = TRUE,
      n_init = 5, random_state = 2, n_cores = 1))
    expect_equal(b$metrics$ll, a$metrics$ll, tolerance = 1e-6)
    expect_equal(b$metrics$n_params, a$metrics$n_params)
    o <- order(a$mm$parameters$means[, 1]); p <- order(b$mm$parameters$alpha[, 1])
    expect_equal(unname(b$mm$parameters$alpha[p, ]),
                 unname(a$mm$parameters$means[o, ]), tolerance = 1e-5)
    expect_equal(unname(b$mm$parameters$theta[p, ]),
                 unname(a$mm$parameters$covariances[o, ]), tolerance = 1e-5)
  }
})

test_that("a fit reproduces its own log-likelihood, and counts its parameters", {
  X <- lpa_cov_sim(miss = .1)
  for (spec in list(list(ve = TRUE, ce = TRUE, np = 4 * 2 + 4 + 1 + 1),
                    list(ve = FALSE, ce = FALSE, np = 4 * 2 + 8 + 2 + 1),
                    list(ve = TRUE, ce = FALSE, np = 4 * 2 + 4 + 2 + 1))) {
    fit <- fit_mixture(X, n_classes = 2, measurement = "continuous",
                       residual_covariances = "y1 with y2",
                       variances_equal = spec$ve, covariances_equal = spec$ce,
                       n_init = 5, random_state = 3, n_cores = 1)
    rc <- fit$residual_covariances
    expect_equal(fit$metrics$n_params, spec$np)
    expect_equal(lpa_cov_ll(X, fit$weights, rc$means, lpa_cov_matrices(fit)),
                 fit$metrics$ll, tolerance = 1e-8)
  }
})

test_that("class-varying covariances recover a sign that reverses", {
  X <- lpa_cov_sim(n = 600, seed = 4)
  fit <- fit_mixture(X, n_classes = 2, measurement = "continuous",
                     residual_covariances = list(c("y1", "y2")),
                     variances_equal = FALSE, n_init = 10, random_state = 5,
                     n_cores = 1)
  rc <- fit$residual_covariances
  big <- which.max(rc$means[, "y1"])
  expect_lt(rc$correlations[big, 1], 0)
  expect_gt(rc$correlations[-big, 1], 0)
  expect_match(paste(capture.output(print(fit)), collapse = "\n"),
               "1 residual covariance class-varying \\(y1 with y2\\)")
  est <- measurement_estimates(fit, se = "hessian")
  cv  <- est[est$parameter == "covariance", ]
  expect_equal(nrow(cv), 2L)
  expect_true(all(is.finite(cv$se) & cv$se > 0))
  expect_equal(sort(cv$estimate), sort(unname(rc$covariances[, 1])))
})

test_that("the covariance prior's gradient and curvature are its derivatives", {
  X <- lpa_cov_sim()
  fit <- fit_mixture(X, n_classes = 2, measurement = "continuous",
                     residual_covariances = "all", variances_equal = FALSE,
                     n_init = 3, random_state = 6, n_cores = 1)
  ms <- fit$mm
  ms$parameters$theta <- ms$parameters$theta * 1.3
  s2 <- .marginal_var(X)
  p0 <- .qn_pack_sn(ms)$par
  f  <- function(p) .sn_theta_log_prior(.qn_unpack_sn(ms, p), s2)
  gr <- function(p) .sn_theta_prior_gh(.qn_unpack_sn(ms, p), s2)$g
  fd <- function(fun, i, h) {
    a <- p0; b <- p0; a[i] <- a[i] + h; b[i] <- b[i] - h
    (fun(a) - fun(b)) / (2 * h)
  }
  gh <- .sn_theta_prior_gh(ms, s2)
  expect_equal(gh$g, vapply(seq_along(p0), function(i) fd(f, i, 1e-5), 0),
               tolerance = 1e-6)
  expect_equal(gh$H, vapply(seq_along(p0), function(i) fd(gr, i, 1e-4),
                            numeric(length(p0))), tolerance = 1e-5)
})

test_that("what the route does not cover yet is refused by name", {
  X <- lpa_cov_sim(n = 60)
  expect_error(fit_mixture(X, 2, measurement = "continuous",
                           covariances_equal = FALSE),
               "residual_covariances")
  expect_error(fit_mixture(X, 2, measurement = "binary",
                           residual_covariances = "all"),
               "continuous")
  expect_error(fit_mixture(X, 2, measurement = "continuous",
                           residual_covariances = "all",
                           group = rep(1:2, 30)),
               "`group`")
})
