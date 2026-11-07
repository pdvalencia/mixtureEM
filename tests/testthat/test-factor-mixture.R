# fit_mixture(factors = ): the factor mixture (mixture confirmatory factor
# analysis) on the structured-normal emission, R/factor_mixture.R.

.fmm_sim <- function(n = 400, K = 2, seed = 1, na = 0) {
  set.seed(seed)
  lam <- c(1, .8, 1.2, .9, .7, 1.1)
  nu  <- c(0, .5, -.3, .2, 0, .4)
  th  <- c(.5, .6, .4, .7, .5, .6)
  cl  <- sample(K, n, TRUE, c(.6, .4, .3)[seq_len(K)])
  eta <- rnorm(n, c(0, 1.8, -1.5)[cl], 1)
  X <- outer(eta, lam) + rep(nu, each = n) + matrix(rnorm(n * 6), n) * rep(sqrt(th), each = n)
  colnames(X) <- paste0("y", 1:6)
  if (na > 0) X[cbind(sample(n, na, TRUE), sample(2:6, na, TRUE))] <- NA
  X
}
.fmm_ml <- list(categorical = 0, latent = 0, variances = 0)
.fmm_one <- list(F = paste0("y", 1:6))

test_that("one class is maximum-likelihood factor analysis (factanal)", {
  X  <- .fmm_sim(n = 300, K = 1)
  fit <- fit_mixture(X, n_classes = 1, measurement = "continuous",
                     factors = .fmm_one, bayes_constants = .fmm_ml,
                     n_init = 2, random_state = 1, n_cores = 1)
  fa <- stats::factanal(X, factors = 1)
  n <- nrow(X); p <- ncol(X)
  Sn <- stats::cov(X) * (n - 1) / n
  ll_fa <- -n / 2 * (p * log(2 * pi) + as.numeric(determinant(Sn)$modulus) + p +
                       fa$criteria[["objective"]])
  expect_equal(fit$metrics$ll, ll_fa, tolerance = 1e-6)
  fr <- fit$factor_mixture
  std <- fr$loadings[, 1] * sqrt(fr$factor_covariances[[1]][1]) / sqrt(diag(Sn))
  expect_equal(abs(unname(std)), abs(as.vector(fa$loadings)), tolerance = 1e-4)
  expect_equal(fit$metrics$n_params, 18)
})

test_that("a two-class mixture CFA: parameters, constraints, reporting", {
  X <- .fmm_sim()
  fit <- fit_mixture(X, n_classes = 2, measurement = "continuous",
                     factors = .fmm_one, n_init = 4, random_state = 1,
                     n_cores = 1)
  fr <- fit$factor_mixture
  # 6 intercepts, 5 loadings, 6 residual variances, 1 factor variance,
  # 1 factor mean, 1 class logit.
  expect_equal(fit$metrics$n_params, 20)
  expect_equal(unname(fr$loadings[1, 1]), 1)
  expect_equal(unname(fr$factor_means[1, 1]), 0)
  expect_equal(unname(fr$intercepts[1, ]), unname(fr$intercepts[2, ]))
  # The class means are nu + Lambda alpha_k, whichever class is the reference.
  expect_equal(unname(fr$class_means[2, ] - fr$class_means[1, ]),
               unname(fr$loadings[, 1] * fr$factor_means[2, 1]), tolerance = 1e-10)
  # Sorting by size re-anchors exactly: the same likelihood unsorted.
  fit_u <- fit_mixture(X, n_classes = 2, measurement = "continuous",
                       factors = .fmm_one, n_init = 4, random_state = 1,
                       n_cores = 1, order_by_size = FALSE)
  expect_equal(fit_u$metrics$ll, fit$metrics$ll, tolerance = 1e-8)
  me <- measurement_estimates(fit, se = "hessian")
  expect_setequal(unique(me$parameter),
                  c("loading", "intercept", "factor_mean", "factor_variance",
                    "residual_variance", "class_logit"))
  expect_true(is.na(me$se[me$parameter == "loading" & me$item == "F by y1"][1]))
  expect_true(all(is.finite(me$se[me$parameter == "loading" & me$item != "F by y1"])))
  out <- capture.output(print(fit))
  expect_true(any(grepl("first indicator of each loads 1", out)))
  expect_true(any(grepl("factor means free, Class 1 at 0", out)))
  expect_output(measurement_summary(fit), "LOADINGS")
  expect_match(paste(capture.output(report_methods(fit)), collapse = " "),
               "factor mixture model")
})

test_that("class-varying intercepts and factor variances, two factors, FIML", {
  X <- .fmm_sim(n = 300, na = 60)
  fit <- fit_mixture(X, n_classes = 2, measurement = "continuous",
                     factors = list(A = c("y1", "y2", "y3"), B = c("y4", "y5", "y6")),
                     intercepts_equal = FALSE, factor_variances_equal = FALSE,
                     n_init = 2, random_state = 1, n_cores = 1)
  fr <- fit$factor_mixture
  expect_true(is.finite(fit$metrics$ll))
  expect_equal(unname(fr$factor_means), matrix(0, 2, 2))
  # 12 intercepts, 4 loadings, 6 residual variances, 2 x 3 factor
  # (co)variances, 1 class logit.
  expect_equal(fit$metrics$n_params, 29)
})

test_that("the factor mixture's scores equal central differences", {
  X <- .fmm_sim(n = 200, na = 30)
  for (fve in c(TRUE, FALSE)) {
    fit <- fit_mixture(X, n_classes = 2, measurement = "continuous",
                       factors = .fmm_one, factor_variances_equal = fve,
                       n_init = 2, random_state = 1, n_cores = 1)
    pr <- .qn_mixture_problem(fit, fit$data, fit$Y)
    free <- setdiff(seq_along(pr$par), pr$fixed)
    set.seed(3)
    par <- pr$par + rnorm(length(pr$par), sd = 0.05)
    an <- .qn_mixture_scores(pr$unpack(par), pr$lay, fit$data, pr$Yp)
    fd <- .qn_fd_scores(pr$case_ll, par, free)
    expect_lt(max(abs(an$S[, free, drop = FALSE] - fd)), 1e-5)
  }
})

test_that("what a factor mixture cannot do yet is refused by name", {
  X <- .fmm_sim(n = 100)
  expect_error(fit_mixture(X, 2, measurement = "continuous", intercepts_equal = FALSE),
               "name its factors")
  expect_error(fit_mixture(X, 2, measurement = "continuous",
                           factors = list(A = c("y1", "y2", "y3"), B = c("y3", "y4"))),
               "one factor only")
  expect_error(fit_mixture(X, 2, measurement = "continuous", factors = list(A = "y1")),
               "at least two")
  expect_error(fit_mixture(X, 2, measurement = "continuous", factors = list(A = c("y1", "zz"))),
               "not among the indicators")
  expect_error(fit_mixture(X, 2, measurement = "continuous", factors = .fmm_one,
                           predictors = data.frame(z = rnorm(100))),
               "not available yet together with `predictors`")
  expect_error(compare_mixtures(X, n_classes = 1:2, measurement = "continuous",
                                factors = .fmm_one, n_cores = 1),
               "not available yet in compare_mixtures")
})
