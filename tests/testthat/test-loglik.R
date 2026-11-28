# logLik(), and through it stats::AIC() and stats::BIC(), on every fit: the
# numbers must be the ones the fit itself reports.

test_that("logLik/AIC/BIC equal the fit's own metrics: LCA, weighted LCA, LTA", {
  set.seed(4)
  n <- 300
  z <- sample(2, n, TRUE)
  B <- matrix(rbinom(n * 5, 1, c(.2, .8)[z]), n, 5)
  f <- fit_mixture(B, n_classes = 2, measurement = "binary", n_init = 2,
                   random_state = 1, n_cores = 1, standard_errors = FALSE)
  expect_s3_class(logLik(f), "logLik")
  expect_equal(as.numeric(logLik(f)), f$metrics$ll)
  expect_equal(attr(logLik(f), "df"), f$metrics$n_params)
  expect_equal(AIC(f), f$metrics$aic)
  expect_equal(BIC(f), f$metrics$bic)
  expect_equal(attr(logLik(f), "nobs"), n)

  w <- runif(n, .5, 2)
  fw <- fit_mixture(B, n_classes = 2, measurement = "binary", n_init = 2,
                    weights = w, random_state = 1, n_cores = 1,
                    standard_errors = FALSE)
  expect_equal(BIC(fw), fw$metrics$bic)

  Bt <- matrix(rbinom(n * 8, 1, c(.2, .8)[z]), n, 8)
  l <- fit_lta(Bt, measurement = "binary", n_statuses = 2, times = 2, n_init = 2, random_state = 1,
               n_cores = 1, standard_errors = FALSE)
  expect_equal(as.numeric(logLik(l)), l$metrics$ll)
  expect_equal(AIC(l), l$metrics$aic)
  expect_equal(BIC(l), l$metrics$bic)
})

test_that("coef/vcov/confint on a fit without class predictors say where to look", {
  set.seed(4)
  B <- matrix(rbinom(200 * 4, 1, .5), 200, 4)
  f <- fit_mixture(B, n_classes = 2, measurement = "binary", n_init = 1,
                   random_state = 1, n_cores = 1, standard_errors = FALSE)
  expect_error(vcov(f), "no class predictors.*measurement_estimates")
  expect_error(confint(f), "no class predictors")
  expect_error(coef(f), "no class predictors")
})
