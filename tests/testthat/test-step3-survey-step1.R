# A three-step fit under a survey design: step 1's share of the corrected
# variance is step 1's own design sandwich, and a continuous outcome's ML
# step 3 sums its scores within the primary sampling units.

.s3s_sim <- function(n = 300, seed = 20261215, rho = 0.75) {
  set.seed(seed)
  z   <- rnorm(n)
  cls <- 1L + rbinom(n, 1, plogis(-0.3 + 0.9 * z))
  list(X = matrix(rbinom(n * 6, 1, ifelse(rep(cls, 6) == 1L, rho, 1 - rho)), n, 6),
       Z = data.frame(z = z),
       y = c(0, 1.2)[cls] + rnorm(n))
}

.s3s_zero <- list(categorical = 0, latent = 0, variances = 0)

test_that("duplicating every case inside its own PSU leaves corrected SEs unchanged", {
  # Two copies of a case in one PSU are one draw counted twice: the estimates
  # do not move, and neither should any design-based standard error. The
  # step-3 sandwich has always behaved so; step 1's share does too only when
  # it is measured by its design sandwich, since the inverse information
  # alone halves with the doubled data.
  d <- .s3s_sim()
  n <- nrow(d$X)
  one <- suppressMessages(fit_mixture(
    d$X, n_classes = 2, measurement = "binary", n_init = 5, random_state = 1,
    cluster = seq_len(n), bayes_constants = .s3s_zero))
  two <- suppressMessages(fit_mixture(
    rbind(d$X, d$X), n_classes = 2, measurement = "binary", n_init = 5,
    random_state = 1, cluster = rep(seq_len(n), 2),
    bayes_constants = .s3s_zero))
  a <- suppressMessages(add_covariates(one, d$Z, correction = "ML",
                                       assignment = "modal"))
  b <- suppressMessages(add_covariates(two, rbind(d$Z, d$Z), correction = "ML",
                                       assignment = "modal"))
  expect_match(a$sm$parameters$V_method, "survey-linearized step 1")
  expect_equal(b$sm$parameters$beta, a$sm$parameters$beta, tolerance = 1e-6)
  se <- function(f) sqrt(diag(f$sm$parameters$V_robust))
  expect_equal(se(b), se(a), tolerance = 5e-3)
  # And step 1's share is not negligible here, so the check has teeth.
  r <- suppressMessages(add_covariates(one, d$Z, correction = "ML",
                                       assignment = "modal", se = "robust"))
  expect_gt(max(se(a) / pmax(se(r), 1e-12)), 1.02)
})

test_that("without a design or weights the step-1 term is the inverse information", {
  d   <- .s3s_sim()
  fit <- suppressMessages(fit_mixture(
    d$X, n_classes = 2, measurement = "binary", predictors = d$Z,
    n_steps = 3, correction = "ML", n_init = 5, random_state = 1))
  expect_match(fit$sm$parameters$V_method, "robust step 3, hessian step 1")
  expect_null(.step1_design_vcov(fit, d$X, .step1_pack(fit), matrix(0, 1, 1),
                                 rep(1, nrow(d$X)), diag(1), NULL, NULL, FALSE))
})

test_that("a continuous outcome's ML step 3 sums its scores within PSUs", {
  # With every case its own PSU and one stratum the design meat is the plain
  # outer product times n / (n - 1) (the scores sum to zero at an unpenalised
  # maximum), so the robust variance is the undesigned one times that factor.
  d <- .s3s_sim()
  n <- nrow(d$X)
  f0 <- suppressMessages(fit_mixture(
    d$X, n_classes = 2, measurement = "binary", n_init = 5, random_state = 1,
    bayes_constants = .s3s_zero))
  f1 <- suppressMessages(fit_mixture(
    d$X, n_classes = 2, measurement = "binary", n_init = 5, random_state = 1,
    cluster = seq_len(n), bayes_constants = .s3s_zero))
  o0 <- suppressWarnings(suppressMessages(add_outcome(
    f0, d$y, correction = "ML", assignment = "modal", se = "robust")))
  o1 <- suppressWarnings(suppressMessages(add_outcome(
    f1, d$y, correction = "ML", assignment = "modal", se = "robust")))
  expect_match(o1$sm$parameters$V_method, "Survey-linearized")
  expect_equal(o1$sm$parameters$Sigma_mu,
               n / (n - 1) * o0$sm$parameters$Sigma_mu, tolerance = 1e-4)
})
