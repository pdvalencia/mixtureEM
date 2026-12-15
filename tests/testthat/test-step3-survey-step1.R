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

test_that("an LTA as step 1 of add_outcome() is measured by its own design sandwich", {
  # The duplication check above, with a latent transition model as step 1
  # and the outcome on the last status.
  set.seed(20261216)
  n <- 300; Tn <- 2
  s1 <- 1L + rbinom(n, 1, 0.45)
  s2 <- ifelse(runif(n) < 0.8, s1, 3L - s1)
  P  <- function(s) ifelse(rep(s, 4) == 1L, 0.8, 0.2)
  X  <- cbind(matrix(rbinom(n * 4, 1, P(s1)), n, 4),
              matrix(rbinom(n * 4, 1, P(s2)), n, 4))
  y  <- c(0, 1.2)[s2] + rnorm(n)
  fit_on <- function(X, cl) suppressWarnings(suppressMessages(fit_lta(
    X, n_statuses = 2, times = Tn, measurement = "binary", cluster = cl,
    smoothing = 0, bayes_constants = .s3s_zero, n_init = 5, random_state = 1)))
  one <- fit_on(X, seq_len(n))
  two <- fit_on(rbind(X, X), rep(seq_len(n), 2))
  out <- function(f, y) suppressWarnings(suppressMessages(add_outcome(
    f, y, correction = "ML", assignment = "modal", distal_on = "last")))
  a <- out(one, y); b <- out(two, c(y, y))
  expect_match(a$sm$parameters$V_method, "survey-linearized step 1")
  expect_equal(b$sm$parameters$means, a$sm$parameters$means, tolerance = 1e-6)
  expect_equal(b$sm$parameters$ses, a$sm$parameters$ses, tolerance = 5e-3)
  # A fit that does not carry its prior's curvature keeps the model-based
  # step-1 term, which the duplication halves.
  old <- one; old$se$prior_hessian <- NULL
  oldd <- two; oldd$se$prior_hessian <- NULL
  c1 <- out(old, y); c2 <- out(oldd, c(y, y))
  expect_match(c1$sm$parameters$V_method, "hessian step 1")
  expect_gt(max(abs(c2$sm$parameters$ses / a$sm$parameters$ses - 1)), 5e-3)
})

test_that("a two-step fit under a design measures both steps by their sandwiches", {
  # The duplication check for the two-step estimator: both its terms were
  # inverse information, so the corrected errors fell below even the
  # step-2-only sandwich (`se = "robust"`).
  d <- .s3s_sim()
  n <- nrow(d$X)
  one <- suppressMessages(fit_mixture(
    d$X, n_classes = 2, measurement = "binary", n_init = 5, random_state = 1,
    cluster = seq_len(n), bayes_constants = .s3s_zero))
  two <- suppressMessages(fit_mixture(
    rbind(d$X, d$X), n_classes = 2, measurement = "binary", n_init = 5,
    random_state = 1, cluster = rep(seq_len(n), 2),
    bayes_constants = .s3s_zero))
  cov2 <- function(f, Z, se = "corrected") suppressWarnings(suppressMessages(
    add_covariates(f, Z, n_steps = 2, se = se)))
  a <- cov2(one, d$Z); b <- cov2(two, rbind(d$Z, d$Z))
  expect_match(a$sm$parameters$V_method,
               "survey-linearized step 2, survey-linearized step 1")
  se <- function(f) sqrt(diag(f$sm$parameters$V_robust))
  expect_equal(se(b), se(a), tolerance = 5e-3)
  expect_true(all(se(a) >= se(cov2(one, d$Z, "robust")) - 1e-10))
  out2 <- function(f, y) suppressWarnings(suppressMessages(
    add_outcome(f, y, n_steps = 2, variances = "equal")))
  oa <- out2(one, d$y); ob <- out2(two, c(d$y, d$y))
  expect_equal(diag(ob$sm$parameters$Sigma_mu), diag(oa$sm$parameters$Sigma_mu),
               tolerance = 5e-3)
  # Without a design or weights the label, and so the estimator, is as before.
  plain <- suppressMessages(fit_mixture(
    d$X, n_classes = 2, measurement = "binary", n_init = 5, random_state = 1,
    bayes_constants = .s3s_zero))
  expect_match(cov2(plain, d$Z)$sm$parameters$V_method,
               "2018; hessian step 1)", fixed = TRUE)
})

test_that("continuous items with class-specific variances: both routes and the cross derivative", {
  # The duplication check with a continuous step 1 whose variances differ by
  # class, for the three-step and the two-step corrected errors; then the
  # two-step's cross derivative against a mixed second difference of the
  # joint log-likelihood, the piece the step-1 term is built from.
  set.seed(20261218)
  n   <- 300
  z   <- rnorm(n)
  cls <- 1L + rbinom(n, 1, plogis(-0.2 + 0.9 * z))
  X   <- rbind(c(0, 0, 0, 0), c(1.6, 1.2, 1.8, 1.0))[cls, ] +
    matrix(rnorm(n * 4), n) * c(1, 1.3)[cls]
  Z   <- data.frame(z = z)
  fit_on <- function(X, cl) suppressWarnings(suppressMessages(fit_mixture(
    X, n_classes = 2, measurement = "continuous", variances_equal = FALSE,
    n_init = 5, random_state = 1, cluster = cl, bayes_constants = .s3s_zero)))
  one <- fit_on(X, seq_len(n))
  two <- fit_on(rbind(X, X), rep(seq_len(n), 2))
  se <- function(f) sqrt(diag(f$sm$parameters$V_robust))
  cov3 <- function(f, Z) suppressWarnings(suppressMessages(
    add_covariates(f, Z, correction = "ML", assignment = "modal")))
  cov2 <- function(f, Z) suppressWarnings(suppressMessages(
    add_covariates(f, Z, n_steps = 2)))
  a3 <- cov3(one, Z); b3 <- cov3(two, rbind(Z, Z))
  a2 <- cov2(one, Z); b2 <- cov2(two, rbind(Z, Z))
  expect_match(a3$sm$parameters$V_method, "survey-linearized step 1")
  expect_match(a2$sm$parameters$V_method, "survey-linearized step 1")
  expect_equal(se(b3), se(a3), tolerance = 5e-3)
  expect_equal(se(b2), se(a2), tolerance = 5e-3)

  info <- .twostep_information(a2, X, Z, rep(1, n))
  th1 <- .step1_pack_mm(a2$mm); th2 <- .step1_pack_sm(a2$sm)
  ll <- function(v1, v2) sum(logsumexp(
    log_likelihood(.step1_unpack_mm(a2$mm, v1), X) +
      log_likelihood(.step1_unpack_sm(a2$sm, v2), Z), MARGIN = 1))
  h <- 1e-4
  for (i in c(1L, length(th1))) for (j in seq_along(th2)) {   # a mean, a log SD
    e1 <- replace(numeric(length(th1)), i, h)
    e2 <- replace(numeric(length(th2)), j, h)
    fd <- (ll(th1 + e1, th2 + e2) - ll(th1 + e1, th2 - e2) -
             ll(th1 - e1, th2 + e2) + ll(th1 - e1, th2 - e2)) / (4 * h^2)
    expect_lt(abs(info$H12[i, j] - fd), 1e-3 * max(1, abs(fd)))
  }
})

test_that("fit_lta(n_steps = 2) under a design measures both steps by their sandwiches", {
  set.seed(20261217)
  n <- 300
  x  <- rnorm(n)
  s1 <- 1L + rbinom(n, 1, plogis(-0.2 + 0.8 * x))
  s2 <- ifelse(runif(n) < 0.8, s1, 3L - s1)
  P  <- function(s) ifelse(rep(s, 4) == 1L, 0.8, 0.2)
  X  <- cbind(matrix(rbinom(n * 4, 1, P(s1)), n, 4),
              matrix(rbinom(n * 4, 1, P(s2)), n, 4))
  fit_on <- function(X, x, cl) suppressWarnings(suppressMessages(fit_lta(
    X, n_statuses = 2, times = 2, measurement = "binary", n_steps = 2,
    predictors_initial = data.frame(x = x), cluster = cl, smoothing = 0,
    bayes_constants = .s3s_zero, n_init = 5, random_state = 1)))
  a <- fit_on(X, x, seq_len(n))
  b <- fit_on(rbind(X, X), c(x, x), rep(seq_len(n), 2))
  expect_match(a$se$method, "survey-linearized step 2, survey-linearized step 1")
  i2 <- .lta_par_split(.lta_par_layout(a))$structural
  se <- function(f) sqrt(diag(f$se$vcov)[i2])
  expect_equal(se(b), se(a), tolerance = 5e-3)
})

.s3s_joint_sim <- function(n = 300, seed = 20261218) {
  set.seed(seed)
  x  <- rnorm(n)
  s1 <- 1L + rbinom(n, 1, plogis(-0.2 + 0.8 * x))
  s2 <- ifelse(runif(n) < 0.75, s1, 3L - s1)
  P  <- function(s) ifelse(rep(s, 4) == 1L, 0.8, 0.2)
  list(A = as.data.frame(matrix(rbinom(n * 4, 1, P(s1)), n, 4)),
       B = as.data.frame(matrix(rbinom(n * 4, 1, P(s2)), n, 4)), x = x)
}

.s3s_joint_pair <- function(...) {
  # The joint model fitted to the data and to every case duplicated inside
  # its own PSU, `...` its arguments; `x` names a covariate on both.
  d <- .s3s_joint_sim()
  n <- nrow(d$A)
  fit_on <- function(k) {
    dup <- function(v) if (is.data.frame(v)) v[rep(seq_len(n), k), , drop = FALSE]
                       else rep(v, k)
    a <- list(dup(d$A), dup(d$B), n_x = 2, n_y = 2, cluster = dup(seq_len(n)),
              smoothing = 0, bayes_constants = .s3s_zero, n_init = 5,
              random_state = 1, n_cores = 1, ...)
    for (nm in c("predictors_x", "predictors_y"))
      if (identical(a[[nm]], "x")) a[[nm]] <- data.frame(x = dup(d$x))
    suppressWarnings(suppressMessages(do.call(fit_joint_classes, a)))
  }
  list(one = fit_on(1), two = fit_on(2))
}

test_that("the joint model's two-step measures a transition-free step 1 by its design sandwich", {
  # Step 1 here is the occasions' separate LCAs, which report no variance of
  # their own; its share was the inverse information while the label said
  # survey-linearized.
  f <- .s3s_joint_pair(n_steps = 2, predictors_x = "x", predictors_y = "x")
  expect_match(f$one$se$method, "survey-linearized step 2, survey-linearized step 1")
  expect_true(f$one$se$design_based)
  expect_equal(f$two$loglik, 2 * f$one$loglik, tolerance = 1e-6)
  se <- function(g) sqrt(diag(g$se$vcov))
  expect_equal(se(f$two), se(f$one), tolerance = 5e-3)
})

test_that("the joint model without association measures both steps by their sandwiches", {
  # n_steps = 2 with a class regression on x only (the shared packing) and
  # the one-step fit: both were model-based under a design.
  se <- function(g) sqrt(diag(g$se$vcov))
  f <- .s3s_joint_pair(association = "none", n_steps = 2, predictors_x = "x")
  expect_match(f$one$se$method, "survey-linearized step 2, survey-linearized step 1")
  expect_true(f$one$se$design_based)
  expect_equal(se(f$two), se(f$one), tolerance = 5e-3)
  g <- .s3s_joint_pair(association = "none")
  expect_identical(g$one$se$method,
                   "Survey-linearized sandwich around the observed information")
  expect_equal(se(g$two), se(g$one), tolerance = 5e-3)
})

test_that("sampling weights alone: one-step transition fits report the weighted sandwich", {
  # Weights with no strata or clusters make every case its own sampling
  # unit, so the sandwich equals the survey-linearized one with one PSU per
  # case (at an unpenalised maximum the scores sum to zero and centring them
  # changes nothing).
  d <- .s3s_joint_sim()
  n <- nrow(d$A)
  set.seed(7)
  w <- runif(n, 0.4, 2.5)
  se <- function(g) sqrt(diag(g$se$vcov))
  lta_on <- function(...) suppressWarnings(suppressMessages(fit_lta(
    as.matrix(cbind(d$A, d$B)), n_statuses = 2, times = 2,
    measurement = "binary", weights = w, smoothing = 0,
    bayes_constants = .s3s_zero, n_init = 5, random_state = 1, ...)))
  a <- lta_on(); b <- lta_on(cluster = seq_len(n))
  expect_identical(a$se$method, "Robust sandwich around the observed information")
  expect_true(a$se$robust)
  expect_false(a$se$design_based)
  expect_equal(se(a), se(b), tolerance = 1e-4)
  expect_gt(max(abs(se(a) / sqrt(diag(a$se$vcov_model)) - 1)), 0.02)
  joint_on <- function(...) suppressWarnings(suppressMessages(fit_joint_classes(
    d$A, d$B, n_x = 2, n_y = 2, association = "none", weights = w,
    smoothing = 0, bayes_constants = .s3s_zero, n_init = 5, random_state = 1,
    n_cores = 1, ...)))
  g <- joint_on(); h <- joint_on(cluster = seq_len(n))
  expect_identical(g$se$method, "Robust sandwich around the observed information")
  expect_equal(se(g), se(h), tolerance = 1e-4)
  # Equal weights are no weights: the observed information, as before.
  e <- suppressWarnings(suppressMessages(fit_lta(
    as.matrix(cbind(d$A, d$B)), n_statuses = 2, times = 2,
    measurement = "binary", weights = rep(2, n), smoothing = 0,
    bayes_constants = .s3s_zero, n_init = 5, random_state = 1)))
  expect_identical(e$se$method, "Observed information")
})

test_that("FIML over a missing predictor measures step 1 by its design sandwich", {
  d <- .s3s_sim()
  n <- nrow(d$X)
  Z <- d$Z; Z$z[c(3, 50, 120)] <- NA
  fit_on <- function(k) suppressMessages(fit_mixture(
    d$X[rep(seq_len(n), k), ], n_classes = 2, measurement = "binary",
    n_init = 5, random_state = 1, cluster = rep(seq_len(n), k),
    bayes_constants = .s3s_zero))
  one <- fit_on(1); two <- fit_on(2)
  se <- function(f) sqrt(diag(f$sm$parameters$V_robust))
  for (steps in 2:3) {
    cov <- function(f, Z) suppressWarnings(suppressMessages(do.call(
      add_covariates, c(list(f, Z, n_steps = steps, missing_predictors = "fiml"),
                        if (steps == 3) list(correction = "ML", assignment = "modal")))))
    a <- cov(one, Z); b <- cov(two, rbind(Z, Z))
    expect_match(a$sm$parameters$V_method, "survey-linearized step 1")
    expect_equal(se(b), se(a), tolerance = 5e-3)
  }
})
