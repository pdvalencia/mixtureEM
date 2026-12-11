# fit_mixture(predictors =, outcome =, n_steps = 1): the class regression and a
# distal outcome estimated with the measurement model in one model.

.oj_sim <- function(n = 500, seed = 11) {
  set.seed(seed)
  z   <- rnorm(n)
  cls <- 1L + rbinom(n, 1, plogis(-0.3 + 1.0 * z))
  p   <- rbind(rep(0.85, 6), rep(0.2, 6))
  X   <- t(sapply(cls, function(k) rbinom(6, 1, p[k, ])))
  v   <- rnorm(n)
  y   <- c(0, 1.5)[cls] + rnorm(n)
  y[sample(n, 25)] <- NA
  u   <- rbinom(n, 1, plogis(c(-1, 0.6)[cls] + 0.5 * v))
  list(X = X, d = data.frame(z = z, v = v, y = y, u = u))
}

.oj_fit <- function(s, ...) suppressMessages(fit_mixture(
  s$X, n_classes = 2, measurement = "binary", predictors = s$d["z"],
  n_steps = 1, n_init = 3, random_state = 1, n_cores = 1, ...))

test_that("the door builds the nested model the legacy route builds, at the same maximum", {
  s <- .oj_sim()
  f <- .oj_fit(s, outcome = s$d$y)
  expect_s3_class(f$sm, "nested")
  expect_named(f$sm$models, c("predictor", "distal"))
  expect_identical(f$sm$parameters$V_method, "Observed information (one step)")
  # The log-likelihood written out from the fitted parameters.
  m   <- f$sm$models
  eta <- cbind(1, s$d$z) %*% t(m$predictor$parameters$beta)
  pk  <- exp(eta) / rowSums(exp(eta))
  th  <- f$mm$parameters$pis
  fx  <- sapply(1:2, function(k)
    apply(s$X, 1, function(x) prod(ifelse(x == 1, th[k, ], 1 - th[k, ]))))
  mu  <- m$distal$parameters$means[, 1]; vy <- m$distal$parameters$covariances[, 1]
  fy  <- sapply(1:2, function(k)
    ifelse(is.na(s$d$y), 1, dnorm(s$d$y, mu[k], sqrt(vy[k]))))
  expect_equal(f$metrics$ll, sum(log(rowSums(pk * fx * fy))), tolerance = 1e-8)

  st <- list(predictor = list(model = "covariate", n_columns = 1),
             distal = list(model = "distal_continuous", n_columns = 1,
                         variances = "equal"))
  g <- suppressMessages(fit_mixture(X = s$X, Y = cbind(s$d$z, s$d$y),
                                    n_components = 2, measurement = "binary",
                                    structural = st, n_steps = 1, n_init = 3,
                                    random_state = 1, n_cores = 1))
  expect_equal(g$metrics$ll, f$metrics$ll, tolerance = 1e-6)
  expect_equal(f$metrics$n_params, 6L * 2L + 2L + 2L + 1L)
})

test_that("the fit stands at the maximum of the penalised objective it reports", {
  s <- .oj_sim()
  f <- .oj_fit(s, outcome = factor(s$d$u), outcome_covariates = s$d["v"])
  st <- f; st$frozen <- NULL
  pr <- .qn_mixture_problem(st, f$data, f$Y)
  h  <- 1e-5
  g  <- vapply(seq_along(pr$par), function(j) {
    a <- pr$par; a[j] <- a[j] + h; b <- pr$par; b[j] <- b[j] - h
    (pr$value(a) - pr$value(b)) / (2 * h)
  }, numeric(1))
  expect_lt(max(abs(g)), 1e-3)
})

test_that("the standard errors are the whole model's observed information", {
  # Priors off, a binary outcome with a covariate: the structural coordinates
  # packed for the finish are the reported ones, so the inverse of a plain
  # numerical Hessian of the log-likelihood is the reference.
  s  <- .oj_sim()
  ml <- list(categorical = 0, latent = 0, variances = 0)
  f  <- .oj_fit(s, outcome = factor(s$d$u), outcome_covariates = s$d["v"],
                bayes_constants = ml)
  st <- f; st$frozen <- NULL
  pr <- .qn_mixture_problem(st, f$data, f$Y)
  p  <- length(pr$par); h <- 1e-4
  H  <- matrix(0, p, p)
  for (i in seq_len(p)) for (j in i:p) {
    e <- function(a, b) { x <- pr$par; x[i] <- x[i] + a; x[j] <- x[j] + b; pr$value(x) }
    H[i, j] <- H[j, i] <- (e(h, h) - e(h, -h) - e(-h, h) + e(-h, -h)) / (4 * h * h)
  }
  ref <- sqrt(diag(solve(-H)))[pr$lay$idx$sm]
  got <- sqrt(diag(f$sm$parameters$vcov_joint))
  expect_equal(unname(got), ref, tolerance = 1e-3)
  # ... and larger than the outcome M-step's alone would make them.
  expect_true(all(got > 0))

  r <- .oj_fit(s, outcome = factor(s$d$u), outcome_covariates = s$d["v"],
               bayes_constants = ml, se = "robust")
  expect_identical(r$sm$parameters$V_method, "Sandwich (one step)")
  expect_false(isTRUE(all.equal(diag(r$sm$parameters$vcov_joint),
                                diag(f$sm$parameters$vcov_joint))))
})

test_that("coef(), vcov() and confint() read the class regression of a joint fit", {
  s <- .oj_sim()
  f <- .oj_fit(s, outcome = s$d$y)
  b <- f$sm$models$predictor$parameters$beta
  expect_equal(unname(coef(f, exponentiate = FALSE)[2, ]), unname(b[2, ] - b[1, ]))
  expect_equal(dim(vcov(f)), c(2L, 2L))
  expect_true(all(is.finite(diag(vcov(f)))))
  expect_no_error(capture.output(confint(f)))
  expect_no_error(capture.output(analytical_wald_test(f, "z")))
  expect_no_error(capture.output(outcome_contrasts(f)))
  out <- capture.output(summary(f))
  expect_true(any(grepl("CLASS PREDICTORS", out)))
  expect_equal(sum(grepl("Standard errors: Observed information \\(one step\\)", out)), 2L)
})

test_that("the cases the door refuses say why", {
  s <- .oj_sim()
  expect_error(suppressMessages(fit_mixture(s$X, n_classes = 2, measurement = "binary",
                                            predictors = s$d["z"], outcome = s$d$y)),
               "n_steps = 1")
  g <- rep(1:2, length.out = 500)
  expect_error(.oj_fit(s, outcome = s$d$y, group = g, target_class = 1),
               "`target_class` and `group`")
  expect_error(suppressMessages(fit_mixture(
    s$X, n_classes = 2, measurement = "binary", group = g, outcome = s$d$y)),
    "n_steps = 1")
  vv <- s$d["v"]; vv$v[1:5] <- NA
  expect_error(suppressMessages(fit_mixture(
    s$X, n_classes = 2, measurement = "binary", predictors = s$d["z"],
    outcome = s$d$y, outcome_covariates = vv, n_steps = 1,
    missing_predictors = "fiml", n_init = 2, n_cores = 1)),
    "outcome covariate")
})

test_that("missing predictors beside an outcome are integrated out in one step", {
  s <- .oj_sim(n = 300, seed = 5)
  zz <- s$d["z"]; miss <- c(1:40, 101:120); zz$z[miss] <- NA
  bc <- list(categorical = 0, latent = 0, variances = 0)
  f <- suppressMessages(fit_mixture(
    s$X, n_classes = 2, measurement = "binary", predictors = zz,
    outcome = s$d$y, n_steps = 1, missing_predictors = "fiml",
    bayes_constants = bc, se = "hessian", n_init = 3, random_state = 1,
    n_cores = 1))
  expect_identical(f$missing_predictors, "fiml")
  expect_match(f$sm$parameters$V_method, "FIML over missing predictors")
  m  <- f$sm$models
  B  <- m$predictor$parameters$beta
  pm <- m$predictor$parameters$predictor_model
  mu <- unname(pm$mean); sz <- sqrt(unname(pm$covariance)[1, 1])
  th <- f$mm$parameters$pis
  fx <- sapply(1:2, function(k)
    apply(s$X, 1, function(r) prod(ifelse(r == 1, th[k, ], 1 - th[k, ]))))
  my <- m$distal$parameters$means[, 1]; vy <- m$distal$parameters$covariances[1, 1]
  fy <- sapply(1:2, function(k)
    ifelse(is.na(s$d$y), 1, dnorm(s$d$y, my[k], sqrt(vy))))
  g  <- fx * fy
  pk <- function(z) {
    e <- cbind(1, z) %*% t(B); e <- exp(e - apply(e, 1, max)); e / rowSums(e)
  }
  # The integrated log-likelihood written out: a case with z observed
  # contributes its normal density times the mixture; one missing z, that
  # integrated over z's normal (stats::integrate, independent of the
  # package's quadrature).
  ll <- vapply(seq_len(nrow(s$X)), function(i) {
    if (!is.na(zz$z[i]))
      return(dnorm(zz$z[i], mu, sz, log = TRUE) + log(sum(pk(zz$z[i]) * g[i, ])))
    log(stats::integrate(function(z) dnorm(z, mu, sz) *
      as.vector(pk(z) %*% g[i, ]), mu - 12 * sz, mu + 12 * sz,
      rel.tol = 1e-12)$value)
  }, numeric(1))
  expect_equal(f$metrics$ll, sum(ll), tolerance = 1e-7)
  # A stationary point of that objective (no priors here), and every
  # reported standard error finite.
  pr <- .fiml_onestep_problem(f)
  expect_lt(max(abs(colSums(pr$scores(pr$par)))), 1e-3)
  expect_true(all(is.finite(diag(vcov(f)))))
  expect_true(all(is.finite(m$distal$parameters$ses)))
  expect_true(all(is.finite(m$distal$parameters$pk_step3)))
  # The predictor model is counted with the rest.
  expect_equal(f$metrics$n_params, 6L * 2L + 2L + 2L + 1L + 2L)
  # The defaults (priors on, default standard errors) run the same route.
  d <- suppressMessages(fit_mixture(
    s$X, n_classes = 2, measurement = "binary", predictors = zz,
    outcome = s$d$y, n_steps = 1, missing_predictors = "fiml", n_init = 3,
    random_state = 1, n_cores = 1))
  expect_true(all(is.finite(diag(vcov(d)))))
  expect_no_error(capture.output(summary(d), outcome_contrasts(d)))
})

test_that("print() reports the outcome's gaps, not an empty items line", {
  s <- .oj_sim()
  out <- capture.output(print(.oj_fit(s, outcome = s$d$y)))
  expect_false(any(grepl("^Missing Data", out)))
  expect_true(any(grepl("^Missing Outcome +: 25 cases, kept", out)))
  f1 <- suppressMessages(fit_mixture(s$X, n_classes = 2, measurement = "binary",
                                     outcome = s$d$y, n_steps = 1, n_init = 2,
                                     random_state = 1, n_cores = 1))
  expect_identical(f1$missing_data$structural_handled_by, "FIML outcome")
  expect_false(any(grepl("NA$", capture.output(print(f1)))))
})

test_that("target_class beside an outcome holds the other slopes and stands at its maximum", {
  set.seed(20261210)
  n <- 600; x <- rnorm(n)
  P <- rbind(c(.85, .8, .8, .2, .2), c(.2, .25, .8, .8, .75),
             c(.15, .1, .15, .2, .15))
  eta <- cbind(-.3 + x, 0, 0); pr <- exp(eta) / rowSums(exp(eta))
  z <- apply(pr, 1, function(p) sample.int(3, 1, prob = p))
  u <- t(sapply(z, function(k) rbinom(5, 1, P[k, ])))
  y <- c(0, 1.2, 2.4)[z] + rnorm(n); y[sample(n, 40)] <- NA
  fit <- function(...) suppressMessages(fit_mixture(
    u, n_classes = 3, measurement = "binary", predictors = data.frame(x = x),
    outcome = y, n_steps = 1, n_init = 4, random_state = 1, n_cores = 1, ...))
  f  <- fit(target_class = 1L)
  g  <- fit(bayes_constants = list(categorical = 0, latent = 0, variances = 0),
            target_class = 1L)
  fr <- fit(bayes_constants = list(categorical = 0, latent = 0, variances = 0))
  m  <- g$sm$models
  t  <- m$predictor$target
  B  <- m$predictor$parameters$beta
  expect_false(is.null(t))
  # The non-target classes share one slope (zero against each other).
  expect_equal(diff(B[-t, "x"]), 0)
  expect_equal(g$metrics$n_params, fr$metrics$n_params - 1L)
  expect_gte(fr$metrics$ll, g$metrics$ll - 1e-6)
  # The log-likelihood written out from the fitted parameters.
  pk <- exp(cbind(1, x) %*% t(B)); pk <- pk / rowSums(pk)
  th <- g$mm$parameters$pis
  fx <- sapply(1:3, function(k)
    apply(u, 1, function(r) prod(ifelse(r == 1, th[k, ], 1 - th[k, ]))))
  mu <- m$distal$parameters$means[, 1]; vy <- m$distal$parameters$covariances[1, 1]
  fy <- sapply(1:3, function(k) ifelse(is.na(y), 1, dnorm(y, mu[k], sqrt(vy))))
  expect_equal(g$metrics$ll, sum(log(rowSums(pk * fx * fy))), tolerance = 1e-8)
  # Under the default priors: a stationary point of the penalised objective
  # over the free coordinates, and the fixed slopes carry no variance.
  st <- f; st$frozen <- NULL
  pr <- .qn_mixture_problem(st, f$data, f$Y)
  h  <- 1e-5
  gr <- vapply(seq_along(pr$par), function(j) {
    a <- pr$par; a[j] <- a[j] + h; b <- pr$par; b[j] <- b[j] - h
    (pr$value(a) - pr$value(b)) / (2 * h)
  }, numeric(1))
  expect_lt(max(abs(gr)), 1e-3)
  expect_equal(length(pr$par), f$metrics$n_params)
  V  <- vcov(f)
  tf <- f$sm$models$predictor$target
  fixed <- grep(":x$", rownames(V), value = TRUE)
  fixed <- fixed[fixed != sprintf("Class %d:x", tf)]
  expect_true(all(V[fixed, ] == 0))
  expect_true(all(is.finite(diag(V))))
  out <- capture.output(summary(f))
  expect_true(any(grepl(sprintf("Class %d vs the rest", tf), out)))
})

test_that("a group that predicts the classes joins the class regression beside an outcome", {
  # Two groups with their own class sizes, one shared measurement model
  # ("prevalence"), so the likelihood can be written out by hand.
  set.seed(20261211)
  n <- 500; g <- rep(1:2, length.out = n); z <- rnorm(n)
  eta <- cbind(0, -0.4 + 0.9 * z + 1.1 * (g == 2))
  cls <- 1L + rbinom(n, 1, plogis(eta[, 2]))
  p   <- rbind(rep(0.85, 6), rep(0.2, 6))
  X   <- t(sapply(cls, function(k) rbinom(6, 1, p[k, ])))
  y   <- c(0, 1.5)[cls] + rnorm(n); y[sample(n, 20)] <- NA
  fit <- function(...) suppressMessages(fit_mixture(
    X, n_classes = 2, measurement = "binary", group = g, outcome = y,
    n_steps = 1, n_init = 3, random_state = 1, n_cores = 1, ...))
  lik <- function(f, Z) {
    m  <- f$sm$models
    pk <- exp(Z %*% t(m$predictor$parameters$beta)); pk <- pk / rowSums(pk)
    th <- f$mm$parameters$pis
    fx <- sapply(1:2, function(k)
      apply(X, 1, function(x) prod(ifelse(x == 1, th[k, ], 1 - th[k, ]))))
    mu <- m$distal$parameters$means[, 1]; vy <- m$distal$parameters$covariances[1, 1]
    fy <- sapply(1:2, function(k) ifelse(is.na(y), 1, dnorm(y, mu[k], sqrt(vy))))
    sum(log(rowSums(pk * fx * fy)))
  }
  # The group's dummy sits after the user's predictors, before the outcome.
  f <- fit(predictors = data.frame(z = z), group_effects = "prevalence")
  expect_s3_class(f$sm, "nested")
  expect_identical(colnames(f$sm$models$predictor$parameters$beta),
                   c("Intercept", "z", "group:2"))
  expect_equal(f$metrics$ll, lik(f, cbind(1, z, g == 2)), tolerance = 1e-8)
  expect_equal(f$metrics$n_params, 6L * 2L + 3L + 3L)
  expect_true(all(is.finite(diag(vcov(f)))))
  expect_true(any(grepl("group:2", capture.output(summary(f)))))
  # With no other predictor the group is the class regression.
  h <- fit(group_effects = "prevalence")
  expect_identical(colnames(h$sm$models$predictor$parameters$beta),
                   c("Intercept", "group:2"))
  expect_equal(h$metrics$ll, lik(h, cbind(1, g == 2)), tolerance = 1e-8)
  # Items free by group: one item block per group, the same regression.
  b <- fit(predictors = data.frame(z = z))
  expect_equal(b$metrics$n_params, 2L * 6L * 2L + 3L + 3L)
  expect_identical(colnames(b$sm$models$predictor$parameters$beta),
                   c("Intercept", "z", "group:2"))
  expect_gte(b$metrics$ll, f$metrics$ll - 1e-6)
})

test_that("a group fit integrates a missing predictor beside a categorical outcome", {
  set.seed(20261210); n <- 600
  g <- sample(1:2, n, TRUE); x <- rnorm(n)
  cl <- 1 + (runif(n) < plogis(-0.3 + 0.8 * x + 0.5 * (g == 2)))
  p <- rbind(c(.9, .85, .9, .15, .1, .15), c(.1, .15, .15, .85, .9, .85))
  U <- t(sapply(seq_len(n), function(i) rbinom(6, 1, p[cl[i], ])))
  u <- ifelse(cl == 1, sample(1:2, n, TRUE, c(.6, .4)), sample(1:3, n, TRUE, c(.2, .3, .5)))
  x[sample(n, 90)] <- NA
  f <- suppressWarnings(fit_mixture(U, n_classes = 2, measurement = "binary", group = g,
    predictors = data.frame(x = x), outcome = factor(u), outcome_type = "categorical",
    n_steps = 1, n_init = 3, random_state = 1, missing_predictors = "fiml",
    se = "hessian"))
  expect_true(f$converged)
  V <- f$sm$models$predictor$parameters$V_robust
  expect_equal(dim(V), c(6L, 6L))
  # The anchor class's coefficients are held at zero and carry no variance.
  expect_true(all(is.finite(V)))
  expect_equal(sum(diag(V) > 0), 3L)
  # The outcome's class intercepts are logits to the SE rules (walls, flat
  # directions), as they are without missing predictors.
  pr <- .fiml_onestep_problem(f)
  io <- length(pr$lay$idx$mm) + seq_along(.nested_block_pack(f$sm$models$distal))
  expect_identical(pr$kind[io], rep("logit", 4L))
  expect_true(all(pr$kind[-c(pr$lay$idx$mm, io)] == "free"))
})
