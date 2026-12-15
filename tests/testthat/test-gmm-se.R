# ==============================================================================
# Standard errors for growth mixture parameters (growth_estimates())
# ==============================================================================
#
# The oracle is the mixture-of-normals log-likelihood written out by hand on
# the reported scale and differentiated by stats::optimHess(), which shares
# nothing with the package's packing, scores or delta map.

.gmm_se_data <- function(n = 400, seed = 1) {
  set.seed(seed)
  cls   <- rbinom(n, 1, 0.5)
  icept <- ifelse(cls == 1, 3, 1) + rnorm(n, 0, 1)
  slope <- ifelse(cls == 1, 1.0, 0.2) + rnorm(n, 0, 0.4)
  outer(icept, rep(1, 4)) + outer(slope, 0:3) + matrix(rnorm(n * 4, 0, 0.7), n, 4)
}

test_that("growth_estimates() reproduces the inverse observed information", {
  y   <- .gmm_se_data()
  # The reference below is the likelihood alone, so the prior is switched
  # off; with it on, growth_estimates() adds the prior's curvature.
  fit <- suppressWarnings(fit_gmm(y, times = 4, n_classes = 2, n_init = 5,
                                  random_state = 1,
                                  bayes_constants = list(categorical = 0,
                                                         latent = 0,
                                                         variances = 0), family = "gaussian"))
  ge  <- growth_estimates(fit, se = "hessian")

  L  <- cbind(1, 0:3)
  ll <- function(th) {
    a  <- rbind(th[1:2], th[3:4])
    P  <- matrix(c(th[5], th[6], th[6], th[7]), 2)
    Th <- diag(th[8:11])
    p1 <- plogis(th[12])
    d  <- sapply(1:2, function(k)
      log(c(p1, 1 - p1)[k]) +
        mvtnorm_free_logdens(y, as.vector(L %*% a[k, ]), L %*% P %*% t(L) + Th))
    m <- apply(d, 1, max)
    sum(m + log(rowSums(exp(d - m))))
  }
  mvtnorm_free_logdens <- function(y, mu, S) {
    ch <- chol(S)
    z  <- backsolve(ch, t(y) - mu, transpose = TRUE)
    -sum(log(diag(ch))) - ncol(y) / 2 * log(2 * pi) - colSums(z^2) / 2
  }

  g  <- fit$growth
  th <- c(g$means[1, ], g$means[2, ], g$psi[[1]][c(1, 2, 4)],
          g$residual_variance[1, ], qlogis(fit$weights[1]))
  ref <- sqrt(diag(solve(-stats::optimHess(th, ll))))

  pick <- function(parameter, item, class)
    ge$se[ge$parameter == parameter & ge$item == item & ge$class == class]
  ours <- c(pick("growth_mean", "intercept", 1), pick("growth_mean", "linear", 1),
            pick("growth_mean", "intercept", 2), pick("growth_mean", "linear", 2),
            pick("growth_variance", "intercept", 1),
            pick("growth_covariance", "intercept with linear", 1),
            pick("growth_variance", "linear", 1),
            vapply(g$time_labels, function(t) pick("residual_variance", t, 1), 0),
            pick("class_logit", "log(p1/p2)", 1))
  expect_length(ours, 12L)
  expect_lt(max(abs(ours / ref - 1)), 2e-3)
})

test_that("the three estimators agree on a correctly specified model", {
  y   <- .gmm_se_data(n = 600, seed = 2)
  fit <- suppressWarnings(fit_gmm(y, times = 4, n_classes = 2, n_init = 5,
                                  random_state = 1, family = "gaussian"))
  r <- growth_estimates(fit)
  h <- growth_estimates(fit, se = "hessian")
  o <- growth_estimates(fit, se = "opg")
  expect_equal(r$estimate, h$estimate)
  expect_lt(max(abs(r$se / h$se - 1), na.rm = TRUE), 0.25)
  expect_lt(max(abs(o$se / h$se - 1), na.rm = TRUE), 0.25)
  expect_equal(r$z, r$estimate / r$se)
  V <- attr(r, "vcov")
  expect_equal(V, t(V))
  expect_equal(nrow(V), nrow(r))
  # The estimates are the ones measurement_summary() reports.
  ms <- suppressWarnings(utils::capture.output(m <- measurement_summary(fit)))
  expect_equal(r$estimate[seq_len(nrow(m))], m$estimate)
})

test_that("robust SEs under the variance prior do not depend on the residual variances' packing", {
  # A residual variance near zero is carried as itself rather than as a log
  # standard deviation (`theta_nat`). The same fit read both ways is the same
  # point of the same model, so every estimator must give the same answer;
  # the robust meat's prior term is taken on the precision scale for both.
  y   <- .gmm_se_data(n = 300)
  fit <- suppressWarnings(fit_gmm(y, times = 4, n_classes = 2, n_init = 3,
                                  random_state = 1, family = "gaussian"))
  expect_true(isTRUE(fit$mm$theta_prior))
  expect_false(isTRUE(fit$mm$theta_nat))
  nat <- fit
  nat$mm$theta_nat <- TRUE
  for (se in c("hessian", "robust")) {
    a <- growth_estimates(fit, se = se)
    b <- growth_estimates(nat, se = se)
    expect_equal(b$estimate, a$estimate)
    expect_lt(max(abs(b$se / a$se - 1), na.rm = TRUE), 1e-6)
  }
})

test_that("growth regressions and a free Psi get standard errors", {
  set.seed(3)
  n <- 500
  x <- rnorm(n)
  cls <- rbinom(n, 1, 0.5)
  icept <- ifelse(cls == 1, 3, 1) + 0.5 * x + rnorm(n, 0, 1)
  slope <- ifelse(cls == 1, 1.0, 0.2) + rnorm(n, 0, 0.4)
  y <- outer(icept, rep(1, 4)) + outer(slope, 0:3) + matrix(rnorm(n * 4, 0, 0.7), n, 4)
  fit <- suppressWarnings(fit_gmm(y, times = 4, n_classes = 2, psi = "free",
                                  growth_predictors = data.frame(x = x),
                                  n_init = 5, random_state = 1, family = "gaussian"))
  ge <- growth_estimates(fit)
  reg <- ge[ge$parameter == "growth_regression", ]
  expect_true(nrow(reg) > 0L)
  expect_true(all(is.finite(ge$se)))
  b <- reg$estimate[reg$item == "intercept ON x"][1]
  s <- reg$se[reg$item == "intercept ON x"][1]
  expect_lt(abs(b - 0.5), 4 * s)
})

test_that("growth_estimates() reproduces the information of a class-specific-variance LCGA", {
  set.seed(4)
  n   <- 400
  cls <- rbinom(n, 1, 0.4)
  y   <- outer(ifelse(cls == 1, 3, 1), rep(1, 4)) +
    outer(ifelse(cls == 1, 0.5, 0.1), 0:3) + matrix(rnorm(n * 4, 0, 0.6), n, 4)
  # Without the priors the estimate is a stationary point of the likelihood, so
  # the information does not depend on whether a variance or its log is used.
  # One residual variance per class, constant over occasions (0.8-A15: the
  # model fit_lcga(family = "gaussian") used to fit).
  fit <- suppressWarnings(fit_gmm(y, times = 4, n_classes = 2, family = "gaussian",
                                  random_effects = "none", residual = "constant",
                                  residual_equal = FALSE,
                                  bayes_constants = list(latent = 0, variances = 0),
                                  n_init = 5, random_state = 1))
  ge  <- growth_estimates(fit, se = "hessian")

  L  <- cbind(1, 0:3)
  ll <- function(th) {
    p1 <- plogis(th[7])
    d  <- sapply(1:2, function(k) {
      mu <- as.vector(L %*% th[2 * k - (1:0)])
      log(c(p1, 1 - p1)[k]) +
        rowSums(stats::dnorm(y, rep(mu, each = n), sqrt(th[4 + k]), log = TRUE))
    })
    m <- apply(d, 1, max)
    sum(m + log(rowSums(exp(d - m))))
  }
  B  <- fit$growth$means
  th <- c(B[1, ], B[2, ], fit$growth$residual_variance[, 1],
          qlogis(fit$weights[1]))
  ref <- sqrt(diag(solve(-stats::optimHess(th, ll))))

  pick <- function(parameter, item, class)
    ge$se[ge$parameter == parameter & ge$item == item & ge$class == class]
  ours <- c(pick("growth_mean", "intercept", 1), pick("growth_mean", "linear", 1),
            pick("growth_mean", "intercept", 2), pick("growth_mean", "linear", 2),
            pick("residual_variance", "T1", 1),
            pick("residual_variance", "T1", 2),
            pick("class_logit", "log(p1/p2)", 1))
  expect_length(ours, 7L)
  expect_lt(max(abs(ours / ref - 1)), 2e-3)
})

test_that("a binary LCGA gets standard errors on the reported scale", {
  set.seed(5)
  n   <- 400
  cls <- rbinom(n, 1, 0.5)
  eta <- outer(ifelse(cls == 1, 0, -0.8), rep(1, 4)) +
    outer(ifelse(cls == 1, 1.1, -0.1), 0:3)
  y   <- matrix(rbinom(n * 4, 1, plogis(eta)), n, 4)
  fit <- suppressWarnings(fit_lcga(y, times = 4, n_classes = 2, n_init = 5,
                                   random_state = 1, family = "binomial"))
  ge  <- growth_estimates(fit)
  expect_true(all(is.finite(ge$se)))
  expect_false("residual_variance" %in% ge$parameter)
  ms <- suppressWarnings(utils::capture.output(m <- measurement_summary(fit)))
  expect_equal(ge$estimate[seq_len(nrow(m))], m$estimate)
})

test_that("a single-class growth model gets standard errors and no class logits", {
  # In a normal model the mean and covariance blocks of the information are
  # orthogonal, so with complete data the growth means have the GLS
  # covariance (L' Sigma^-1 L)^-1 / n at the fitted Sigma.
  y   <- .gmm_se_data()
  fit <- fit_gmm(y, times = 4, n_classes = 1, n_init = 1, random_state = 1, family = "gaussian")
  ge  <- growth_estimates(fit, se = "hessian")
  expect_false("class_logit" %in% ge$parameter)
  L <- cbind(1, 0:3)
  S <- L %*% fit$growth$psi[[1]] %*% t(L) + diag(fit$growth$residual_variance[1, ])
  V <- solve(t(L) %*% solve(S) %*% L) / nrow(y)
  expect_equal(ge$se[ge$parameter == "growth_mean"], sqrt(diag(V)), tolerance = 1e-4)
})

test_that("one-step predictors and a categorical outcome are reported with SEs", {
  set.seed(6)
  n   <- 400
  x   <- rnorm(n)
  cls <- ifelse(runif(n) < plogis(0.4 + 0.8 * x), 1, 2)
  y   <- outer(ifelse(cls == 1, 3, 1) + rnorm(n, 0, 0.5), rep(1, 4)) +
    outer(ifelse(cls == 1, 0.8, 0.1), 0:3) + matrix(rnorm(n * 4, 0, 0.6), n, 4)
  fp <- suppressWarnings(fit_gmm(y, times = 4, n_classes = 2, n_init = 5,
                                 random_state = 1, n_steps = 1,
                                 predictors = data.frame(x = x), family = "gaussian"))
  ge <- growth_estimates(fp)
  cr <- ge[ge$parameter == "class_regression", ]
  expect_equal(cr$item, c("Intercept", "x"))
  expect_false("class_logit" %in% ge$parameter)
  B <- fp$sm$parameters$beta
  expect_equal(cr$estimate, B[1, ] - B[2, ], ignore_attr = TRUE)
  expect_true(all(is.finite(cr$se)))
  # The slope is the generating one's sign, whichever class is listed first.
  k1 <- which.max(fp$growth$means[, 1])
  expect_lt(abs(cr$estimate[2] * (if (k1 == 1) 1 else -1) - 0.8), 4 * cr$se[2])
  w <- wald_test(fp, list(c("class_regression[x, 1]" = 1)))
  expect_equal(w$Wald_Chi2, (cr$estimate[2] / cr$se[2])^2, tolerance = 1e-8)

  z  <- rbinom(n, 1, ifelse(cls == 1, 0.7, 0.2))
  fo <- suppressWarnings(fit_gmm(y, times = 4, n_classes = 2, n_init = 5,
                                 random_state = 1, n_steps = 1, outcome = z,
                                 outcome_type = "categorical", family = "gaussian"))
  ge <- growth_estimates(fo)
  ol <- ge[ge$parameter == "outcome_logit", ]
  expect_equal(ol$item, c("outcome=2", "outcome=2"))
  expect_equal(ol$estimate, as.vector(fo$sm$parameters$beta_pooled[1, 1:2]))
  expect_true(all(is.finite(ol$se)))
  expect_true("class_logit" %in% ge$parameter)
  w <- wald_test(fo, list(c("outcome_logit[outcome=2, 1]", "outcome_logit[outcome=2, 2]")))
  expect_gt(w$Wald_Chi2, 10)
})

test_that("growth_estimates() refuses a fit that is not a growth model", {
  expect_error(growth_estimates(list()), "fit_gmm")
})

test_that("a runaway binomial trajectory class is held and the others keep their SEs", {
  # Class 3 answers 0 at the first two occasions and 1 at the last two, so its
  # linear log-odds run off along a ridge with the prior off. Only its third
  # occasion is informative, which identifies one coefficient: its slope is
  # held (SE NA), its intercept and every other class keep a finite SE, and
  # there is no warning.
  set.seed(11)
  n  <- 300
  cl <- sample(3, n, TRUE, c(.4, .35, .25))
  p  <- rbind(plogis(-2 + 0.3 * 0:3), plogis(1.5 + 0.2 * 0:3), c(0, 0, 1, 1))
  y  <- matrix(rbinom(n * 4, 1, p[cl, ]), n)
  fit <- fit_lcga(y, times = 4, n_classes = 3, family = "binomial", n_init = 10,
                  random_state = 1,
                  bayes_constants = list(categorical = 0, latent = 0))
  run <- which(abs(fit$mm$parameters$coefs[, 1]) > 30)
  expect_length(run, 1L)
  ge <- expect_no_warning(growth_estimates(fit, se = "hessian"))
  g  <- ge[ge$parameter == "growth_mean", ]
  expect_true(is.na(g$se[g$class == run & g$item == "linear"]))
  expect_true(is.finite(g$se[g$class == run & g$item == "intercept"]))
  expect_true(all(is.finite(g$se[g$class != run])))
})
