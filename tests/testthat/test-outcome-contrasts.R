# ==============================================================================
# outcome_contrasts() -- which classes differ on the distal outcome
# ==============================================================================
#
# The contrasts are only as good as the covariance they are formed from, and an
# indexing error there is silent: every number still looks plausible. What
# pins it down is that the joint Wald over the K-1 reference contrasts must
# reproduce the omnibus statistic the package already reports, which it can only
# do if the contrast matrix and the covariance agree about which entry is which
# class. That identity is asserted for both outcome types.

.sim_outcome_fit <- function(seed = 7, n = 400, outcome = c("continuous",
                                                            "categorical")) {
  outcome <- match.arg(outcome)
  set.seed(seed)
  z     <- rbinom(n, 1, 0.5)
  items <- matrix(rbinom(n * 5, 1, ifelse(z == 1, 0.85, 0.15)), nrow = n)
  y     <- if (outcome == "continuous") rnorm(n, mean = 10 + 3 * z)
           else factor(ifelse(runif(n) < ifelse(z == 1, 0.7, 0.2), "hi", "lo"))
  fit <- fit_mixture(items, n_classes = 3, measurement = "binary", n_init = 10)
  suppressMessages(add_outcome(fit, y))
}

# ------------------------------------------------------------------------------
# Continuous outcome
# ------------------------------------------------------------------------------

test_that("all pairs are reported once, as class minus reference", {
  fo <- .sim_outcome_fit()
  oc <- outcome_contrasts(fo)

  expect_s3_class(oc, "outcome_contrasts")
  expect_identical(nrow(oc), 3L)                       # choose(3, 2)
  expect_true(all(oc$class > oc$reference))
  expect_true(all(is.na(oc$category)))

  mu <- as.vector(.distal_submodel(fo$sm, "distal_continuous")$parameters$means)
  expect_equal(oc$estimate,
               c(mu[2] - mu[1], mu[3] - mu[1], mu[3] - mu[2]),
               tolerance = 1e-12)

  # Naming a reference flips the sign of the contrast it appears in.
  r2 <- outcome_contrasts(fo, ref = 2)
  expect_identical(nrow(r2), 2L)
  expect_true(all(r2$reference == 2L))
  expect_equal(r2$estimate[r2$class == 1L], -oc$estimate[oc$class == 2L],
               tolerance = 1e-12)
})

test_that("the standard error carries the covariance between the class means", {
  fo <- .sim_outcome_fit()
  S  <- .distal_submodel(fo$sm, "distal_continuous")$parameters$Sigma_mu
  oc <- outcome_contrasts(fo, ref = 1)

  expect_equal(oc$se[oc$class == 2L],
               sqrt(S[2, 2] + S[1, 1] - 2 * S[1, 2]), tolerance = 1e-12)

  # And is not the naive root-sum-of-squares, which is the mistake the function
  # exists to prevent. The two agree only when the covariance is zero.
  expect_false(isTRUE(all.equal(oc$se[oc$class == 2L],
                                sqrt(S[2, 2] + S[1, 1]))))
  expect_identical(attr(oc, "method"),
                   "sandwich covariance of the class means")

  # A two-step fit's covariance is the pseudo-ML one, and says so (0.8-8).
  set.seed(7)
  z  <- rbinom(400, 1, 0.5)
  it <- matrix(rbinom(400 * 5, 1, ifelse(z == 1, 0.85, 0.15)), nrow = 400)
  f2 <- suppressMessages(add_outcome(
    fit_mixture(it, n_classes = 2, measurement = "binary", n_init = 5,
                random_state = 1),
    rnorm(400, 10 + 3 * z), outcome_type = "continuous", steps = 2))
  expect_match(attr(outcome_contrasts(f2, ref = 1), "method"),
               "^two-step pseudo-ML|^step 2 observed")
})

test_that("the reference contrasts reproduce the omnibus Wald statistic", {
  fo <- .sim_outcome_fit()
  cs <- .distal_submodel(fo$sm, "distal_continuous")
  mu <- as.vector(cs$parameters$means)
  S  <- cs$parameters$Sigma_mu
  K  <- fo$n_components

  R    <- cbind(-1, diag(K - 1L))
  Wref <- as.numeric(t(R %*% mu) %*% solve(R %*% S %*% t(R)) %*% (R %*% mu))
  omni <- .wald_omnibus_means(mu, as.vector(cs$parameters$ses), K,
                              Sigma_mu = S)

  expect_equal(Wref, omni$stat, tolerance = 1e-8)
})

test_that("summary() prints and returns the contrasts for a continuous outcome", {
  fo  <- .sim_outcome_fit()
  out <- utils::capture.output(s <- summary(fo))

  expect_true(any(grepl("Pairwise class differences", out)))
  expect_true(any(grepl("Class 2 vs 1", out)))
  expect_s3_class(s$outcome$contrasts, "outcome_contrasts")
  expect_equal(s$outcome$contrasts$estimate, outcome_contrasts(fo)$estimate,
               tolerance = 1e-12)
})

# ------------------------------------------------------------------------------
# Categorical outcome
# ------------------------------------------------------------------------------

test_that("a categorical outcome contrasts log odds and reports odds ratios", {
  fo <- .sim_outcome_fit(seed = 8, n = 500, outcome = "categorical")
  oc <- outcome_contrasts(fo)

  expect_true(all(oc$category == 2L))          # one non-reference category
  expect_true(all(c("OR", "OR_lower", "OR_upper") %in% names(oc)))
  expect_equal(oc$OR, exp(oc$estimate), tolerance = 1e-12)

  # summary()'s own reference table is the same contrast, so the two must not
  # disagree; what outcome_contrasts() adds is the pair it never showed.
  s  <- summary(fo)
  r1 <- outcome_contrasts(fo, ref = 1)
  expect_equal(r1$estimate, s$outcome$odds_ratios$estimate, tolerance = 1e-12)
  expect_equal(r1$se,       s$outcome$odds_ratios$se,       tolerance = 1e-12)
  expect_true(any(oc$class == 3L & oc$reference == 2L))
})

test_that("the categorical reference contrasts reproduce their omnibus too", {
  fo <- .sim_outcome_fit(seed = 8, n = 500, outcome = "categorical")
  ps <- .distal_submodel(fo$sm, "distal_pooled")
  b  <- ps$parameters$beta_pooled
  K  <- fo$n_components
  L  <- ncol(b)
  Mm <- nrow(b)

  V <- pinv(-ps$parameters$hessian)
  R <- matrix(0, Mm * (K - 1L), Mm * L)
  r <- 1L
  for (m in seq_len(Mm)) for (k in setdiff(seq_len(K), 1L)) {
    R[r, (m - 1L) * L + k]  <-  1
    R[r, (m - 1L) * L + 1L] <- -1
    r <- r + 1L
  }
  rv <- R %*% as.vector(t(b))
  W  <- as.numeric(t(rv) %*% pinv(R %*% V %*% t(R)) %*% rv)

  omni <- .wald_omnibus_pooled(b, ps$parameters$hessian, K, L - K, 1L)
  expect_equal(W, omni$stat, tolerance = 1e-8)
})

test_that("summary() tests a categorical outcome's class probabilities equal", {
  fo <- .sim_outcome_fit(seed = 8, n = 500, outcome = "categorical")
  ps <- .distal_submodel(fo$sm, "distal_pooled")
  b  <- ps$parameters$beta_pooled          # binary outcome: one row, K logits
  K  <- fo$n_components
  V  <- pinv(-ps$parameters$hessian)
  p  <- stats::plogis(b[1, ])
  D  <- diag(p * (1 - p)); Vp <- D %*% V %*% D
  R  <- cbind(-1, diag(K - 1L))
  rv <- R %*% p
  W  <- drop(t(rv) %*% solve(R %*% Vp %*% t(R)) %*% rv)
  s  <- NULL
  utils::capture.output(s <- summary(fo))
  expect_equal(s$outcome$omnibus$chi2, W, tolerance = 1e-8)
  expect_equal(s$outcome$omnibus$df, K - 1L)
  expect_equal(s$outcome$omnibus_logit$chi2,
               .wald_omnibus_pooled(b, ps$parameters$hessian, K, 0L, 1L)$stat,
               tolerance = 1e-8)
  # Same null, different scale: the two statistics differ.
  expect_gt(abs(s$outcome$omnibus$chi2 - s$outcome$omnibus_logit$chi2), 1e-3)
})

# ------------------------------------------------------------------------------
# Arguments and refusals
# ------------------------------------------------------------------------------

test_that("the multiplicity adjustment is applied across the reported set", {
  fo <- .sim_outcome_fit()
  oc <- outcome_contrasts(fo, adjust = "holm")

  expect_true("p_adj" %in% names(oc))
  expect_equal(oc$p_adj, stats::p.adjust(oc$p, "holm"), tolerance = 1e-12)
  expect_true(all(oc$p_adj >= oc$p - 1e-12))
  expect_false("p_adj" %in% names(outcome_contrasts(fo)))

  bh <- outcome_contrasts(fo, adjust = "BH")
  expect_equal(bh$p_adj, stats::p.adjust(bh$p, "BH"), tolerance = 1e-12)
  expect_output(print(bh), "adjusted across 3 contrasts \\(BH\\)")
})

test_that("the confidence level widens the interval", {
  fo   <- .sim_outcome_fit()
  wide <- outcome_contrasts(fo, level = 0.99)
  narr <- outcome_contrasts(fo, level = 0.95)
  expect_true(all(wide$lower < narr$lower))
  expect_true(all(wide$upper > narr$upper))
})

test_that("a fit with no outcome, and a bad reference, are refused", {
  set.seed(9)
  X   <- matrix(rbinom(600, 1, 0.4), ncol = 3)
  fit <- fit_mixture(X, n_classes = 2, measurement = "binary", n_init = 2)

  expect_error(outcome_contrasts(fit), "No distal outcome")

  fo <- .sim_outcome_fit()
  expect_error(outcome_contrasts(fo, ref = 0), "between 1 and 3")
  expect_error(outcome_contrasts(fo, ref = 4), "between 1 and 3")
  expect_error(outcome_contrasts(fo, level = 1), "between 0 and 1")
})

test_that("class_specific slopes contrast; the separate-regressions engine refuses", {
  set.seed(10)
  n     <- 300
  z     <- rbinom(n, 1, 0.5)
  items <- matrix(rbinom(n * 5, 1, ifelse(z == 1, 0.85, 0.15)), nrow = n)
  y     <- rnorm(n, mean = 10 + 3 * z)
  cov1  <- rnorm(n)
  fit   <- fit_mixture(items, n_classes = 2, measurement = "binary", n_init = 5)
  # The public route fits the stacked model, so it contrasts exactly as the
  # same model with every covariate named does.
  fo    <- suppressMessages(add_outcome(fit, y, covariates = cbind(cov1 = cov1),
                                        slopes = "class_specific"))
  fn    <- suppressMessages(add_outcome(fit, y, covariates = cbind(cov1 = cov1),
                                        slopes = "cov1"))
  expect_equal(outcome_contrasts(fo, term = "cov1"),
               outcome_contrasts(fn, term = "cov1"))

  # The separate-regressions engine is still reachable by its descriptor, and
  # still refuses.
  fr <- suppressMessages(suppressWarnings(fit_mixture_internal(
    items, cbind(y = y, cov1 = cov1), n_components = 2,
    measurement = "binary", structural = "distal_continuous_regression",
    n_steps = 1, n_init = 2, random_state = 1)))
  expect_error(outcome_contrasts(fr), "no covariance between the classes")
  expect_error(outcome_contrasts(fr), "naming every covariate")
})

test_that("slope contrasts read the class-specific block of the joint covariance", {
  set.seed(11)
  n     <- 400
  z     <- rbinom(n, 1, 0.5)
  items <- matrix(rbinom(n * 5, 1, ifelse(z == 1, 0.85, 0.15)), nrow = n)
  x     <- rnorm(n)
  w     <- rnorm(n)
  y     <- 10 + 3 * z + (0.5 + 1.5 * z) * x + 0.3 * w + rnorm(n)
  fit   <- fit_mixture(items, n_classes = 2, measurement = "binary", n_init = 5)
  fo    <- suppressMessages(add_outcome(fit, y, covariates = data.frame(x = x, w = w),
                                        slopes = "x", correction = "BCH"))
  th <- fo$sm$parameters$beta_pooled[1, ]
  V  <- fo$sm$parameters$cov_theta
  ix <- match(c("x:Class1", "x:Class2"), names(th))

  cs <- outcome_contrasts(fo, term = "x")
  expect_equal(cs$estimate, unname(th[ix[2]] - th[ix[1]]))
  expect_equal(cs$se, sqrt(V[ix[1], ix[1]] + V[ix[2], ix[2]] - 2 * V[ix[1], ix[2]]))
  expect_match(attr(cs, "method"), "slopes on x")

  # term = NULL is still the intercept contrast.
  ci <- outcome_contrasts(fo)
  expect_equal(ci$estimate, unname(th[2] - th[1]))

  expect_error(outcome_contrasts(fo, term = "w"), "no class-specific slopes")
  expect_error(outcome_contrasts(fo, term = "w"), "Class-specific: x")
  f0 <- suppressMessages(add_outcome(fit, y))
  expect_error(outcome_contrasts(f0, term = "x"), "has none")
})

# ------------------------------------------------------------------------------
# Effect sizes: Cohen's d and LTB-omega
# ------------------------------------------------------------------------------

test_that("the effect sizes are the hand formulas, with delta-method SEs", {
  th <- c(0.2, 0.3, 0.5, 1, 2, 4, 1, 2, 3)
  pr <- .contrast_pairs(3)
  mu <- th[4:6]; v <- th[7:9]; p <- th[1:3]
  om <- sqrt(sum(p * (mu - sum(p * mu))^2))
  expect_equal(unname(.effect_size_values(th, 3, pr)),
               c((mu[pr$class] - mu[pr$reference]) /
                   sqrt((v[pr$class] + v[pr$reference]) / 2),
                 om, om / sqrt(sum(p * v) + om^2)), tolerance = 1e-12)
  # With only mu_2 uncertain, the SE of d(2 vs 1) is |dd/dmu_2| * sd(mu_2).
  V <- matrix(0, 9, 9); V[5, 5] <- 0.04
  es <- .distal_effect_sizes(th, V, 3, pr, 0.95)
  expect_equal(es$d_se[1], 0.2 / sqrt(1.5), tolerance = 1e-6)
  expect_equal(es$d_se[2], 0)
})

test_that("an ML step-3 outcome reports d and omega; BCH says it cannot", {
  set.seed(7)
  n <- 400; z <- rbinom(n, 1, 0.5)
  items <- matrix(rbinom(n * 5, 1, ifelse(z == 1, 0.85, 0.15)), nrow = n)
  y <- rnorm(n, mean = 10 + 3 * z)
  fit <- fit_mixture(items, n_classes = 2, measurement = "binary", n_init = 5)
  fm <- suppressWarnings(suppressMessages(add_outcome(fit, y, correction = "ML")))
  oc <- outcome_contrasts(fm, effect_size = TRUE)
  p  <- fm$sm$parameters
  expect_equal(oc$d, (p$means[2, 1] - p$means[1, 1]) /
                 sqrt(mean(p$covariances[, 1])), tolerance = 1e-8)
  expect_true(oc$d_se > 0 && oc$d_lower < oc$d && oc$d < oc$d_upper)
  om <- attr(oc, "omega")
  expect_true(om$standardized$estimate > 0.5 && om$standardized$se > 0)
  expect_equal(sum(p$pk_step3), 1)
  expect_output(print(oc), "Standardized LTB-omega")
  expect_null(attr(outcome_contrasts(fm), "omega"))
  # BCH: the sandwich of the weighted sizes, means and variances, its means
  # block the means' own covariance.
  fb <- suppressMessages(add_outcome(fit, y, correction = "BCH", se = "robust"))
  ob <- outcome_contrasts(fb, effect_size = TRUE)
  q  <- fb$sm$parameters
  expect_equal(ob$d, (q$means[2, 1] - q$means[1, 1]) /
                 sqrt(mean(q$covariances[, 1])), tolerance = 1e-8)
  expect_equal(q$V_pmv[3:4, 3:4], q$Sigma_mu, tolerance = 1e-10)
  expect_equal(sum(q$pk_step3), 1)
  expect_true(ob$d_se > 0)
})

test_that("BCH variances are the signed-weight maximum", {
  # With negative BCH weights an absolute-weight variance is not where the
  # weighted log-likelihood peaks; the signed one is. At the default priors
  # each class's variance also takes 1/K pseudo-cases at the outcome's
  # observed variance (divisor n).
  set.seed(8)
  n <- 300; z <- rbinom(n, 1, 0.5)
  items <- matrix(rbinom(n * 3, 1, ifelse(z == 1, 0.7, 0.3)), nrow = n)
  y <- rnorm(n, mean = 2 * z, sd = ifelse(z == 1, 1.5, 1))
  fit <- fit_mixture(items, n_classes = 2, measurement = "binary", n_init = 3,
                     random_state = 1)
  fb <- suppressMessages(add_outcome(fit, y, correction = "BCH",
                                     variances = "class_specific", se = "robust"))
  r <- exp(e_step(fit, fit$data, NULL)$log_resp)
  a <- .bch_weights(r, r, rep(1, n))
  expect_lt(min(a), 0)
  mu <- colSums(a * y) / colSums(a)
  s2 <- mean((y - mean(y))^2)
  v  <- (colSums(a * outer(y, mu, "-")^2) + s2 / 2) / (colSums(a) + 1 / 2)
  p  <- fb$sm$parameters
  expect_equal(sort(as.vector(p$covariances)), sort(v), tolerance = 1e-8)
})

test_that("a one-step growth outcome contrasts from the joint sandwich", {
  set.seed(2)
  n   <- 300
  cls <- rbinom(n, 1, 0.5)
  y   <- outer(ifelse(cls == 1, 3, 1) + rnorm(n, 0, 0.8), rep(1, 4)) +
    outer(ifelse(cls == 1, 1, 0.2), 0:3) + matrix(rnorm(n * 4, 0, 0.6), n, 4)
  dist <- rnorm(n, ifelse(cls == 1, 2, 0), 1)
  fit <- suppressWarnings(fit_gmm(y, times = 4, n_classes = 2, n_init = 3,
                                  random_state = 1, outcome = dist,
                                  outcome_type = "continuous", n_steps = 1, family = "gaussian"))
  ge <- growth_estimates(fit, se = "robust")
  im <- which(ge$parameter == "outcome_mean")
  V  <- attr(ge, "vcov")[im, im]
  oc <- outcome_contrasts(fit)
  expect_match(attr(oc, "method"), "one-step model")
  expect_equal(oc$estimate, ge$estimate[im[2]] - ge$estimate[im[1]])
  expect_equal(oc$se, sqrt(V[1, 1] + V[2, 2] - 2 * V[1, 2]))
})
