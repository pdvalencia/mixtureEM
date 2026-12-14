# add_covariates() / add_outcome(): stepwise analyses on a fitted model.
#
# The core contract is exact equivalence with the one-call fit_mixture()
# three-step path: given the same seed, running steps 2-3 on the stored
# step-1 solution must reproduce the same user-visible results without
# re-estimating the measurement model.

.sim_step3_data <- function(n = 250, seed = 42) {
  set.seed(seed)
  cl    <- rbinom(n, 1, 0.4)
  items <- sapply(1:5, function(j) rbinom(n, 1, ifelse(cl == 1, 0.8, 0.2)))
  colnames(items) <- paste0("item", 1:5)
  covs <- data.frame(
    age  = rnorm(n) + 0.8 * cl,
    sexo = factor(ifelse(rbinom(n, 1, stats::plogis(cl - 0.5)) == 1, "F", "M"))
  )
  bmi <- rnorm(n, 25 + 2 * cl)
  grp <- factor(ifelse(rbinom(n, 1, stats::plogis(0.6 * cl)) == 1, "a", "b"))
  list(items = items, covs = covs, bmi = bmi, grp = grp)
}

test_that("add_covariates reproduces the one-call 3-step ML fit exactly", {
  d <- .sim_step3_data()

  fitA <- suppressMessages(suppressWarnings(
    fit_mixture(d$items, n_classes = 2,
                measurement = "binary",
                predictors = d$covs,
                n_steps = 3, correction = "ML", n_init = 5, random_state = 9)))
  fit0 <- suppressMessages(suppressWarnings(
    fit_mixture(d$items, n_classes = 2,
                measurement = "binary",
                n_init = 5, random_state = 9)))
  fitB <- suppressMessages(add_covariates(fit0, d$covs))

  # Same solution, same class order.
  expect_equal(fitA$weights, fitB$weights, tolerance = 1e-10)
  expect_equal(fitA$step1_metrics$ll, fitB$step1_metrics$ll, tolerance = 1e-10)
  expect_equal(fitA$metrics$ll, fitB$metrics$ll, tolerance = 1e-8)

  # The raw beta parameterization may anchor a different class (the one-call
  # path applies the correction before class sorting), but every user-visible
  # quantity must match: odds ratios, and the full printed summary. The two
  # paths re-run the step-3 correction independently, so their linear algebra
  # is not guaranteed bit-identical across BLAS/LAPACK implementations; 1e-6
  # is tight enough to catch a real discrepancy while tolerating that noise.
  expect_equal(coef(fitA), coef(fitB), tolerance = 1e-6)

  # The summary is checked on the numbers it is built from, rather than on its
  # rendered text. Comparing the printed output byte for byte contradicted the
  # tolerance granted one line earlier: a difference far below 1e-6 still lands
  # on a rounding boundary every so often and flips a printed digit (0.614
  # against 0.613), which says nothing about whether the two paths agree.
  #
  # The tolerance is looser here than for coef() because the summary carries the
  # standard errors, and those come from inverting the step-3 information: the
  # inversion amplifies the BLAS-level difference between the two paths by
  # roughly an order of magnitude (observed ~5e-6 relative on macOS/aarch64).
  # 1e-4 still catches any discrepancy that would change a reported conclusion.
  sumA <- suppressMessages(capture.output(rowsA <- summary(fitA)))
  sumB <- suppressMessages(capture.output(rowsB <- summary(fitB)))
  expect_equal(rowsA, rowsB, tolerance = 1e-4)
  # The rendered summaries must still have the same shape and labels; only the
  # rounded digits are allowed to differ.
  expect_identical(length(sumA), length(sumB))
  expect_identical(gsub("[0-9]", "", sumA), gsub("[0-9]", "", sumB))

  # Term grouping for the omnibus Wald test survives the add path.
  expect_identical(fitA$sm$parameters$terms, fitB$sm$parameters$terms)

  # Metadata reflects the stepwise estimation.
  expect_identical(fitB$n_steps, 3L)
  expect_identical(fitB$correction, "ML")
})

test_that("add_outcome reproduces one-call BCH and ML outcome fits", {
  d <- .sim_step3_data()

  fit0 <- suppressMessages(suppressWarnings(
    fit_mixture(d$items, n_classes = 2,
                measurement = "binary",
                n_init = 5, random_state = 9)))

  # Continuous outcome, BCH (the auto default).
  fitC <- suppressMessages(suppressWarnings(
    fit_mixture(d$items, n_classes = 2,
                measurement = "binary",
                outcome = d$bmi,
                n_steps = 3, correction = "BCH", n_init = 5, random_state = 9)))
  fitD <- suppressMessages(add_outcome(fit0, d$bmi))
  expect_identical(fitD$correction, "BCH")
  expect_equal(fitC$sm$parameters$means, fitD$sm$parameters$means,
               tolerance = 1e-10)
  expect_identical(capture.output(suppressMessages(summary(fitC))),
                   capture.output(suppressMessages(summary(fitD))))

  # Categorical outcome, ML (the auto default).
  fitE <- suppressMessages(suppressWarnings(
    fit_mixture(d$items, n_classes = 2,
                measurement = "binary",
                outcome = d$grp,
                n_steps = 3, correction = "ML", n_init = 5, random_state = 9)))
  fitF <- suppressMessages(suppressWarnings(add_outcome(fit0, d$grp)))
  expect_identical(fitF$correction, "ML")
  expect_identical(capture.output(suppressMessages(summary(fitE))),
                   capture.output(suppressMessages(summary(fitF))))
})

test_that("a conditional fit can be reused: the structural model is replaced", {
  d <- .sim_step3_data()

  fit0  <- suppressMessages(suppressWarnings(
    fit_mixture(d$items, n_classes = 2,
                measurement = "binary",
                n_init = 5, random_state = 9)))
  fitB  <- suppressMessages(add_covariates(fit0, d$covs))

  # Reference: outcome added to the clean unconditional fit.
  fitD  <- suppressMessages(add_outcome(fit0, d$bmi))
  # Same outcome added to the conditional fit: must announce the replacement
  # and produce the same result (the ML correction contaminates $log_resp,
  # so this exercises the posterior-restoration path).
  expect_message(fitG <- suppressWarnings(add_outcome(fitB, d$bmi)),
                 "Replacing the existing structural model")
  expect_equal(fitD$sm$parameters$means, fitG$sm$parameters$means,
               tolerance = 1e-10)
  expect_equal(fitD$metrics$ll, fitG$metrics$ll, tolerance = 1e-8)
})

test_that("covariate rows are aligned with cases removed at fitting time", {
  d <- .sim_step3_data(n = 200)
  items <- d$items
  items[c(3, 117), ] <- NA   # two cases with no observed indicator

  fit0 <- suppressWarnings(suppressMessages(
    fit_mixture(items, n_classes = 2,
                measurement = "binary",
                n_init = 3, random_state = 5)))
  expect_identical(fit0$missing_data$n_empty_rows, 2L)

  # Full-length covariates: matching rows dropped, with a message.
  expect_message(
    fit_full <- suppressWarnings(add_covariates(fit0, d$covs,
                                                correction = "ML")),
    "matching rows")
  # Already-aligned covariates: accepted silently.
  covs_kept <- d$covs[-c(3, 117), , drop = FALSE]
  fit_kept  <- suppressMessages(suppressWarnings(
    add_covariates(fit0, covs_kept, correction = "ML")))
  expect_equal(coef(fit_full), coef(fit_kept), tolerance = 1e-10)

  # Factor term grouping survives the row subsetting.
  expect_true("sexo" %in% fit_full$sm$parameters$terms)

  # Any other length is an error that reports both counts.
  expect_error(add_covariates(fit0, d$covs[1:50, ]), "50 rows")
})

test_that("add_covariates and add_outcome reject unusable fits", {
  d <- .sim_step3_data(n = 150)

  # Not a fitted model.
  expect_error(add_covariates(list(), d$covs), "must be a fitted model")

  # LTA models have their own covariate interface.
  fake_lta <- structure(list(), class = "lta_model")
  expect_error(add_covariates(fake_lta, d$covs), "fit_lta")

  # One-step conditional fits cannot serve as a step-1 solution.
  fit1 <- suppressMessages(suppressWarnings(
    fit_mixture(d$items, n_classes = 2,
                measurement = "binary",
                predictors = d$covs,
                n_steps = 1, n_init = 3, random_state = 5)))
  expect_error(add_outcome(fit1, d$bmi), "one step")

  # A group-as-predictor fit takes the ML and BCH three-steps (FIML
  # predictors with ML) and the two-step, not an uncorrected step 3.
  fitg <- suppressMessages(suppressWarnings(
    fit_mixture(d$items, n_classes = 2,
                measurement = "binary",
                group = d$grp,
                group_effects = "prevalence", n_steps = 3, n_init = 3,
                random_state = 5)))
  expect_error(suppressMessages(add_covariates(fitg, d$covs, correction = "BCH",
                                               missing_predictors = "fiml")),
               "BCH weights")
  expect_error(suppressMessages(add_covariates(fitg, d$covs, correction = "none")),
               "table per group")

  # Missing structural data.
  fit0 <- suppressMessages(suppressWarnings(
    fit_mixture(d$items, n_classes = 2,
                measurement = "binary",
                n_init = 3, random_state = 5)))
  expect_error(add_covariates(fit0), "`predictors` is required")
  expect_error(add_outcome(fit0), "`outcome` is required")
})

test_that("the categorical Bayes constant bounds a distal logit on a separated class", {
  # A class in which nobody gives a response has no finite unpenalised logit for
  # it. The prior is what keeps the estimate on the scale; without it the
  # intercept simply runs off towards minus infinity.
  set.seed(3)
  K    <- 3L
  cls  <- rep(seq_len(K), length.out = 300)
  resp <- matrix(0, length(cls), K)
  resp[cbind(seq_along(cls), cls)] <- 1
  y    <- ifelse(cls == 1L, 1L, sample(1:2, length(cls), TRUE))
  Xd   <- matrix(y, ncol = 1)

  fit_alpha <- function(a) {
    st <- distal_categorical_model(K, max_iter = 5000, tol = 1e-10)
    st$bayes_constants <- list(latent = 1, categorical = a, poisson = 1,
                               variances = 1)
    st <- init_params(st, Xd, resp, random_state = 1)
    as.vector(m_step(st, Xd, resp)$parameters$beta_pooled)
  }

  b <- fit_alpha(1)
  expect_true(all(is.finite(b)))
  expect_lt(max(abs(b)), 25)

  # The constant reaches this engine in the same pseudo-observations form the
  # categorical measurement M-step uses, so it must reproduce that closed form:
  #   p_km = (n_km + (alpha/K) * q_m) / (n_k + alpha/K)
  prior_obs <- 1 / K
  closed    <- (as.vector(table(cls, y)[, 2]) + prior_obs * mean(y == 2)) /
    (as.vector(table(cls)) + prior_obs)
  expect_equal(exp(b) / (1 + exp(b)), closed, tolerance = 1e-8)

  # Switching it off recovers plain maximum likelihood, which on this data has
  # no finite maximiser for the separated class.
  expect_gt(abs(fit_alpha(0)[1]), abs(b[1]))
})

test_that("outcome takes one column, and says so when given more", {
  d <- .sim_step3_data(n = 150)
  two <- data.frame(bmi = d$bmi, other = rnorm(150))

  # The old failure was a coercion error naming doubles or xtfrm, which said
  # nothing about the cause.
  expect_error(
    suppressMessages(fit_mixture(d$items, n_classes = 2,
                                 measurement = "binary",
                                 outcome = two,
                                 n_init = 3, random_state = 5)),
    "single distal outcome")
  expect_error(
    suppressMessages(fit_mixture(d$items, n_classes = 2,
                                 measurement = "binary",
                                 outcome = as.matrix(two),
                                 n_init = 3, random_state = 5)),
    "single distal outcome")

  # A single column wrapped in a data frame is unambiguous: accepted, with the
  # column name kept as the outcome label.
  spec <- .build_outcome_spec(data.frame(bmi = d$bmi), NULL, "categorical",
                              "pooled", NULL)
  expect_identical(colnames(spec$Y), "bmi")
  expect_identical(ncol(spec$Y), 1L)
})

# The `data =` form is a way of naming columns and nothing else: it must land on
# the same numbers as extracting the columns by hand.

test_that("the formula form and the hand-extracted form agree exactly", {
  d  <- .sim_step3_data()
  df <- data.frame(d$covs, bmi = d$bmi)

  fit0 <- suppressMessages(suppressWarnings(
    fit_mixture(d$items, n_classes = 2,
                measurement = "binary",
                n_init = 5, random_state = 9)))

  covA <- suppressMessages(add_covariates(fit0, df[, c("age", "sexo")]))
  covB <- suppressMessages(add_covariates(fit0, ~ age + sexo, data = df))
  covC <- suppressMessages(add_covariates(fit0, c("age", "sexo"), data = df))
  expect_equal(coef(covA), coef(covB), tolerance = 1e-12)
  expect_equal(coef(covA), coef(covC), tolerance = 1e-12)
  expect_equal(covA$metrics$ll, covB$metrics$ll, tolerance = 1e-12)

  outA <- suppressMessages(add_outcome(fit0, df$bmi))
  outB <- suppressMessages(add_outcome(fit0, ~ bmi, data = df))
  expect_equal(outA$sm$parameters$means, outB$sm$parameters$means,
               tolerance = 1e-12)
  expect_equal(outA$metrics$ll, outB$metrics$ll, tolerance = 1e-12)
})

test_that("a column missing from `data` is named in the error", {
  d  <- .sim_step3_data()
  df <- data.frame(d$covs, bmi = d$bmi)
  fit0 <- suppressMessages(suppressWarnings(
    fit_mixture(d$items, n_classes = 2,
                measurement = "binary",
                n_init = 5, random_state = 9)))

  expect_error(add_covariates(fit0, ~ age + income, data = df), "income")
  expect_error(add_covariates(fit0, c("age", "income"), data = df), "income")
  expect_error(add_outcome(fit0, ~ weight, data = df), "weight")
  expect_error(add_outcome(fit0, ~ bmi), "`data` must be supplied")
})

test_that("add_outcome's formula must name exactly one outcome", {
  d  <- .sim_step3_data()
  df <- data.frame(d$covs, bmi = d$bmi)
  fit0 <- suppressMessages(suppressWarnings(
    fit_mixture(d$items, n_classes = 2,
                measurement = "binary",
                n_init = 5, random_state = 9)))

  expect_error(add_outcome(fit0, ~ bmi + age, data = df),
               "exactly one distal outcome")
})

test_that("a categorical outcome under a negative net weight stops at the logit bound", {
  # Class 2 carries a negative net weight on y = 1, as BCH weights can, so the
  # weighted log-likelihood has no finite maximum in that class's logit.
  set.seed(3)
  n <- 400
  z <- rnorm(n)
  y <- rbinom(n, 1, 0.3)
  r <- cbind(rep(1, n), ifelse(y == 1, -0.01, 1))
  m <- init_params(distal_pooled_model(2), cbind(y, z), r, random_state = 1)
  # Without the outcome's prior, whose pseudo-observations would enter the
  # score below.
  m$bayes_constants <- list(categorical = 0)
  t0 <- proc.time()[["elapsed"]]
  m <- m_step(m, cbind(y, z), r)
  expect_lt(proc.time()[["elapsed"]] - t0, 2)
  b <- m$parameters$beta_pooled
  expect_equal(b[1, 2], -15)
  # The other coefficients still reach their maximum given the bound: their
  # weighted score is zero there.
  p1 <- plogis(b[1, 1] + b[1, 3] * z)
  p2 <- plogis(b[1, 2] + b[1, 3] * z)
  g  <- c(sum(r[, 1] * (y - p1)),
          sum(r[, 1] * (y - p1) * z) + sum(r[, 2] * (y - p2) * z))
  expect_lt(max(abs(g)), 1e-3)
})

test_that("ML step 3 for a continuous outcome estimates the class sizes, under either variance", {
  # The textbook step 3 (Vermunt, 2010): modal assignment a_i, error matrix
  # C[k, s] = P(a = s | class k) from the step-1 posteriors, and an EM over the
  # class sizes, means and variances together. At the default priors the
  # sizes take 1/K pseudo-cases per class and each variance 1/K pseudo-cases
  # at the outcome's observed variance (divisor n); a shared variance takes 1.
  d    <- .sim_step3_data()
  fit0 <- suppressMessages(suppressWarnings(
    fit_mixture(d$items, n_classes = 2, measurement = "binary",
                n_init = 5, random_state = 9)))
  post <- exp(fit0$log_resp)
  hand <- function(equal) {
    K <- ncol(post); a <- max.col(post); y <- d$bmi; n <- length(y)
    s2 <- mean((y - mean(y))^2)
    C <- sweep(t(post) %*% diag(K)[a, ], 1, colSums(post), "/")
    pk <- rep(1 / K, K); mu <- c(24, 26); v <- rep(var(y), K)
    for (it in 1:4000) {
      f  <- sapply(1:K, function(k) pk[k] * C[k, a] * dnorm(y, mu[k], sqrt(v[k])))
      r  <- f / rowSums(f)
      pk <- (colSums(r) + 1 / K) / (n + 1); mu <- colSums(r * y) / colSums(r)
      ss <- colSums(r * outer(y, mu, "-")^2)
      v  <- if (equal) rep((sum(ss) + s2) / (n + 1), K) else
        (ss + s2 / K) / (colSums(r) + 1 / K)
    }
    list(mu = mu, v = v)
  }
  for (v in c("equal", "class_specific")) {
    fo <- suppressMessages(suppressWarnings(
      add_outcome(fit0, d$bmi, outcome_type = "continuous", correction = "ML",
                  assignment = "modal", variances = v)))
    h  <- hand(v == "equal")
    expect_equal(fo$sm$parameters$means[, 1], h$mu, tolerance = 1e-5)
    expect_equal(fo$sm$parameters$covariances[, 1], h$v, tolerance = 1e-4)
    expect_equal(n_parameters(fo$sm), if (v == "equal") 3L else 4L)
    # The step-3 covariance is attached, so the omnibus test uses it.
    expect_equal(dim(fo$sm$parameters$Sigma_mu), c(2L, 2L))
  }
})

test_that("ML step 3 for a categorical outcome estimates the class sizes", {
  # The same textbook step 3 for P(o | k): the class sizes are re-estimated
  # with the outcome probabilities, not held at the assigned shares. Priors off
  # so the hand EM is plain ML.
  d    <- .sim_step3_data()
  off  <- list(categorical = 0, latent = 0, variances = 0, poisson = 0)
  fit0 <- suppressMessages(suppressWarnings(
    fit_mixture(d$items, n_classes = 2, measurement = "binary",
                n_init = 5, random_state = 9, bayes_constants = off)))
  post <- exp(fit0$log_resp)
  K <- ncol(post); a <- max.col(post); o <- as.integer(d$grp == "b")
  C <- sweep(t(post) %*% diag(K)[a, ], 1, colSums(post), "/")
  pk <- tabulate(a, K) / length(a); p <- c(.3, .6)
  for (it in 1:4000) {
    f  <- sapply(1:K, function(k) pk[k] * C[k, a] * ifelse(o == 1, p[k], 1 - p[k]))
    r  <- f / rowSums(f)
    pk <- colMeans(r); p <- colSums(r * o) / colSums(r)
  }
  fo <- suppressMessages(suppressWarnings(
    add_outcome(fit0, d$grp, outcome_type = "categorical", correction = "ML",
                assignment = "modal")))
  expect_equal(as.vector(fo$sm$parameters$beta_pooled), stats::qlogis(p),
               tolerance = 1e-5)
  expect_equal(colMeans(exp(fo$log_resp)), pk, tolerance = 1e-5)
  # The held-at-assigned-shares rule is a different answer on these data.
  expect_gt(max(abs(pk - tabulate(a, K) / length(a))), 1e-3)
})

test_that("a categorical outcome's ML step-3 standard errors follow `se`", {
  # The three estimators of a continuous outcome: the inverse information,
  # the sandwich, and the sandwich plus step 1's share, which only widens.
  # With and without covariates of the outcome; the estimates never move.
  d    <- .sim_step3_data()
  fit0 <- suppressMessages(suppressWarnings(
    fit_mixture(d$items, n_classes = 2, measurement = "binary",
                n_init = 5, random_state = 9)))
  for (cv in list(NULL, d$covs["age"])) {
    fs <- lapply(c(hessian = "hessian", robust = "robust", corrected = "corrected"),
                 function(s) suppressMessages(suppressWarnings(
                   add_outcome(fit0, d$grp, covariates = cv,
                               outcome_type = "categorical", correction = "ML",
                               se = s))))
    v <- lapply(fs, function(f) diag(.pinv_scaled(-f$sm$parameters$hessian)))
    expect_equal(fs$hessian$sm$parameters$beta_pooled,
                 fs$corrected$sm$parameters$beta_pooled)
    expect_gt(max(abs(v$hessian / v$robust - 1)), 1e-3)
    expect_true(all(v$corrected >= v$robust - 1e-12))
    expect_gt(max(v$corrected / v$robust - 1), 1e-6)
    expect_match(fs$hessian$sm$parameters$V_method, "Observed information")
    expect_match(fs$robust$sm$parameters$V_method, "Sandwich")
    expect_match(fs$corrected$sm$parameters$V_method, "Bakk-Oberski-Vermunt")
    out <- capture.output(summary(fs$corrected))
    expect_true(any(grepl("Standard errors: Bakk-Oberski-Vermunt", out)))
    # The omnibus names its scale, which differs with and without covariates.
    expect_true(any(grepl(if (is.null(cv)) "probability scale" else
                            "log-odds scale, adjusted for the covariates",
                          out, fixed = TRUE)))
  }
})

test_that("the class-separation table prints without its internal attribute", {
  set.seed(3)
  y <- rbind(matrix(rnorm(300), 100), matrix(rnorm(300, 3), 100))
  fit <- suppressMessages(suppressWarnings(
    fit_mixture(y, n_classes = 2, measurement = "continuous", n_init = 3,
                random_state = 1)))
  out <- capture.output(classification_diagnostics(fit))
  expect_true(any(grepl("Smallest distance between two classes", out)))
  expect_false(any(grepl("attr(", out, fixed = TRUE)))
})

test_that("a continuous outcome without covariates shares one variance by default", {
  d    <- .sim_step3_data()
  fit0 <- suppressMessages(suppressWarnings(
    fit_mixture(d$items, n_classes = 2, measurement = "binary",
                n_init = 5, random_state = 9)))
  fe <- suppressMessages(add_outcome(fit0, d$bmi, correction = "BCH"))
  fc <- suppressMessages(add_outcome(fit0, d$bmi, correction = "BCH",
                                     variances = "class_specific"))
  ve <- fe$sm$parameters$covariances[, 1]
  expect_equal(ve[1], ve[2])
  expect_false(isTRUE(all.equal(fc$sm$parameters$covariances[1, 1],
                                fc$sm$parameters$covariances[2, 1])))
  # The class means are weighted averages either way.
  expect_equal(fe$sm$parameters$means, fc$sm$parameters$means, tolerance = 1e-8)
})

test_that("the ML step-3 sandwich of a categorical outcome has exact derivatives", {
  # .step3_cat_info() takes the case scores and the curvature of the step-3
  # likelihood in closed form, for .step3_cat_vcov() and the finish. On random
  # inputs (three classes, three categories, a tenth of the outcomes missing,
  # case weights) the scores match central differences of the likelihood and
  # the curvature matches central differences of the summed scores, for every
  # categorical outcome model and both assignment rules.
  set.seed(11)
  n <- 300; K <- 3L; M <- 3L
  y <- sample(1:M, n, TRUE); y[sample(n, 30)] <- NA
  z <- rnorm(n); w <- runif(n, 0.5, 1.5)
  rdir <- function(n, K) { g <- matrix(rexp(n * K), n); g / rowSums(g) }
  Cn <- rdir(K, K) * 0.4 + diag(0.6, K)
  a0 <- c(0.4, -0.2)
  models <- list(
    categorical = list(sm = distal_categorical_model(K), Y = cbind(y),
                       nm = "beta_pooled", B = matrix(rnorm((M - 1) * K), M - 1)),
    pooled      = list(sm = distal_pooled_model(K), Y = cbind(y, z),
                       nm = "beta_pooled", B = matrix(rnorm((M - 1) * (K + 1)), M - 1)),
    regression  = list(sm = distal_regression_model(K), Y = cbind(y, z),
                       nm = "betas", B = array(rnorm(K * (M - 1) * 2), c(K, M - 1, 2))))
  for (m in names(models)) for (A1 in list(diag(K)[sample(1:K, n, TRUE), ], rdir(n, K))) {
    sm <- models[[m]]$sm; sm$max_val <- M
    nm <- models[[m]]$nm; sm$parameters[[nm]] <- models[[m]]$B
    Y  <- models[[m]]$Y
    put <- function(th) { s <- sm; s$parameters[[nm]][] <- th[-(1:2)]; s }
    par <- c(a0, as.vector(models[[m]]$B)); np <- length(par)
    case_ll <- function(th) {
      a <- c(th[1:2], 0); p <- exp(a - max(a)); p <- p / sum(p)
      Z <- sweep(exp(log_likelihood(put(th), Y)), 2, p, "*") %*% Cn
      rowSums(A1 * log(Z))
    }
    info <- function(th) .step3_cat_info(put(th), Y, A1, Cn, w, th[1:2])
    h <- 1e-5
    S_fd <- vapply(seq_len(np), function(j) {
      e <- replace(numeric(np), j, h); (case_ll(par + e) - case_ll(par - e)) / (2 * h)
    }, numeric(n))
    H_fd <- vapply(seq_len(np), function(j) {
      e <- replace(numeric(np), j, h)
      (colSums(w * info(par + e)$S) - colSums(w * info(par - e)$S)) / (2 * h)
    }, numeric(np))
    I0 <- info(par)
    expect_lt(max(abs(I0$S - S_fd)), 1e-7, label = paste(m, "scores"))
    expect_lt(max(abs(I0$H - H_fd)) / max(abs(H_fd)), 1e-8, label = paste(m, "curvature"))
    expect_equal(I0$H, t(I0$H))
  }
})

test_that("the ML search for a continuous outcome leaves the session's random numbers alone", {
  d <- .sim_step3_data()
  fit <- suppressMessages(suppressWarnings(fit_mixture(d$items, n_classes = 2,
    measurement = "binary", n_init = 3, random_state = 1)))
  set.seed(7); before <- runif(3)
  set.seed(7)
  for (v in c("equal", "class_specific"))
    suppressMessages(suppressWarnings(add_outcome(fit, d$bmi, outcome_type = "continuous",
      correction = "ML", variances = v)))
  expect_identical(runif(3), before)
})

test_that("a collapsed outcome variance is flagged and warned about", {
  y  <- matrix(c(rep(0, 40), rnorm(60, 2)), ncol = 1)
  w  <- rep(1, 100)
  sm <- list(parameters = list(means = matrix(c(0, 2, 2.5), 3),
                               covariances = matrix(c(1e-6, 1, 0.8), 3)))
  expect_identical(.step3_collapsed_classes(sm, y, w), 1L)
  expect_warning(.warn_step3_collapsed(sm, y, w), "class 1 has collapsed")
  sm$parameters$covariances[1] <- 0.05
  expect_length(.step3_collapsed_classes(sm, y, w), 0L)
  expect_silent(.warn_step3_collapsed(sm, y, w))
})

test_that("a column name given to add_outcome() as a string points to the formula", {
  set.seed(5)
  d <- data.frame(matrix(rbinom(300 * 4, 1, 0.5), 300, 4), y = rnorm(300))
  fit <- suppressWarnings(suppressMessages(
    fit_mixture(d[, 1:4], n_classes = 2, measurement = "binary",
                random_state = 1, n_init = 2, n_cores = 1)))
  expect_error(add_outcome(fit, outcome = "y", data = d), "outcome = ~ y",
               fixed = TRUE)
})

test_that("a multiple-group fit's step 1 regresses the classes on the group", {
  d <- .sim_step3_data(n = 400)
  # Step 1 of the default three-step is the one-step group model, so the
  # classification table can follow the group.
  f3 <- suppressMessages(fit_mixture(d$items, n_classes = 2, measurement = "binary",
                                     group = d$grp, n_init = 3, random_state = 5,
                                     n_cores = 1))
  f1 <- suppressMessages(fit_mixture(d$items, n_classes = 2, measurement = "binary",
                                     group = d$grp, n_steps = 1, n_init = 3,
                                     random_state = 5, n_cores = 1))
  expect_equal(f3$step1_metrics$ll, f1$metrics$ll, tolerance = 1e-8)
  expect_equal(f3$step1_metrics$n_params, f1$metrics$n_params)
  expect_false(is.null(f3$step1_sm))
  expect_true(all(is.finite(diag(f3$sm$parameters$V_robust))))

  # add_covariates() on it is the one-call fit with the group beside the
  # predictors.
  fa <- suppressMessages(add_covariates(f3, d$covs))
  fb <- suppressMessages(fit_mixture(d$items, n_classes = 2, measurement = "binary",
                                     group = d$grp, predictors = d$covs, n_init = 3,
                                     random_state = 5, n_cores = 1))
  expect_equal(fa$sm$parameters$beta, fb$sm$parameters$beta, tolerance = 1e-6)
  expect_equal(fa$sm$parameters$V_robust, fb$sm$parameters$V_robust,
               tolerance = 1e-5)
  expect_true(all(startsWith(colnames(fa$step1_Y), "group:")))

  # FIML over a missing predictor rides the table per group: the one-call
  # fit is add_covariates() on its step 1, every case kept.
  cm <- d$covs
  cm$age[seq(1, nrow(cm), by = 6)] <- NA
  fc <- suppressMessages(fit_mixture(d$items, n_classes = 2,
                                     measurement = "binary", group = d$grp,
                                     predictors = cm, n_init = 3,
                                     missing_predictors = "fiml",
                                     random_state = 5, n_cores = 1))
  fd <- suppressMessages(add_covariates(f3, cm, missing_predictors = "fiml"))
  expect_equal(fc$sm$parameters$beta, fd$sm$parameters$beta, tolerance = 1e-6)
  expect_equal(fc$step3_counts$fiml, sum(is.na(cm$age)))
  expect_true(all(is.finite(sqrt(diag(fc$sm$parameters$V_robust)))))

  # The two-step holds the measurement model and refits the class regression
  # on the full likelihood: with the group alone that is step 1's own
  # regression, and add_covariates() puts the predictors beside the group.
  f2 <- suppressMessages(fit_mixture(d$items, n_classes = 2, measurement = "binary",
                                     group = d$grp, n_steps = 2, n_init = 3,
                                     random_state = 5, n_cores = 1))
  expect_equal(unname(f2$sm$parameters$beta), unname(f2$step1_sm$parameters$beta),
               tolerance = 1e-8)
  fc <- suppressMessages(add_covariates(f3, d$covs, n_steps = 2))
  expect_equal(fc$n_steps, 2L)
  expect_true(all(c("age", "group:b") %in% colnames(fc$sm$parameters$beta)))
  expect_true(all(is.finite(diag(fc$sm$parameters$V_robust))))
})

test_that("a multiple-group fit takes a distal outcome and BCH, a table per group", {
  d <- .sim_step3_data(n = 400)
  f3 <- suppressMessages(fit_mixture(d$items, n_classes = 2, measurement = "binary",
                                     group = d$grp, n_init = 3, random_state = 5,
                                     n_cores = 1))
  # ML: the group stays a class predictor beside the outcome, in one model.
  om <- suppressWarnings(suppressMessages(add_outcome(f3, d$bmi, correction = "ML")))
  expect_s3_class(om$sm, "nested")
  expect_true(all(startsWith(colnames(om$sm$models$predictor$parameters$beta)[-1],
                             "group:")))
  expect_equal(om$step3_cn_groups, f3$step3_cn_groups)
  mu <- om$sm$models$distal$parameters$means[, 1]
  expect_true(all(abs(sort(mu) - c(25, 27)) < 0.6))
  se_c <- om$sm$models$distal$parameters$ses[, 1]
  expect_match(om$sm$parameters$V_method, "corrected")
  orb <- suppressWarnings(suppressMessages(add_outcome(f3, d$bmi, correction = "ML",
                                                        se = "robust")))
  se_r <- orb$sm$models$distal$parameters$ses[, 1]
  expect_true(all(is.finite(se_c)) && all(se_c >= se_r - 1e-10) && any(se_c > se_r))

  # BCH, outcome and covariates.
  ob <- suppressMessages(add_outcome(f3, d$bmi, correction = "BCH"))
  expect_true(all(abs(sort(ob$sm$models$distal$parameters$means[, 1]) - c(25, 27)) < 0.6))
  expect_true(all(is.finite(ob$sm$models$distal$parameters$ses)))
  cb <- suppressWarnings(suppressMessages(add_covariates(f3, d$covs, correction = "BCH")))
  expect_true(all(is.finite(diag(cb$sm$parameters$V_robust))))

  # A table per group reduces to the one table when every case is in one
  # group, and stacks the groups' own weights otherwise.
  r <- exp(.step1_e(f3, f3$data)$log_resp); w <- rep(1, nrow(r))
  expect_equal(.bch_weights(r, r, w, rep(1L, nrow(r))), .bch_weights(r, r, w))
  g <- f3$step3_cn_groups
  expect_equal(.bch_weights(r, r, w, g)[g == 2, ],
               .bch_weights(r[g == 2, ], r[g == 2, ], w[g == 2]))

  # A stepwise fit's earlier groups do not leak into the next step 3.
  f0 <- suppressMessages(fit_mixture(d$items, n_classes = 2, measurement = "binary",
                                     n_init = 3, random_state = 5, n_cores = 1))
  f0$step3_cn_groups <- g
  expect_null(suppressMessages(add_outcome(f0, d$bmi, correction = "BCH"))$step3_cn_groups)
})

test_that("the two-step with an outcome on a multiple-group fit estimates the group's effect with it", {
  d  <- .sim_step3_data(n = 400)
  f3 <- suppressMessages(fit_mixture(d$items, n_classes = 2, measurement = "binary",
                                     group = d$grp, n_init = 3, random_state = 5,
                                     n_cores = 1))
  o2 <- suppressWarnings(suppressMessages(add_outcome(f3, d$bmi, n_steps = 2)))
  expect_s3_class(o2$sm, "nested")
  expect_equal(o2$n_steps, 2L)
  # Step 1's items are held where they were.
  expect_identical(o2$mm$parameters, f3$mm$parameters)
  expect_true(all(startsWith(colnames(o2$sm$models$predictor$parameters$beta)[-1],
                             "group:")))
  expect_true(all(abs(sort(o2$sm$models$distal$parameters$means[, 1]) - c(25, 27)) < 0.6))
  # The reported log-likelihood is the joint model's own at its estimates.
  ll <- sum(logsumexp(log_likelihood(o2$mm, as.matrix(o2$data)) +
                        log_likelihood(o2$sm, o2$Y), MARGIN = 1))
  expect_equal(o2$metrics$ll, ll, tolerance = 1e-8)
  # One covariance over both blocks; step 1's uncertainty only adds to step 2's.
  expect_match(o2$sm$parameters$V_method, "Bakk and Kuha")
  oh <- suppressWarnings(suppressMessages(add_outcome(f3, d$bmi, n_steps = 2,
                                                       se = "hessian")))
  dc <- diag(o2$sm$parameters$vcov_joint); dh <- diag(oh$sm$parameters$vcov_joint)
  expect_true(all(is.finite(dc)) && all(dc >= dh - 1e-10) && any(dc > dh))
  expect_equal(o2$sm$models$distal$parameters$ses[, 1],
               unname(sqrt(dc[grep("^distal", names(dc))][1:2])), tolerance = 1e-10)
  # Further class predictors join the group, in the same joint model.
  op <- suppressWarnings(suppressMessages(add_outcome(f3, d$bmi, n_steps = 2,
                                                       predictors = d$covs,
                                                       se = "hessian")))
  expect_true(all(c("age", "group:b") %in%
                    colnames(op$sm$models$predictor$parameters$beta)))
  ll <- sum(logsumexp(log_likelihood(op$mm, as.matrix(op$data)) +
                        log_likelihood(op$sm, op$Y), MARGIN = 1))
  expect_equal(op$metrics$ll, ll, tolerance = 1e-8)
  expect_gt(op$metrics$ll, oh$metrics$ll)
  expect_true(all(is.finite(diag(op$sm$parameters$vcov_joint))))
})

test_that("the multiple-group two-step's step 2 ends at its penalised maximum", {
  d  <- .sim_step3_data(n = 400)
  f3 <- suppressMessages(fit_mixture(d$items, n_classes = 2, measurement = "binary",
                                     group = d$grp, n_init = 3, random_state = 5,
                                     n_cores = 1))
  u  <- factor(cut(d$bmi, c(-Inf, 24.5, 26.5, Inf), labels = FALSE))
  o2 <- suppressWarnings(suppressMessages(add_outcome(f3, u, n_steps = 2,
                                                      se = "hessian")))
  # Step 2 has a finish of its own, not step 1's carried over.
  expect_false(identical(o2$qn_finish, f3$qn_finish))
  expect_true(o2$qn_finish$converged)
  # The objective it climbs, the joint log-likelihood plus the structural
  # model's prior at the default constants, is flat there along every
  # structural coordinate short of the wall.
  st <- o2
  st$frozen <- c("mm", "weights")
  pr <- .qn_mixture_problem(st, as.matrix(o2$data), o2$Y)
  i  <- pr$lay$idx$sm
  i  <- i[abs(pr$par[i]) < 10]
  g  <- vapply(i, function(j) {
    h <- 1e-5
    a <- pr$par; a[j] <- a[j] + h
    b <- pr$par; b[j] <- b[j] - h
    (pr$value(a) - pr$value(b)) / (2 * h)
  }, numeric(1))
  expect_lt(max(abs(g)), 1e-3)
})

test_that("the multiple-group two-step on the pattern table equals it on the rows", {
  d  <- .sim_step3_data(n = 400)
  f3 <- suppressMessages(fit_mixture(d$items, n_classes = 2, measurement = "binary",
                                     group = d$grp, n_init = 3, random_state = 5,
                                     n_cores = 1))
  u  <- factor(cut(d$bmi, c(-Inf, 24.5, 26.5, Inf), labels = FALSE))
  orig <- .twostep_collapse
  used <- FALSE
  local_mocked_bindings(.twostep_collapse = function(...) {
    r <- orig(...); if (!is.null(r)) used <<- TRUE; r })
  fit <- function(on, se) {
    old <- options(mixtureEM.twostep_collapse = on)
    on.exit(options(old))
    suppressWarnings(suppressMessages(add_outcome(f3, u, n_steps = 2, se = se)))
  }
  for (se in c("hessian", "corrected")) {
    used <- FALSE
    a <- fit(TRUE, se)
    expect_true(used)
    b <- fit(FALSE, se)
    # The rows come back: one posterior per case.
    expect_equal(nrow(a$log_resp), nrow(d$items))
    expect_equal(a$metrics$ll, b$metrics$ll, tolerance = 1e-10)
    expect_equal(a$log_resp, b$log_resp, tolerance = 1e-8)
    for (j in names(b$sm$models))
      expect_equal(a$sm$models[[j]]$parameters$beta %||%
                     a$sm$models[[j]]$parameters$beta_pooled,
                   b$sm$models[[j]]$parameters$beta %||%
                     b$sm$models[[j]]$parameters$beta_pooled, tolerance = 1e-7)
    expect_equal(a$sm$parameters$vcov_joint, b$sm$parameters$vcov_joint,
                 tolerance = 1e-6)
  }
  # A continuous outcome leaves nearly every row unique: the rows are kept.
  used <- FALSE
  suppressWarnings(suppressMessages(add_outcome(f3, d$bmi, n_steps = 2,
                                                se = "hessian")))
  expect_false(used)
})

test_that("the multiple-group two-step's closed-form curvatures equal the differenced ones", {
  d  <- .sim_step3_data(n = 400)
  f3 <- suppressMessages(fit_mixture(d$items, n_classes = 2, measurement = "binary",
                                     group = d$grp, n_init = 3, random_state = 5,
                                     n_cores = 1))
  u  <- factor(cut(d$bmi, c(-Inf, 24.5, 26.5, Inf), labels = FALSE))
  ns <- asNamespace("mixtureEM")
  for (out in list(u, d$bmi)) {
    # The state the variance is computed on: step 2's, measurement held.
    got <- NULL
    with_mocked_bindings(
      .twostep_nested_vcov = function(model_state, X, Y, w, ...) {
        got <<- list(ms = model_state, X = X, Y = Y, w = w); NULL },
      suppressWarnings(suppressMessages(add_outcome(f3, out, n_steps = 2,
                                                    se = "hessian"))),
      .env = ns)
    ms <- got$ms; sm <- ms$sm; X <- got$X; Y <- got$Y; w <- got$w

    # Step 2's information on the finish's packing, against four-point
    # differences of the joint log-likelihood with the items held.
    st <- ms; st$frozen <- c("mm", "weights")
    pr <- .qn_mixture_problem(st, X, Y)
    i  <- pr$lay$idx$sm
    e  <- .qn_mixture_estep(pr$unpack(pr$par), pr$lay, X, Y)
    ci <- .qn_frozen_sm_information(sm, Y, e$R, w)
    ll <- function(v) { p <- pr$par; p[i] <- v; sum(w * pr$case_ll(p)) }
    Hd <- .step1_fd_hessian(ll, pr$par[i])
    expect_lt(max(abs(ci$H - Hd)) / max(abs(Hd)), 1e-5)
    expect_equal(colSums(w * ci$S), unname(colSums(w * .qn_sm_scores(sm, Y, e$R))))

    # The same on the variance's packing, scores and cross block included.
    lens <- lengths(lapply(sm$models, .nested_block_pack)); ends <- cumsum(lens)
    pk <- function(s) unlist(lapply(s$models, .nested_block_pack), use.names = FALSE)
    un <- function(s, v) {
      for (j in seq_along(s$models)) s$models[[j]] <- .nested_block_unpack(
        s$models[[j]], v[(ends[j] - lens[j] + 1L):ends[j]])
      s
    }
    blk <- rep(seq_along(lens), lens)
    i0 <- .twostep_information(ms, X, Y, w, pk, un, block = blk)
    i1 <- .twostep_information(ms, X, Y, w, pk, un, block = blk, closed = TRUE)
    rel <- function(a, b) max(abs(a - b)) / max(abs(b))
    expect_lt(rel(i1$H22, i0$H22), 1e-5)
    expect_lt(rel(i1$S2, i0$S2), 1e-5)
    expect_lt(rel(i1$H12, i0$H12), 1e-5)

    # Step 1's curvature, its class regression on the group included, by
    # differences of the analytic gradient against four-point differences.
    th1 <- .step1_pack(ms)
    l1  <- function(v) sum(w * .step1_ll_case(ms, X, v))
    Hg  <- .step1_grad_hessian(ms, X, th1, X, w, FALSE, l1)
    expect_false(is.null(Hg))
    expect_lt(rel(Hg, .step1_fd_hessian(l1, th1)), 1e-5)
  }
})

test_that("a multiple-group fit takes a mediator, the group on the class and a table per group", {
  d  <- .sim_step3_data(n = 400)
  f3 <- suppressMessages(fit_mixture(d$items, n_classes = 2, measurement = "binary",
                                     group = d$grp, n_init = 3, random_state = 5,
                                     n_cores = 1))
  m <- d$bmi - 25 + rnorm(400)
  y <- 0.5 * m + d$covs$age + rnorm(400)
  om <- suppressMessages(add_outcome(f3, y, mediators = m, correction = "ML",
                                     assignment = "modal", se = "robust"))
  expect_true(all(startsWith(colnames(om$sm$models$predictor$parameters$beta)[-1],
                             "group:")))
  expect_equal(om$step3_cn_groups, f3$step3_cn_groups)
  # The reported log-likelihood is the step-3 model's own, with each case's
  # assigned class read through its group's table.
  r <- exp(.step1_e(f3, f3$data)$log_resp)
  W <- max.col(r, ties.method = "first")
  g <- om$step3_cn_groups
  tabs <- lapply(1:2, function(h) {
    i <- g == h
    t(sapply(1:2, function(k) sapply(1:2, function(s) sum(r[i & W == s, k])) / sum(r[i, k])))
  })
  lsm <- log_likelihood(om$sm, om$Y)
  dw  <- vapply(seq_along(W), function(i) tabs[[g[i]]][, W[i]], numeric(2))
  expect_equal(sum(om$lower_bound), sum(log(rowSums(exp(lsm) * t(dw)))),
               tolerance = 1e-8)
  ef <- mediation_effects(om)
  expect_true(all(is.finite(ef$estimate)) && all(is.finite(ef$se)))
  # BCH (the default) and the corrected SEs run on the same fit.
  ob <- suppressMessages(add_outcome(f3, y, mediators = m))
  expect_match(ob$sm$parameters$V_method, "corrected")
  expect_true(all(is.finite(diag(ob$sm$parameters$vcov_joint))))
  expect_error(suppressMessages(add_outcome(f3, y, mediators = m, n_steps = 2)),
               "three-step")
})

test_that("an explicit se an outcome's route cannot honour is named, and every section names its SEs", {
  d <- .sim_step3_data()
  f0 <- suppressMessages(fit_mixture(d$items, n_classes = 2, measurement = "binary",
                                     n_init = 3, random_state = 5, n_cores = 1))
  expect_message(add_outcome(f0, d$bmi, correction = "none", se = "robust"),
                 "treats the assigned classes as known")
  expect_message(add_outcome(f0, d$bmi, correction = "BCH", se = "hessian"),
                 "reports the sandwich")
  msgs <- character()
  fb <- withCallingHandlers(add_outcome(f0, d$bmi, correction = "BCH"),
    message = function(m) { msgs <<- c(msgs, conditionMessage(m)); invokeRestart("muffleMessage") })
  expect_false(any(grepl("sandwich|assigned classes", msgs)))
  out <- utils::capture.output(summary(fb))
  i <- grep("CONTINUOUS DISTAL OUTCOME", out)
  expect_match(out[i + 1L], "^Standard errors: ")
  # A one-step categorical outcome honours `se`: "robust" is the sandwich,
  # without a note; an explicit "corrected" says there is no step 1.
  one <- function(se) fit_mixture(d$items, n_classes = 2, measurement = "binary",
                                  outcome = d$covs$sexo, n_steps = 1, se = se,
                                  n_init = 2, random_state = 5, n_cores = 1)
  fr <- expect_no_message(one("robust"), message = "M-step")
  expect_equal(fr$sm$parameters$V_method, "Sandwich (one step)")
  expect_message(one("corrected"), "no step 1 to correct for")
})
