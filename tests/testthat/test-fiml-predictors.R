# `missing_predictors = "fiml"`: a class-invariant normal model for the
# predictors, integrated over the missing ones (R/fiml_predictors.R).

.fiml_data <- function(n = 300, seed = 11) {
  set.seed(seed)
  x1  <- rnorm(n)
  x2  <- 0.5 * x1 + rnorm(n)
  cls <- 1L + (runif(n) < plogis(-0.3 + 0.8 * x1 - 0.6 * x2))
  p   <- rbind(c(.85, .8, .8, .2, .2), c(.15, .2, .25, .8, .85))
  X   <- t(sapply(cls, function(k) rbinom(5, 1, p[k, ])))
  miss <- runif(n) < plogis(-1.5 + 1.5 * X[, 1])   # through an indicator
  list(X = X, Z = data.frame(x1 = x1, x2 = ifelse(miss, NA, x2)),
       Zfull = data.frame(x1 = x1, x2 = x2), miss = miss)
}

test_that("with every predictor observed, fiml is the listwise fit exactly", {
  d   <- .fiml_data()
  fit <- fit_mixture(d$X, n_classes = 2, measurement = "binary",
                     n_init = 5, random_state = 1)
  for (asg in c("modal", "proportional")) {
    a <- suppressMessages(add_covariates(fit, d$Zfull, assignment = asg,
                                         se = "robust"))
    b <- suppressMessages(add_covariates(fit, d$Zfull, assignment = asg,
                                         se = "robust",
                                         missing_predictors = "fiml"))
    expect_identical(a$sm$parameters$beta, b$sm$parameters$beta)
    expect_identical(a$sm$parameters$V_robust, b$sm$parameters$V_robust)
  }
})

test_that("fiml maximises the integrated likelihood", {
  d   <- .fiml_data()
  fit <- fit_mixture(d$X, n_classes = 2, measurement = "binary", n_init = 5,
                     random_state = 1,
                     bayes_constants = list(categorical = 0, latent = 0, variances = 0))
  f <- suppressMessages(add_covariates(fit, d$Z, correction = "ML",
                                       assignment = "modal", se = "hessian",
                                       missing_predictors = "fiml"))
  expect_null(f$struct_keep)
  expect_equal(f$step3_counts$fiml, sum(d$miss))
  expect_true(all(is.finite(f$sm$parameters$V_robust)))

  # Independent of the node rule: the same likelihood with stats::integrate()
  # over each missing x2, maximised by optim() from scratch.
  r  <- exp(fit$log_resp)
  w  <- max.col(r, ties.method = "first")
  Cn <- sweep(t(r) %*% diag(2)[w, ], 1, colSums(r), "/")
  Z  <- as.matrix(d$Z); m <- is.na(Z[, 2])
  nll <- function(t) tryCatch(nll0(t), error = function(e) Inf)
  nll0 <- function(t) {
    b <- t[1:3]; mu <- t[4:5]; L <- matrix(c(exp(t[6]), t[7], 0, exp(t[8])), 2)
    S <- L %*% t(L)
    pk <- function(x1, x2) { e <- b[1] + b[2] * x1 + b[3] * x2
      cbind(plogis(e), 1 - plogis(e)) }
    lo <- !m
    P  <- pk(Z[lo, 1], Z[lo, 2])
    R  <- chol(S); E <- sweep(Z[lo, ], 2, mu)
    Zs <- t(backsolve(R, t(E), transpose = TRUE))
    ll <- sum(-0.5 * rowSums(Zs^2) - sum(log(diag(R))) - log(2 * pi) +
                log(rowSums(P * t(Cn[, w[lo]]))))
    cm <- mu[2] + S[2, 1] / S[1, 1] * (Z[m, 1] - mu[1])
    cs <- sqrt(S[2, 2] - S[2, 1]^2 / S[1, 1])
    for (j in seq_len(sum(m))) {
      i <- which(m)[j]
      g <- stats::integrate(function(x) {
        P <- pk(Z[i, 1], x); (P %*% Cn[, w[i]]) * stats::dnorm(x, cm[j], cs)
      }, -Inf, Inf, rel.tol = 1e-10)$value
      ll <- ll + stats::dnorm(Z[i, 1], mu[1], sqrt(S[1, 1]), log = TRUE) + log(g)
    }
    -ll
  }
  B  <- f$sm$parameters$beta
  pm <- f$sm$parameters$predictor_model
  L0 <- t(chol(pm$covariance))
  t0 <- c(B[1, ], pm$mean, log(L0[1, 1]), L0[2, 1], log(L0[2, 2]))
  # Ours is a maximum of the integrate() likelihood: no direction improves it,
  # and it equals the package's step-3 log-likelihood.
  expect_equal(unname(-nll(t0)), sum(f$lower_bound), tolerance = 1e-6)
  o <- stats::optim(t0 + 0.02, nll, method = "BFGS",
                    control = list(reltol = 1e-12, maxit = 500))
  expect_equal(unname(o$par[1:3]), unname(B[1, ]), tolerance = 2e-4)
  expect_lte(o$value, nll(t0) + 1e-6)
  expect_gte(o$value, nll(t0) - 1e-5)
})

test_that("fiml runs on every step-3 route it supports and refuses the rest", {
  d   <- .fiml_data()
  fit <- fit_mixture(d$X, n_classes = 2, measurement = "binary",
                     n_init = 5, random_state = 1)
  for (corr in c("ML", "none")) {
    f <- suppressMessages(add_covariates(fit, d$Z, correction = corr,
                                         missing_predictors = "fiml"))
    expect_true(all(is.finite(sqrt(diag(f$sm$parameters$V_robust)))))
    expect_match(f$sm$parameters$V_method, "FIML")
  }
  out <- capture.output(print(f))
  expect_true(any(grepl(sprintf("%d incomplete, FIML", sum(d$miss)), out)))
  expect_error(add_covariates(fit, d$Z, correction = "BCH",
                              missing_predictors = "fiml"), "BCH weights")
  # Categorical predictors whose combinations are too many, or never seen.
  set.seed(3)
  Zc <- data.frame(x1 = d$Z$x1,
                   a = factor(sample(letters[1:5], nrow(d$Z), TRUE)),
                   b = factor(sample(LETTERS[1:5], nrow(d$Z), TRUE)))
  Zc$a[1:5] <- NA; Zc$b[6:10] <- NA
  expect_error(suppressMessages(add_covariates(fit, Zc,
                                               missing_predictors = "fiml")),
               "25 combinations")
  Zn <- data.frame(x1 = d$Z$x1, s = rbinom(nrow(d$Z), 1, .5))
  Zn$t <- Zn$s                        # t = s always: (0, 1) and (1, 0) unseen
  Zn$s[1:5] <- NA; Zn$t[6:10] <- NA
  expect_error(suppressMessages(add_covariates(fit, Zn,
                                               missing_predictors = "fiml")),
               "never occur")
})

# A binary predictor missing through an indicator: the sum over its two
# values, written out here independently of R/fiml_predictors.R.
.fiml_bin_data <- function(n = 400, seed = 7) {
  set.seed(seed)
  x1  <- rnorm(n)
  x3  <- rbinom(n, 1, plogis(-0.2 + 0.8 * x1))
  cls <- 1L + (runif(n) < plogis(-0.5 + 1.0 * x1 - 0.9 * x3))
  p   <- rbind(c(.85, .8, .8, .2, .2), c(.15, .2, .25, .8, .85))
  X   <- t(sapply(cls, function(k) rbinom(5, 1, p[k, ])))
  miss <- runif(n) < plogis(-1.2 + 1.5 * X[, 1])
  list(X = X, Z = data.frame(x1 = x1, x3 = ifelse(miss, NA, x3)), x3 = x3,
       miss = miss, cls = cls)
}

test_that("a missing binary predictor is summed over its two values", {
  d   <- .fiml_bin_data()
  fit <- fit_mixture(d$X, n_classes = 2, measurement = "binary", n_init = 5,
                     random_state = 1,
                     bayes_constants = list(categorical = 0, latent = 0, variances = 0))
  f <- suppressMessages(add_covariates(fit, d$Z, correction = "ML",
                                       assignment = "modal", se = "hessian",
                                       missing_predictors = "fiml"))
  expect_equal(f$step3_counts$fiml, sum(d$miss))
  cm <- f$sm$parameters$predictor_model$categorical
  expect_identical(dim(cm$coefficients), c(1L, 2L))
  expect_identical(cm$reference, "x3=0")

  r  <- exp(fit$log_resp)
  w  <- max.col(r, ties.method = "first")
  Cn <- sweep(t(r) %*% diag(2)[w, ], 1, colSums(r), "/")
  x1 <- d$Z$x1; x3 <- d$Z$x3; m <- is.na(x3)
  nll <- function(t) {
    term <- function(v) {
      e  <- t[1] + t[2] * x1 + t[3] * v
      pk <- cbind(plogis(e), 1 - plogis(e))
      px <- plogis(t[4] + t[5] * x1)
      (if (v == 1) px else 1 - px) * rowSums(pk * t(Cn[, w]))
    }
    -sum(log(ifelse(m, term(0) + term(1), ifelse(x3 %in% 1, term(1), term(0)))))
  }
  o <- stats::optim(rep(0, 5), nll, method = "BFGS",
                    control = list(reltol = 1e-14, maxit = 2000))
  B <- f$sm$parameters$beta
  expect_equal(unname(B[1, ]), o$par[1:3], tolerance = 1e-5)
  expect_equal(unname(cm$coefficients[1, ]), o$par[4:5], tolerance = 1e-5)
  se <- sqrt(diag(solve(stats::optimHess(o$par, nll))))
  expect_equal(sqrt(diag(f$sm$parameters$V_robust))[1:3], se[1:3],
               tolerance = 1e-4)
  # The log-likelihood is the exact sum plus the normal block's own term for
  # the complete x1, at its sample moments.
  n  <- length(x1)
  lx <- sum(stats::dnorm(x1, mean(x1), sqrt(stats::var(x1) * (n - 1) / n),
                         log = TRUE))
  expect_equal(sum(f$lower_bound), -o$value + lx, tolerance = 1e-8)
})

test_that("a missing factor gets a cell model and finite errors", {
  d   <- .fiml_bin_data(seed = 9)
  set.seed(2)
  g   <- factor(sample(c("lo", "mid", "hi"), length(d$miss), TRUE),
                levels = c("lo", "mid", "hi"))
  g[d$miss] <- NA
  fit <- fit_mixture(d$X, n_classes = 2, measurement = "binary", n_init = 5,
                     random_state = 1)
  f <- suppressMessages(add_covariates(fit, data.frame(x1 = d$Z$x1, g = g),
                                       missing_predictors = "fiml"))
  cm <- f$sm$parameters$predictor_model$categorical
  expect_identical(rownames(cm$coefficients), c("g=mid", "g=hi"))
  expect_true(all(is.finite(sqrt(diag(f$sm$parameters$V_robust)))))
  expect_true(all(is.finite(sqrt(diag(cm$vcov)))))
  # Completed, the factor's dummies are complete and the fit is the listwise.
  g2 <- g; g2[is.na(g2)] <- "lo"
  a <- suppressMessages(add_covariates(fit, data.frame(x1 = d$Z$x1, g = g2),
                                       se = "robust"))
  b <- suppressMessages(add_covariates(fit, data.frame(x1 = d$Z$x1, g = g2),
                                       se = "robust", missing_predictors = "fiml"))
  expect_identical(a$sm$parameters$beta, b$sm$parameters$beta)
})

test_that("the two-step sums a missing predictor against the item likelihood", {
  d   <- .fiml_bin_data(seed = 5)
  fit <- fit_mixture(d$X, n_classes = 2, measurement = "binary", n_init = 5,
                     random_state = 1,
                     bayes_constants = list(categorical = 0, latent = 0, variances = 0))
  f <- suppressMessages(add_covariates(fit, d$Z, steps = 2, se = "hessian",
                                       missing_predictors = "fiml"))
  expect_match(f$sm$parameters$V_method, "Two-step observed information")
  # sum_k P(k | x) prod_j P(u_j | k), the items at step 1's estimates
  pis <- fit$mm$parameters$pis
  Lk  <- exp(d$X %*% t(log(pis)) + (1 - d$X) %*% t(log(1 - pis)))
  x1 <- d$Z$x1; x3 <- d$Z$x3; m <- is.na(x3)
  nll <- function(t) {
    term <- function(v) {
      e  <- t[1] + t[2] * x1 + t[3] * v
      px <- plogis(t[4] + t[5] * x1)
      (if (v == 1) px else 1 - px) * rowSums(cbind(plogis(e), 1 - plogis(e)) * Lk)
    }
    -sum(log(ifelse(m, term(0) + term(1), ifelse(x3 %in% 1, term(1), term(0)))))
  }
  o <- stats::optim(rep(0, 5), nll, method = "BFGS",
                    control = list(reltol = 1e-14, maxit = 2000))
  expect_equal(unname(f$sm$parameters$beta[1, ]), o$par[1:3], tolerance = 1e-5)
  se <- sqrt(diag(solve(stats::optimHess(o$par, nll))))
  expect_equal(sqrt(diag(f$sm$parameters$V_robust))[1:3], se[1:3],
               tolerance = 1e-4)
  g <- suppressMessages(add_covariates(fit, d$Z, steps = 2,
                                       missing_predictors = "fiml"))
  expect_match(g$sm$parameters$V_method, "pseudo-ML")
  expect_true(all(sqrt(diag(g$sm$parameters$V_robust))[1:3] >= se[1:3] - 1e-8))
})

# A multiple-group fit whose items differ by group: the classification error
# differs by group, so step 3 corrects with one table per group, and a case
# missing x is integrated through its own group's table.
.fiml_group_data <- function(n = 400, seed = 21) {
  set.seed(seed)
  g   <- 1L + (runif(n) < .5)
  x   <- rnorm(n, .3 * (g == 2))
  cls <- 1L + (runif(n) < plogis(-0.2 + 0.9 * x - 0.5 * (g == 2)))
  p   <- rbind(c(.85, .8, .8, .2, .2), c(.15, .2, .25, .8, .85))
  lp  <- qlogis(p[cls, ])
  lp[, 4:5] <- lp[, 4:5] + ifelse(g == 2, 1.2, 0) * c(1, -1)[cls]
  X   <- matrix(rbinom(n * 5, 1, plogis(lp)), n)
  x[runif(n) < c(.10, .35)[g]] <- NA
  list(X = X, g = g, Z = data.frame(x = x))
}

test_that("fiml on a multiple-group fit integrates through each group's table", {
  d   <- .fiml_group_data()
  fit <- suppressMessages(fit_mixture(d$X, n_classes = 2, measurement = "binary",
                                      group = d$g, n_init = 5, random_state = 1,
                                      n_cores = 1,
                                      bayes_constants = list(categorical = 0,
                                                             latent = 0)))
  f <- suppressMessages(add_covariates(fit, d$Z, correction = "ML",
                                       assignment = "modal", se = "hessian",
                                       missing_predictors = "fiml"))
  expect_equal(f$step3_counts$fiml, sum(is.na(d$Z$x)))
  # Independent of R/fiml_predictors.R: the tables from step 1's posteriors
  # (which condition on the group), Gauss-Hermite over x | group.
  r  <- exp(.step1_e(fit, fit$data)$log_resp)
  w  <- max.col(r, ties.method = "first")
  Cg <- lapply(1:2, function(h) { k <- d$g == h
    sweep(t(r[k, ]) %*% diag(2)[w[k], ], 1, colSums(r[k, ]), "/") })
  cw <- t(sapply(seq_along(w), function(i) Cg[[d$g[i]]][, w[i]]))
  nq <- 40; J <- matrix(0, nq, nq); b <- sqrt(seq_len(nq - 1) / 2)
  J[cbind(1:(nq - 1), 2:nq)] <- b; J[cbind(2:nq, 1:(nq - 1))] <- b
  e  <- eigen(J, symmetric = TRUE)
  gx <- e$values * sqrt(2); gw <- e$vectors[1, ]^2
  x  <- d$Z$x; h <- as.numeric(d$g == 2); m <- is.na(x)
  nll <- function(t) tryCatch(nll0(t), error = function(e) Inf)
  nll0 <- function(t) {
    S  <- matrix(c(exp(t[6]), t[7], 0, exp(t[8])), 2); S <- S %*% t(S)
    pk <- function(xv, hv) { p1 <- plogis(t[1] + t[2] * xv + t[3] * hv)
      cbind(p1, 1 - p1) }
    R  <- chol(S); E <- cbind(x, h) - matrix(t[4:5], length(x), 2, byrow = TRUE)
    lf <- ifelse(m, stats::dnorm(h, t[5], sqrt(S[2, 2]), log = TRUE),
                 -0.5 * rowSums(t(backsolve(R, t(E), transpose = TRUE))^2) -
                   sum(log(diag(R))) - log(2 * pi))
    cm <- t[4] + S[1, 2] / S[2, 2] * (h - t[5])
    cs <- sqrt(S[1, 1] - S[1, 2]^2 / S[2, 2])
    a  <- rowSums(pk(ifelse(m, 0, x), h) * cw)
    a[m] <- Reduce(`+`, lapply(seq_len(nq), function(q)
      gw[q] * rowSums(pk(cm[m] + cs * gx[q], h[m]) * cw[m, ])))
    -sum(lf + log(a))
  }
  B  <- f$sm$parameters$beta
  pm <- f$sm$parameters$predictor_model
  L0 <- t(chol(pm$covariance))
  t0 <- c(B[1, c("Intercept", "x", "group:2")], pm$mean,
          log(L0[1, 1]), L0[2, 1], log(L0[2, 2]))
  expect_equal(unname(-nll(t0)), sum(f$lower_bound), tolerance = 1e-8)
  o <- stats::optim(t0 + 0.02, nll, method = "BFGS",
                    control = list(reltol = 1e-14, maxit = 1000))
  expect_equal(unname(o$par[1:3]), unname(t0[1:3]), tolerance = 1e-4)
  expect_gte(o$value, nll(t0) - 1e-6)
  se <- unname(sqrt(diag(solve(stats::optimHess(t0, nll))))[1:3])
  expect_equal(unname(sqrt(diag(f$sm$parameters$V_robust))[
    match(c("Intercept", "x", "group:2"), colnames(B))]), se, tolerance = 1e-4)

  # The corrected errors and the two-step run on the same fit.
  g <- suppressMessages(add_covariates(fit, d$Z, missing_predictors = "fiml"))
  expect_match(g$sm$parameters$V_method, "Bakk-Oberski-Vermunt.*FIML")
  expect_true(all(is.finite(sqrt(diag(g$sm$parameters$V_robust)))))
  t2 <- suppressMessages(add_covariates(fit, d$Z, n_steps = 2,
                                        missing_predictors = "fiml"))
  expect_match(t2$sm$parameters$V_method, "pseudo-ML.*FIML")
  expect_true(all(is.finite(sqrt(diag(t2$sm$parameters$V_robust)))))
})

test_that("the one-step maximises the joint likelihood with the items free", {
  d <- .fiml_bin_data(seed = 5)
  f <- suppressMessages(fit_mixture(d$X, n_classes = 2, measurement = "binary",
         predictors = d$Z, n_steps = 1, n_init = 5, random_state = 1,
         se = "hessian", missing_predictors = "fiml",
         bayes_constants = list(categorical = 0, latent = 0, variances = 0)))
  expect_match(f$sm$parameters$V_method, "one step; FIML")
  out <- capture.output(print(f))
  expect_true(any(grepl(sprintf("%d incomplete, FIML", sum(d$miss)), out)))
  # The same likelihood written out: items free, x3 summed over its values,
  # conditional on the complete x1; started at the fit, it cannot climb.
  pis <- f$mm$parameters$pis
  b   <- f$sm$parameters$beta
  b   <- b[1, ] - b[2, ]
  g   <- f$sm$parameters$predictor_model$categorical$coefficients
  x1 <- d$Z$x1; x3 <- d$Z$x3; m <- is.na(x3)
  nll <- function(t) {
    P  <- plogis(matrix(t[1:10], 2))
    Lk <- exp(d$X %*% t(log(P)) + (1 - d$X) %*% t(log(1 - P)))
    term <- function(v) {
      e  <- t[11] + t[12] * x1 + t[13] * v
      px <- plogis(t[14] + t[15] * x1)
      (if (v == 1) px else 1 - px) * rowSums(cbind(plogis(e), 1 - plogis(e)) * Lk)
    }
    -sum(log(ifelse(m, term(0) + term(1), ifelse(x3 %in% 1, term(1), term(0)))))
  }
  t0 <- c(qlogis(pis), b, g)
  o  <- stats::optim(t0, nll, method = "BFGS",
                     control = list(reltol = 1e-14, maxit = 2000))
  expect_lt(nll(t0) - o$value, 1e-6)
  expect_equal(unname(o$par[11:13]), unname(b), tolerance = 1e-4)
  lx <- sum(dnorm(x1, mean(x1), sqrt(mean((x1 - mean(x1))^2)), log = TRUE))
  expect_equal(sum(f$lower_bound) - lx, -nll(t0), tolerance = 1e-8)
  se <- sqrt(diag(solve(stats::optimHess(t0, nll))))
  expect_equal(sqrt(diag(f$sm$parameters$V_robust))[1:3], unname(se[11:13]),
               tolerance = 1e-3)
  # The item probabilities' standard errors come from the same information
  # (measurement_estimates() differentiates the FIML objective, not the
  # completed predictors'): the oracle's, carried to the probability scale.
  me <- measurement_estimates(f, se = "hessian")
  pp <- plogis(t0[1:10])
  expect_equal(me$se[me$parameter == "probability"],
               unname(pp * (1 - pp) * se[1:10]), tolerance = 1e-3)
  # The predictor model counts in the information criteria: x1's mean and
  # variance, and the binary x3's two logits.
  expect_equal(f$metrics$n_params, 10 + 3 + 4)
})

test_that("the one-step with every predictor observed is the listwise fit", {
  d  <- .fiml_data()
  fl <- fit_mixture(d$X, n_classes = 2, measurement = "binary",
                    predictors = d$Zfull, n_steps = 1, n_init = 3,
                    random_state = 1)
  ff <- fit_mixture(d$X, n_classes = 2, measurement = "binary",
                    predictors = d$Zfull, n_steps = 1, n_init = 3,
                    random_state = 1, missing_predictors = "fiml")
  expect_identical(fl$sm$parameters$beta, ff$sm$parameters$beta)
  expect_identical(fl$sm$parameters$V_robust, ff$sm$parameters$V_robust)
})

test_that("fit_mixture() routes fiml to the stepwise fits and refuses the rest", {
  d <- .fiml_data()
  f <- suppressMessages(fit_mixture(d$X, n_classes = 2, measurement = "binary",
         predictors = d$Z, n_steps = 3, correction = "ML", n_init = 3,
         random_state = 1, missing_predictors = "fiml"))
  expect_match(f$sm$parameters$V_method, "FIML")
  expect_error(suppressMessages(fit_mixture(d$X, n_classes = 2,
    measurement = "binary", outcome = d$Zfull$x1,
    outcome_covariates = d$Z["x2"], n_steps = 1, n_init = 2,
    missing_predictors = "fiml")), "class-membership regression")
})

test_that("a joint outcome model with every predictor observed is the listwise fit", {
  d   <- .fiml_data()
  fit <- fit_mixture(d$X, n_classes = 2, measurement = "binary",
                     n_init = 5, random_state = 1)
  set.seed(4)
  y <- rnorm(nrow(d$X))
  a <- suppressMessages(add_outcome(fit, y, predictors = d$Zfull,
                                    correction = "ML", se = "robust"))
  b <- suppressMessages(add_outcome(fit, y, predictors = d$Zfull,
                                    correction = "ML", se = "robust",
                                    missing_predictors = "fiml"))
  expect_identical(a$sm$parameters$vcov_joint, b$sm$parameters$vcov_joint)
  expect_identical(a$sm$models$distal$parameters$means,
                   b$sm$models$distal$parameters$means)
})

test_that("a joint outcome model sums a missing binary predictor", {
  d   <- .fiml_bin_data(seed = 3)
  set.seed(8)
  n   <- length(d$cls)
  y   <- c(0, 1.2)[d$cls] + rnorm(n)
  y[sample(n, 30)] <- NA
  fit <- fit_mixture(d$X, n_classes = 2, measurement = "binary", n_init = 5,
                     random_state = 1,
                     bayes_constants = list(categorical = 0, latent = 0, variances = 0))
  f <- suppressMessages(add_outcome(fit, y, predictors = d$Z,
                                    correction = "ML", assignment = "modal",
                                    se = "hessian",
                                    missing_predictors = "fiml"))
  expect_match(f$sm$parameters$V_method, "FIML")
  expect_true(any(grepl(sprintf("%d incomplete, FIML", sum(d$miss)),
                        capture.output(print(f)))))

  # The exact sum over x3's two values, with the outcome's normal density
  # inside the class sum (a missing y contributes 1), written out here.
  r  <- exp(fit$log_resp)
  w  <- max.col(r, ties.method = "first")
  Cn <- sweep(t(r) %*% diag(2)[w, ], 1, colSums(r), "/")
  x1 <- d$Z$x1; x3 <- d$Z$x3; m <- is.na(x3); oy <- !is.na(y)
  nll <- function(t) {
    fy <- matrix(1, n, 2)
    for (k in 1:2) fy[oy, k] <- stats::dnorm(y[oy], t[5 + k], exp(t[8] / 2))
    term <- function(v) {
      e  <- t[1] + t[2] * x1 + t[3] * v
      pk <- cbind(plogis(e), 1 - plogis(e)) * fy
      px <- plogis(t[4] + t[5] * x1)
      (if (v == 1) px else 1 - px) * rowSums(pk * t(Cn[, w]))
    }
    -sum(log(ifelse(m, term(0) + term(1), ifelse(x3 %in% 1, term(1), term(0)))))
  }
  mu0 <- unname(tapply(y, w, mean, na.rm = TRUE))
  o <- stats::optim(c(0, 0, 0, 0, 0, mu0, log(stats::var(y, na.rm = TRUE))),
                    nll, method = "BFGS",
                    control = list(reltol = 1e-14, maxit = 5000))
  expect_equal(unname(f$sm$models$predictor$parameters$beta[1, ]), o$par[1:3],
               tolerance = 1e-5)
  expect_equal(unname(f$sm$models$distal$parameters$means[, 1]), o$par[6:7],
               tolerance = 1e-5)
  expect_equal(f$sm$models$distal$parameters$covariances[1, 1], exp(o$par[8]),
               tolerance = 1e-5)
  se <- sqrt(diag(solve(stats::optimHess(o$par, nll))))
  V  <- f$sm$parameters$vcov_joint
  expect_equal(unname(sqrt(diag(V))[1:5]), se[c(1:3, 6:7)], tolerance = 1e-4)
  lx <- sum(stats::dnorm(x1, mean(x1), sqrt(stats::var(x1) * (n - 1) / n),
                         log = TRUE))
  expect_equal(sum(f$lower_bound), -o$value + lx, tolerance = 1e-8)

  # The other estimators run and say what they are.
  for (s in c("robust", "corrected")) {
    g <- suppressMessages(add_outcome(fit, y, predictors = d$Z,
                                      correction = "ML", se = s,
                                      missing_predictors = "fiml"))
    expect_true(all(is.finite(sqrt(diag(g$sm$parameters$vcov_joint)))))
    expect_match(g$sm$parameters$V_method,
                 if (s == "robust") "sandwich.*FIML" else "corrected.*FIML")
  }
})

test_that("a joint outcome model refuses what fiml cannot integrate", {
  d   <- .fiml_bin_data(seed = 3)
  n   <- length(d$cls)
  y   <- c(0, 1)[d$cls] + rnorm(n)
  fit <- fit_mixture(d$X, n_classes = 2, measurement = "binary", n_init = 3,
                     random_state = 1)
  expect_error(add_outcome(fit, y, missing_predictors = "fiml"),
               "needs `predictors`")
  expect_error(suppressMessages(add_outcome(fit, y, predictors = d$Z,
                                            correction = "BCH",
                                            missing_predictors = "fiml")),
               "BCH weights")
  cv <- data.frame(age = rnorm(n)); cv$age[1:3] <- NA
  expect_error(suppressMessages(add_outcome(fit, y, predictors = d$Z,
                                            covariates = cv,
                                            correction = "ML",
                                            missing_predictors = "fiml")),
               "3 cases miss a covariate")
})
