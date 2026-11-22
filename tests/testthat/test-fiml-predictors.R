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
                     bayes_constants = list(categorical = 0, latent = 0))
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
  expect_error(suppressMessages(add_covariates(fit, d$Z, steps = 2,
                                               missing_predictors = "fiml")),
               "three-step")
  Zb <- d$Z; Zb$x3 <- rbinom(nrow(Zb), 1, .5); Zb$x3[1:5] <- NA
  expect_error(suppressMessages(add_covariates(fit, Zb,
                                               missing_predictors = "fiml")),
               "binary")
})
