# add_outcome(predictors = ): class predictors and distal outcomes in one
# bias-corrected (ML or BCH) step-3 model.

.joint_sim <- function(n = 600, seed = 11) {
  set.seed(seed)
  z   <- rbinom(n, 1, 0.5)
  cls <- 1L + rbinom(n, 1, plogis(-0.4 + 1.0 * z))
  p   <- rbind(rep(0.85, 6), rep(0.15, 6))
  X   <- t(sapply(cls, function(k) rbinom(6, 1, p[k, ])))
  y1  <- c(0, 2)[cls] + 0.5 * z + rnorm(n, sd = c(1, 1.6)[cls])
  y2  <- rbinom(n, 1, plogis(c(-1, 0.5)[cls] - 0.7 * z))
  list(X = X, d = data.frame(z = z, y1 = y1, y2 = y2))
}

.joint_fit <- function(s, correction = "ML", ...) {
  fit <- fit_mixture(s$X, n_classes = 2, measurement = "binary", n_init = 5,
                     random_state = 1, n_cores = 1)
  suppressMessages(add_outcome(fit, outcome = s$d[c("y1", "y2")],
                               covariates = s$d["z"], predictors = s$d["z"],
                               correction = correction, ...))
}

test_that("the joint model counts its parameters and reproduces its own log-likelihood", {
  s <- .joint_sim()
  j <- .joint_fit(s, variances = "class_specific", assignment = "modal",
                  se = "hessian")
  # (K-1)*2 class regression + (K intercepts + 1 slope + K variances) + (K + 1)
  expect_equal(n_parameters(j$sm), 10L)

  # The step-3 log-likelihood written out by hand from the fitted parameters.
  fit <- fit_mixture(s$X, n_classes = 2, measurement = "binary", n_init = 5,
                     random_state = 1, n_cores = 1)
  r   <- exp(fit$log_resp)
  a   <- max.col(r, ties.method = "first")
  A   <- diag(2)[a, ]
  C   <- t(r) %*% A
  C   <- C / rowSums(C)
  m   <- j$sm$models
  eta <- cbind(1, s$d$z) %*% t(m$predictor$parameters$beta)
  pk  <- exp(eta) / rowSums(exp(eta))
  b1  <- m$distal$parameters$beta_pooled
  v1  <- as.vector(m$distal$parameters$covariances)
  b2  <- m$distal2$parameters$beta_pooled
  f   <- sapply(1:2, function(k) {
    dnorm(s$d$y1, b1[k] + b1[3] * s$d$z, sqrt(v1[k])) *
      dbinom(s$d$y2, 1, plogis(b2[k] + b2[3] * s$d$z))
  })
  ll <- sum(log(rowSums(pk * f * t(C[, a]))))
  expect_equal(j$metrics$ll, ll, tolerance = 1e-8)
  expect_true(v1[1] != v1[2])

  se <- sqrt(diag(j$sm$parameters$vcov_joint))
  expect_length(se, 10L)
  expect_true(all(is.finite(se) & se > 0))
})

test_that("the joint BCH model maximises its weighted log-likelihood and reports the case sandwich", {
  s  <- .joint_sim()
  jh <- .joint_fit(s, correction = "BCH", variances = "class_specific",
                   assignment = "modal", se = "hessian")
  jr <- .joint_fit(s, correction = "BCH", variances = "class_specific",
                   assignment = "modal", se = "robust")
  expect_equal(n_parameters(jh$sm), 10L)

  # The BCH weights and the weighted log-likelihood written out by hand.
  fit <- fit_mixture(s$X, n_classes = 2, measurement = "binary", n_init = 5,
                     random_state = 1, n_cores = 1)
  r   <- exp(fit$log_resp)
  A   <- diag(2)[max.col(r, ties.method = "first"), ]
  C   <- t(A) %*% r
  C   <- sweep(C, 2, colSums(r), "/")
  dw  <- A %*% t(solve(C))
  m   <- jh$sm$models
  eta <- cbind(1, s$d$z) %*% t(m$predictor$parameters$beta)
  lpk <- eta - log(rowSums(exp(eta)))
  b1  <- m$distal$parameters$beta_pooled
  v1  <- as.vector(m$distal$parameters$covariances)
  b2  <- m$distal2$parameters$beta_pooled
  lf  <- sapply(1:2, function(k) {
    dnorm(s$d$y1, b1[k] + b1[3] * s$d$z, sqrt(v1[k]), log = TRUE) +
      dbinom(s$d$y2, 1, plogis(b2[k] + b2[3] * s$d$z), log = TRUE)
  })
  expect_equal(jh$metrics$ll, sum(dw * (lpk + lf)), tolerance = 1e-8)

  # "hessian" and "robust" both give the case sandwich under BCH.
  expect_equal(jh$sm$parameters$vcov_joint, jr$sm$parameters$vcov_joint)
  expect_match(jh$sm$parameters$V_method, "BCH")
  se <- sqrt(diag(jh$sm$parameters$vcov_joint))
  expect_true(all(is.finite(se) & se > 0))

  # "corrected" adds step 1's uncertainty through the BCH weights: same
  # estimates, and a positive semi-definite increment over the sandwich.
  jc <- .joint_fit(s, correction = "BCH", variances = "class_specific",
                   assignment = "modal", se = "corrected")
  expect_equal(jc$metrics$ll, jr$metrics$ll)
  expect_match(jc$sm$parameters$V_method, "Bakk-Oberski-Vermunt.*BCH")
  dV <- jc$sm$parameters$vcov_joint - jr$sm$parameters$vcov_joint
  expect_gt(min(eigen(dV, symmetric = TRUE, only.values = TRUE)$values),
            -1e-8 * max(abs(dV)))
  expect_gt(max(diag(dV)), 0)
})

test_that("a lone BCH block takes the same step-1 term as the joint model", {
  s   <- .joint_sim()
  fit <- fit_mixture(s$X, n_classes = 2, measurement = "binary", n_init = 5,
                     random_state = 1, n_cores = 1)
  y_of <- function(se, assignment = "proportional") suppressMessages(add_outcome(
    fit, outcome = s$d$y1, correction = "BCH", assignment = assignment, se = se))
  z_of <- function(se) suppressWarnings(suppressMessages(add_covariates(
    fit, predictors = s$d["z"], correction = "BCH", se = se)))

  # A distal outcome alone: same means, and the corrected covariance of the
  # means exceeds the case sandwich by a positive semi-definite term.
  yr <- y_of("robust"); yc <- y_of("corrected")
  expect_equal(yc$sm$parameters$means, yr$sm$parameters$means)
  expect_match(yc$sm$parameters$V_method, "Bakk-Oberski-Vermunt.*BCH")
  dV <- yc$sm$parameters$Sigma_mu - yr$sm$parameters$Sigma_mu
  expect_gt(min(eigen(dV, symmetric = TRUE, only.values = TRUE)$values),
            -1e-8 * max(abs(dV)))
  expect_gt(max(diag(dV)), 0)
  # Modal assignment takes the term too.
  dVm <- y_of("corrected", "modal")$sm$parameters$Sigma_mu -
    y_of("robust", "modal")$sm$parameters$Sigma_mu
  expect_gt(max(diag(dVm)), 0)

  # Class predictors alone: same coefficients, and the corrected covariance is
  # attached where summary() and confint() read it.
  zr <- z_of("robust"); zc <- z_of("corrected")
  expect_equal(zc$sm$parameters$beta, zr$sm$parameters$beta)
  expect_match(zc$sm$parameters$V_method, "Bakk-Oberski-Vermunt.*BCH")
  expect_equal(sum(diag(zc$sm$parameters$V_robust) > 0), 2L)
})

test_that("each outcome can be contrasted and summarised", {
  s <- .joint_sim()
  j <- .joint_fit(s)
  cy1 <- outcome_contrasts(j)
  cy2 <- outcome_contrasts(j, outcome = "y2")
  expect_equal(attr(cy1, "outcome"), "y1")
  expect_equal(attr(cy2, "outcome"), "y2")
  expect_equal(attr(cy2, "outcome_type"), "categorical")
  expect_true(all(is.finite(c(cy1$se, cy2$se))))
  expect_error(outcome_contrasts(j, outcome = "nope"), "one of this fit")

  txt <- capture.output(sm <- summary(j))
  expect_true(any(grepl("Distal outcome 2 of 2: y2", txt)))
  expect_named(sm$outcomes, c("y1", "y2"))
})

test_that("effect sizes beside class predictors weigh the classes by their average probability", {
  s   <- .joint_sim()
  fit <- fit_mixture(s$X, n_classes = 2, measurement = "binary", n_init = 5,
                     random_state = 1, n_cores = 1)
  j <- suppressMessages(add_outcome(fit, s$d$y1, predictors = s$d["z"],
                                    variances = "class_specific",
                                    correction = "ML", se = "hessian"))
  oc <- outcome_contrasts(j, effect_size = TRUE)
  o  <- j$sm$models$distal$parameters
  B  <- j$sm$models$predictor$parameters$beta
  Z  <- cbind(1, s$d$z)
  pk_of <- function(B) { e <- exp(Z %*% t(B)); colMeans(e / rowSums(e)) }
  expect_equal(o$pk_step3, pk_of(B), tolerance = 1e-12)
  expect_equal(oc$d, (o$means[2, 1] - o$means[1, 1]) /
                 sqrt(mean(o$covariances[, 1])), tolerance = 1e-8)
  # The sizes' covariance is the delta method over the free class-regression
  # row; the means' block is the means' own covariance.
  V  <- j$sm$parameters$vcov_joint
  a  <- .covariate_anchor(B); fr <- setdiff(1:2, a)
  G  <- vapply(1:2, function(dd) {
    h <- 1e-6; Bp <- B; Bm <- B
    Bp[fr, dd] <- Bp[fr, dd] + h; Bm[fr, dd] <- Bm[fr, dd] - h
    (pk_of(Bp) - pk_of(Bm)) / (2 * h)
  }, numeric(2))
  expect_equal(o$V_pmv[1:2, 1:2], G %*% V[1:2, 1:2] %*% t(G), tolerance = 1e-6)
  expect_equal(o$V_pmv[3:4, 3:4], o$Sigma_mu, tolerance = 1e-10)
  expect_true(attr(oc, "omega")$standardized$se > 0 && oc$d_se > 0)
})

test_that("the sandwich and the Hessian share the estimates", {
  s  <- .joint_sim()
  jh <- .joint_fit(s, se = "hessian")
  jr <- .joint_fit(s, se = "robust")
  expect_equal(jh$metrics$ll, jr$metrics$ll)
  expect_false(isTRUE(all.equal(jh$sm$parameters$vcov_joint,
                                jr$sm$parameters$vcov_joint)))
})

test_that("the corrected variance adds step 1's uncertainty to the sandwich", {
  s  <- .joint_sim()
  jr <- .joint_fit(s, assignment = "modal", se = "robust")
  jc <- .joint_fit(s, assignment = "modal", se = "corrected")
  expect_equal(jr$metrics$ll, jc$metrics$ll)
  expect_match(jc$sm$parameters$V_method, "Bakk-Oberski-Vermunt")
  # The step-1 term J D1 J' is positive semi-definite.
  dV <- jc$sm$parameters$vcov_joint - jr$sm$parameters$vcov_joint
  expect_gt(min(eigen(dV, symmetric = TRUE, only.values = TRUE)$values),
            -1e-8 * max(abs(dV)))
  expect_gt(max(diag(dV)), 0)
})

test_that("unsupported combinations are refused", {
  s   <- .joint_sim(n = 200)
  fit <- fit_mixture(s$X, n_classes = 2, measurement = "binary", n_init = 2,
                     random_state = 1, n_cores = 1)
  expect_error(add_outcome(fit, s$d$y1, predictors = s$d$z,
                           correction = "none"), "not yet available")
  expect_error(add_outcome(fit, s$d$y1, predictors = s$d$z, steps = 2),
               "three-step")
  # A categorical outcome has no variance to split.
  expect_error(suppressMessages(
    add_outcome(fit, factor(s$d$y2), variances = "class_specific")),
    "class_specific")
})

test_that("a continuous class_specific outcome joins the joint model as its named form", {
  s   <- .joint_sim(n = 300)
  fit <- fit_mixture(s$X, n_classes = 2, measurement = "binary", n_init = 2,
                     random_state = 1, n_cores = 1)
  a <- suppressMessages(add_outcome(fit, s$d$y1, covariates = s$d["z"],
                                    predictors = s$d$z,
                                    slopes = "class_specific"))
  b <- suppressMessages(add_outcome(fit, s$d$y1, covariates = s$d["z"],
                                    predictors = s$d$z, slopes = "z"))
  expect_equal(a$sm$models$distal$parameters$beta_pooled,
               b$sm$models$distal$parameters$beta_pooled)
  expect_equal(a$sm$parameters$vcov_joint, b$sm$parameters$vcov_joint)
})

test_that("a categorical outcome with class-specific slopes joins the joint model", {
  # x -> class -> y2 with a class-specific direct effect of z: the
  # class-as-mediator model. Priors off, so the step-3 objective is the plain
  # log-likelihood written out below.
  s   <- .joint_sim()
  fit <- fit_mixture(s$X, n_classes = 2, measurement = "binary", n_init = 5,
                     random_state = 1, n_cores = 1,
                     bayes_constants = list(categorical = 0, latent = 0))
  j <- suppressMessages(add_outcome(fit, factor(s$d$y2), covariates = s$d["z"],
                                    predictors = s$d["z"],
                                    slopes = "class_specific", correction = "ML",
                                    assignment = "modal", se = "hessian"))
  m <- j$sm$models
  expect_s3_class(m$distal, "distal_regression")

  r <- exp(fit$log_resp)
  a <- max.col(r, ties.method = "first")
  C <- t(r) %*% diag(2)[a, ]
  C <- C / rowSums(C)
  anchor <- which(rowSums(abs(m$predictor$parameters$beta)) == 0)
  ll_at <- function(th) {
    B <- matrix(0, 2, 2); B[-anchor, ] <- th[1:2]
    eta <- cbind(1, s$d$z) %*% t(B)
    pk  <- exp(eta) / rowSums(exp(eta))
    f   <- sapply(1:2, function(k) {
      p <- plogis(th[2 + 2 * k - 1] + th[2 + 2 * k] * s$d$z)
      ifelse(s$d$y2 == 1, p, 1 - p)
    })
    sum(log(rowSums(pk * f * t(C[, a]))))
  }
  th <- unlist(lapply(m, mixtureEM:::.nested_block_pack), use.names = FALSE)
  expect_length(th, 6L)
  expect_equal(j$metrics$ll, ll_at(th), tolerance = 1e-8)
  # The joint variance is the inverse curvature of that log-likelihood, in the
  # packed order: class regression, then class 1's (intercept, slope), class 2's.
  V <- solve(-stats::optimHess(th, ll_at))
  expect_equal(unname(j$sm$parameters$vcov_joint), V, tolerance = 1e-4)

  # summary() tests the slopes equal across classes from the joint covariance.
  capture.output(sm <- summary(j))
  tst <- sm$outcome$slope_tests
  d   <- th[6] - th[4]
  W   <- d^2 / (V[6, 6] + V[4, 4] - 2 * V[4, 6])
  expect_equal(tst$term, "z")
  expect_equal(tst$df, 1L)
  expect_equal(tst$chi2, W, tolerance = 1e-4)

  # A continuous outcome's class-specific slopes carry the covariate's name,
  # so outcome_contrasts() finds them by `term`.
  jc <- suppressMessages(add_outcome(fit, s$d$y1, covariates = s$d["z"],
                                     predictors = s$d["z"],
                                     slopes = "class_specific"))
  expect_true(all(c("z:Class1", "z:Class2") %in%
                    colnames(jc$sm$models$distal$parameters$beta_pooled)))
  oc <- outcome_contrasts(jc, term = "z")
  expect_equal(nrow(oc), 1L)
})

test_that("variances = \"equal\" is the one-variance model", {
  s   <- .joint_sim(n = 300)
  fit <- fit_mixture(s$X, n_classes = 2, measurement = "binary", n_init = 2,
                     random_state = 1, n_cores = 1)
  o <- suppressMessages(add_outcome(fit, s$d$y1, covariates = s$d["z"]))
  v <- o$sm$parameters$covariances
  expect_equal(v[1], v[2])
  expect_equal(n_parameters(o$sm), ncol(o$sm$parameters$beta_pooled) + 1L)
})

test_that("the class regression carries the predictors' names, a factor as one term", {
  s <- .joint_sim()
  set.seed(2)
  s$d$g <- factor(sample(c("a", "b", "c"), nrow(s$d), TRUE))
  fit <- fit_mixture(s$X, n_classes = 2, measurement = "binary", n_init = 5,
                     random_state = 1, n_cores = 1)
  terms_of <- function(...) {
    j <- suppressMessages(suppressWarnings(add_outcome(fit, outcome = s$d$y1, ...)))
    list(j = j, names = colnames(j$sm$models$predictor$parameters$beta),
         terms = j$sm$models$predictor$parameters$terms,
         printed = { capture.output(sm <- summary(j)); sm$coefficients$term })
  }
  r <- terms_of(predictors = s$d[c("z", "g")])
  expect_equal(r$names, c("Intercept", "z", "g.b", "g.c"))
  expect_equal(r$terms, c("Intercept", "z", "g", "g"))
  expect_equal(r$printed, c("Intercept", "z", "g.b", "g.c"))
  # The factor is tested as one term with two degrees of freedom.
  out <- capture.output(summary(r$j))
  expect_true(any(grepl("^  g +[0-9.]+ +2 ", out)))
  expect_equal(terms_of(predictors = ~ z * g, data = s$d)$printed,
               c("Intercept", "z", "gb", "gc", "z:gb", "z:gc"))
  expect_equal(terms_of(predictors = s$d$z)$names, c("Intercept", "z"))
})

test_that("a categorical outcome's prior curvature enters the joint step 3", {
  # Under the default prior the categorical block is a penalised fit, so its
  # Dirichlet prior's curvature belongs in the bread: the helper equals the
  # prior's second differences over the block's packed coefficients.
  s <- .joint_sim()
  fit <- fit_mixture(s$X, n_classes = 2, measurement = "binary", n_init = 5,
                     random_state = 1, n_cores = 1)
  y3 <- factor(cut(s$d$y1, 3, labels = FALSE))
  j  <- suppressMessages(add_outcome(fit, y3, predictors = s$d["z"]))
  m  <- Filter(function(b) inherits(b, "distal_categorical"), j$sm$models)[[1]]
  pr <- mixtureEM:::.qn_sm_prior(m, as.matrix(as.integer(y3)))
  par <- mixtureEM:::.nested_block_pack(m)
  f  <- function(v) pr(mixtureEM:::.nested_block_unpack(m, v))
  Hn <- mixtureEM:::.step1_fd_hessian(f, par)
  Ha <- mixtureEM:::.nested_cat_prior_hessian(m, as.matrix(as.integer(y3)))
  expect_true(any(abs(Ha) > 1e-3))
  expect_lt(max(abs(Ha - Hn)), 1e-5)
  # With the prior off the term is zero, and plain ML is unchanged.
  m0 <- m; m0$bayes_constants <- list(categorical = 0)
  expect_true(all(mixtureEM:::.nested_cat_prior_hessian(m0, as.matrix(as.integer(y3))) == 0))
})
