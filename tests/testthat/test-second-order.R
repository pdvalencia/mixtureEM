# fit_gmm(second_order = ): curve-of-factors and factor-of-curves growth
# mixtures (R/second_order.R).

.sog_sim <- function(type, n, seed, miss = 0) {
  set.seed(seed)
  ts <- c(0, 1, 3, 4, 6); J <- 3; Tn <- 5
  cl <- sample(2, n, TRUE, c(.6, .4))
  A  <- rbind(c(2, 0), c(3, .3))
  P2 <- matrix(c(.3, .02, .02, .02), 2)
  X  <- matrix(0, n, J * Tn)
  eta <- A[cl, ] + matrix(rnorm(2 * n), n) %*% chol(P2)
  if (type == "cf") {
    lam <- c(1, .8, .6); nu <- c(0, .5, 1)
    for (t in seq_len(Tn)) {
      f <- eta[, 1] + ts[t] * eta[, 2] + rnorm(n, 0, .45)
      for (j in seq_len(J))
        X[, (t - 1) * J + j] <- nu[j] + lam[j] * f + rnorm(n, 0, .6)
    }
  } else {
    g <- c(1, .8, .6); k <- rbind(c(0, 0), c(.3, .05), c(.5, -.02))
    for (j in seq_len(J)) {
      i <- k[j, 1] + g[j] * eta[, 1] + rnorm(n, 0, .3)
      s <- k[j, 2] + g[j] * eta[, 2] + rnorm(n, 0, .15)
      for (t in seq_len(Tn)) X[, (t - 1) * J + j] <- i + ts[t] * s + rnorm(n, 0, .6)
    }
  }
  if (miss > 0) X[cbind(seq_len(n), sample(4:15, n, TRUE))][runif(n) < miss] <- NA
  colnames(X) <- as.vector(t(outer(1:5, c("DEP", "ANX", "HOS"),
                                   function(t, d) paste0(d, "_", t))))
  X
}

.sog_fit <- function(X, type, ...)
  fit_gmm(X, n_classes = 2, times = 5, time_scores = c(0, 1, 3, 4, 6),
          second_order = type,
          bayes_constants = list(categorical = 0, latent = 0, variances = 0),
          n_init = 4, random_state = 3, n_cores = 1, family = "gaussian", ...)

# The log-likelihood rebuilt from the second-order parameters alone.
.sog_manual_ll <- function(fit) {
  mm <- fit$mm; K <- mm$n_components
  lay <- .sog_lay(mm)
  pt <- .sog_parts(mm$sog, lay, .sog_get(mm, lay), K, mm$theta_pairs)
  X <- as.matrix(fit$data)
  d <- vapply(seq_len(K), function(k) {
    mo <- .sog_moments(pt, k)
    vapply(seq_len(nrow(X)), function(i) {
      o <- which(!is.na(X[i, ]))
      ch <- chol(mo$Sig[o, o])
      z <- backsolve(ch, X[i, o] - mo$mu[o], transpose = TRUE)
      log(fit$weights[k]) - sum(log(diag(ch))) - sum(z^2) / 2 - length(o) * log(2 * pi) / 2
    }, 0)
  }, numeric(nrow(X)))
  m <- apply(d, 1, max)
  sum(m + log(rowSums(exp(d - m))))
}

test_that("a curve of factors reproduces its own likelihood and counts its parameters", {
  X <- .sog_sim("cf", 300, 11)
  fit <- .sog_fit(X, "curve_of_factors")
  expect_s3_class(fit, "gmm")
  # 2 loadings, 2 intercepts, 2 x 2 growth means, Psi2's 3, 5 occasion-factor
  # residual variances, 15 residual variances, 1 class logit.
  expect_equal(as.integer(fit$metrics$n_params), 32L)
  expect_lt(abs(.sog_manual_ll(fit) - fit$metrics$ll), 1e-6)
  so <- fit$growth$second_order
  expect_equal(unname(so$loading[1, "DEP"]), 1)
  expect_equal(unname(so$intercept[1, "DEP"]), 0)
  # Sorted by size, and the growth means travelled with their classes.
  expect_true(fit$weights[1] >= fit$weights[2])
  expect_lt(abs(so$means[1, "intercept"] - 2), 0.3)
})

test_that("a factor of curves with missing items reproduces its own likelihood", {
  X <- .sog_sim("fc", 300, 12, miss = 0.5)
  expect_true(anyNA(X))
  # A boundary estimate on so small a sample is not what this test is about.
  fit <- suppressWarnings(.sog_fit(X, "factor_of_curves"))
  # 2 second-order loadings, 4 factor intercepts, 4 growth means, Psi2's 3,
  # Psi1's 6 variances and 3 covariances, 15 residual variances, 1 logit.
  expect_equal(as.integer(fit$metrics$n_params), 38L)
  expect_lt(abs(.sog_manual_ll(fit) - fit$metrics$ll), 1e-6)
})

test_that("a factor of curves can drop each outcome's own growth-factor covariance", {
  X <- .sog_sim("fc", 300, 12)
  cons <- data.frame(parameter = "factor_covariance", item = c("DEP", "ANX", "HOS"), value = 0)
  fit <- suppressWarnings(.sog_fit(X, "factor_of_curves", constraints = cons))
  # The 38 parameters of the full model less Psi1's 3 covariances.
  expect_equal(as.integer(fit$metrics$n_params), 35L)
  expect_null(fit$growth$second_order$psi1_cov)
  expect_lt(abs(.sog_manual_ll(fit) - fit$metrics$ll), 1e-6)
  # One outcome only: the other two keep theirs.
  fit1 <- suppressWarnings(.sog_fit(X, "factor_of_curves", constraints = cons[2, ]))
  expect_equal(as.integer(fit1$metrics$n_params), 37L)
  expect_equal(ncol(fit1$growth$second_order$psi1_cov), 2L)
})

test_that("only class-specific growth variances refill the staged search until enough admissible starts stand", {
  X <- .sog_sim("cf", 200, 21)
  st <- function(psi, re = "intercept_slope")
    suppressWarnings(.sog_fit(X, "curve_of_factors", psi = psi, random_effects = re))$mm$em_stage1
  expect_identical(st("variances")$refill, "until_kept")
  expect_identical(st("free")$refill, "until_kept")
  expect_null(st("equal")$refill)
  expect_null(st("variances", "none")$refill)
})

test_that("a winner is still climbing only when unconverged with a steep finish gradient", {
  st <- function(conv, g) list(converged = conv,
                               qn_finish = if (!is.null(g)) list(max_gradient = g))
  expect_false(.em_still_climbing(NULL))
  expect_false(.em_still_climbing(st(TRUE, 5206)))
  expect_false(.em_still_climbing(st(FALSE, 0.023)))
  expect_true(.em_still_climbing(st(FALSE, 5206)))
  expect_true(.em_still_climbing(st(FALSE, NULL)))
  expect_true(.em_still_climbing(st(FALSE, NaN)))
})

test_that("only class-specific growth variances run a thin start on before the finish", {
  X <- .sog_sim("fc", 300, 12)
  fit <- function(psi) suppressWarnings(.sog_fit(X, "factor_of_curves", psi = psi))
  eq <- fit("equal")
  expect_null(.em_slide_check(list(mm = eq$mm), X))
  cv <- fit("variances")
  chk <- .em_slide_check(list(mm = cv$mm), as.matrix(cv$data))
  expect_true(is.function(chk))
  # No class of this fit is anywhere near the line.
  expect_false(chk(list(mm = cv$mm, sample_weights = cv$sample_weights)))
  # With the line raised above every class, every start still climbing at the
  # hand-off is run on with plain EM before it is judged; on data with a
  # proper maximum the run-on converges there, and the search ends where it
  # ended without it.
  local_mocked_bindings(.one_score_ratio = 2)
  on <- fit("variances")
  expect_gt(on$n_iter, 50)   # past em_finish_after: the run-on ran
  expect_lt(abs(on$metrics$ll - cv$metrics$ll), 1e-3)
  expect_true(isTRUE(on$converged))
})

test_that("growth_estimates() leaves only the fixed marker values without a standard error", {
  X <- .sog_sim("cf", 300, 13)
  fit <- .sog_fit(X, "curve_of_factors",
                  residual_covariances = list(c("DEP@T1", "DEP@T2")))
  ge <- growth_estimates(fit, "hessian")
  fixed <- ge$parameter %in% c("loading", "intercept") & ge$item == "DEP"
  expect_true(all(is.na(ge$se[fixed])))
  est <- !fixed & ge$parameter != "fitted"
  expect_true(all(is.finite(ge$se[est]) & ge$se[est] > 0))
  expect_true("residual_covariance" %in% ge$parameter)
  expect_output(print(fit), "curve of factors")
})

test_that("a second-order start seeds its classes on cases or spreads them, reproducibly", {
  X <- .sog_sim("fc", 200, 15)
  fit <- .sog_fit(X, "factor_of_curves")
  mm <- fit$mm; Xd <- as.matrix(fit$data)
  fac <- .sn_case_factors(mm$sog$L1f, Xd)$fac[, seq_len(mm$sog$m2), drop = FALSE]
  on_case <- vapply(1:40, function(s) {
    A <- .sog_init(mm, Xd, random_state = s)$parameters$sog_alpha
    all(apply(A, 1, function(a) any(colSums(abs(t(fac) - a)) < 1e-10, na.rm = TRUE)))
  }, logical(1))
  # Both kinds occur: class means on cases' own growth factors, and spread.
  expect_true(any(on_case) && any(!on_case))
  a1 <- .sog_init(mm, Xd, random_state = 7)$parameters$sog_alpha
  expect_identical(a1, .sog_init(mm, Xd, random_state = 7)$parameters$sog_alpha)
})

test_that("a second-order step 1's curvature and scores in closed form equal their differences", {
  X <- .sog_sim("fc", 300, 16, miss = 0.3)
  fit <- suppressWarnings(.sog_fit(X, "factor_of_curves"))
  Xd <- as.matrix(fit$data); w <- rep(1, nrow(Xd)); par <- .step1_pack(fit)
  Hc <- .step1_closed_hessian(fit, Xd, par, w)
  Hf <- .step1_fd_hessian(function(v) sum(.step1_ll_case(fit, Xd, v)), par)
  expect_lt(max(abs(Hc - Hf)) / max(abs(Hf)), 5e-3)
  Sc <- .step1_case_scores(fit, Xd, par, w)
  h <- .step1_fd_step * pmax(1, abs(par))
  Sf <- vapply(seq_along(par), function(m) {
    a <- par; a[m] <- a[m] + h[m]; b <- par; b[m] <- b[m] - h[m]
    (.step1_ll_case(fit, Xd, a) - .step1_ll_case(fit, Xd, b)) / (2 * h[m])
  }, numeric(nrow(Xd)))
  expect_lt(max(abs(Sc - Sf)) / max(abs(Sf)), 1e-5)
})

test_that("the class moments' Jacobians written out equal their complex-step values", {
  X <- .sog_sim("cf", 300, 15)
  tie <- data.frame(parameter = c("intercept", rep("variance", 3), "variance"),
                    item = c("ANX@T1", "ANX@T1", "ANX@T4", "ANX@T5", "HOS@T1"),
                    label = c("anx1", "v1", "v1", "v1", NA),
                    value = c(NA, NA, NA, NA, 0.36))
  fits <- list(
    suppressWarnings(.sog_fit(X, "curve_of_factors", psi = "variances", constraints = tie)),
    suppressWarnings(.sog_fit(.sog_sim("fc", 300, 16, miss = 0.3), "factor_of_curves",
                              psi = "free",
                              residual_covariances = list(c("DEP@T1", "ANX@T1"),
                                                          c("ANX@T2", "HOS@T2")))))
  set.seed(4)
  for (fit in fits) for (nat in c(FALSE, TRUE)) {
    ms <- fit$mm; lay <- .sog_lay(ms); u <- .sog_get(ms, lay)
    if (nat) {
      ms$sog$theta_nat <- TRUE
      i <- lay$off[["theta"]] + seq_len(lay$size[["theta"]]); u[i] <- exp(2 * u[i])
    }
    u <- u + rnorm(length(u), sd = 0.02)
    a <- .sog_jacobians(ms, u, lay); b <- .sog_jacobians_cs(ms, u, lay)
    for (k in seq_along(a$Jm)) {
      expect_equal(a$Jm[[k]], b$Jm[[k]], tolerance = 1e-12)
      expect_equal(a$JS[[k]], b$JS[[k]], tolerance = 1e-12)
    }
  }
})

test_that("class predictors and distal outcomes ride a second-order fit", {
  X <- .sog_sim("cf", 300, 17)
  set.seed(5); x <- rnorm(300); d <- rnorm(300); u <- rbinom(300, 1, .5)
  fit <- .sog_fit(X, "curve_of_factors")
  # One step: the class regression at zero is the step-1 model, so the
  # maximum with it can only be higher.
  one <- .sog_fit(X, "curve_of_factors", predictors = data.frame(x = x), n_steps = 1)
  expect_equal(one$n_steps, 1)
  expect_gte(one$metrics$ll, fit$metrics$ll - 1e-6)
  # Three steps: the corrected variance adds step 1's uncertainty to the
  # same estimates.
  h <- suppressMessages(add_covariates(fit, data.frame(x = x), assignment = "modal",
                                       se = "hessian"))
  co <- suppressMessages(add_covariates(fit, data.frame(x = x), assignment = "modal"))
  expect_equal(co$sm$parameters$beta, h$sm$parameters$beta)
  free <- seq_len(2) # the first class's intercept and slope; the second is the anchor
  expect_true(all(diag(co$sm$parameters$V_robust)[free] > diag(h$sm$parameters$V_robust)[free]))
  du <- suppressMessages(suppressWarnings(add_outcome(fit, d, outcome_type = "continuous",
                                                      correction = "ML", assignment = "modal")))
  bc <- suppressMessages(add_outcome(fit, d, outcome_type = "continuous", correction = "BCH"))
  uu <- suppressMessages(suppressWarnings(add_outcome(fit, u, outcome_type = "categorical",
                                                      correction = "ML", assignment = "modal")))
  expect_true(all(is.finite(c(du$sm$parameters$ses, bc$sm$parameters$ses,
                              uu$sm$parameters$hessian))))
})

test_that("second_order refuses what it does not cover, in words", {
  X <- .sog_sim("cf", 60, 14)
  expect_error(fit_gmm(X[, 3 * (0:4) + 1, drop = FALSE], times = 5,
                       second_order = "curve_of_factors", family = "gaussian"), "several outcomes")
  expect_error(fit_gmm(X, times = 5, second_order = "curves", family = "gaussian"), "curve_of_factors")
  expect_error(fit_gmm(X, times = 5, second_order = "curve_of_factors",
                       residual_equal = FALSE, family = "gaussian"), "residual_equal = TRUE")
  expect_error(fit_gmm(X, times = 5, second_order = "curve_of_factors",
                       random_effects = "intercept_DEP", family = "gaussian"), "keyword")
})

test_that("constraints frees one occasion's intercept and ties residual variances", {
  X <- .sog_sim("cf", 400, 15)
  X[, 2] <- X[, 2] + 0.5                       # ANX's intercept at the first occasion
  free <- data.frame(parameter = "intercept", item = "ANX@T1", label = "anx1")
  fit <- .sog_fit(X, "curve_of_factors", constraints = free)
  expect_equal(as.integer(fit$metrics$n_params), 33L)
  expect_lt(abs(.sog_manual_ll(fit) - fit$metrics$ll), 1e-6)
  so <- fit$growth$second_order
  expect_equal(colnames(so$intercept)[1:3], c("DEP@T1", "ANX@T1", "HOS@T1"))
  expect_lt(abs(so$intercept[1, "ANX@T1"] - 1.0), 0.15)
  expect_lt(abs(so$intercept[1, "ANX@T2"] - 0.5), 0.15)
  expect_equal(unname(so$intercept[1, "ANX@T3"]), unname(so$intercept[1, "ANX@T5"]))
  expect_gt(fit$metrics$ll, .sog_fit(X, "curve_of_factors")$metrics$ll + 10)
  ge <- growth_estimates(fit)
  expect_true(is.finite(ge$se[ge$parameter == "intercept" & ge$item == "ANX@T1"][1]))

  tie <- data.frame(parameter = "variance", item = c("ANX@T1", "ANX@T4", "ANX@T5"),
                    label = "v1")
  fix <- data.frame(parameter = "variance", item = "HOS@T1", value = 0.36)
  both <- rbind(cbind(tie, value = NA), cbind(fix, label = NA))
  ft <- .sog_fit(X, "curve_of_factors", constraints = rbind(cbind(free, value = NA), both))
  expect_equal(as.integer(ft$metrics$n_params), 33L - 2L - 1L)
  rv <- ft$growth$second_order$residual_variance[1, ]
  expect_equal(unname(rv["ANX@T1"]), unname(rv["ANX@T4"]))
  expect_equal(unname(rv["ANX@T1"]), unname(rv["ANX@T5"]))
  expect_equal(unname(rv["HOS@T1"]), 0.36)
  expect_lt(abs(.sog_manual_ll(ft) - ft$metrics$ll), 1e-6)

  # A table that restates the model's own groups is no constraint at all.
  same <- data.frame(parameter = "intercept", item = paste0("ANX@T", 1:5), label = "a")
  a <- .sog_fit(X, "curve_of_factors", constraints = same)
  b <- .sog_fit(X, "curve_of_factors")
  expect_equal(a$metrics$ll, b$metrics$ll, tolerance = 1e-8)
  expect_equal(as.integer(a$metrics$n_params), as.integer(b$metrics$n_params))
})

test_that("second-order constraints refuse what they do not cover, in words", {
  X <- .sog_sim("cf", 60, 16)
  go <- function(cons, type = "curve_of_factors")
    fit_gmm(X, times = 5, second_order = type, constraints = cons, n_init = 1, family = "gaussian")
  row <- data.frame(parameter = "intercept", item = "ANX@T1", label = "x")
  expect_error(go(cbind(row, class = 1)), "names no class")
  expect_error(go(row, "factor_of_curves"), "on a factor of curves a row is")
  fcv <- data.frame(parameter = "factor_covariance", item = "ANX", value = 0)
  expect_error(go(fcv), "on a curve of factors a row is")
  expect_error(go(transform(fcv, item = "ANX@T1"), "factor_of_curves"), "names an outcome")
  expect_error(go(transform(fcv, value = 0.1), "factor_of_curves"), "value = 0")
  expect_error(go(transform(row, item = "ANX@T9")), "not a column")
  expect_error(go(cbind(row, value = 1)), "not both")
  expect_error(go(transform(row, parameter = "mean")), "intercept")
  expect_error(go(rbind(row, data.frame(parameter = "loading", item = "HOS@T2", label = "x"))),
               "one kind")
  expect_error(go(data.frame(parameter = "variance", item = "ANX@T5", value = -0.1)),
               "zero or above")
})

test_that("a residual variance whose maximum is below zero is estimated there, and fixing it at zero is the remedy", {
  # ANX at the last occasion is measured without error of its own, so the
  # maximum puts its residual variance a little below zero.
  set.seed(23); n <- 300
  ts <- c(0, 1, 3, 4, 6)
  cl  <- sample(2, n, TRUE, c(.6, .4))
  eta <- rbind(c(2, 0), c(3, .3))[cl, ] +
    matrix(rnorm(2 * n), n) %*% chol(matrix(c(.3, .02, .02, .02), 2))
  X <- matrix(0, n, 15)
  for (t in 1:5) {
    f <- eta[, 1] + ts[t] * eta[, 2] + rnorm(n, 0, .45)
    for (j in 1:3)
      X[, (t - 1) * 3 + j] <- c(0, .5, 1)[j] + c(1, .8, .6)[j] * f +
        rnorm(n, 0, if (t == 5 && j == 2) 0 else .6)
  }
  colnames(X) <- as.vector(t(outer(1:5, c("DEP", "ANX", "HOS"),
                                   function(t, d) paste0(d, "_", t))))
  w <- character(0)
  fit <- withCallingHandlers(.sog_fit(X, "curve_of_factors"),
    warning = function(cw) { w <<- c(w, conditionMessage(cw)); invokeRestart("muffleWarning") })
  rv <- fit$growth$second_order$residual_variance[1, ]
  expect_lt(rv[["ANX@T5"]], 0)
  expect_true(all(rv[names(rv) != "ANX@T5"] > 0.2))
  expect_equal(as.integer(fit$metrics$n_params), 32L)
  expect_lt(abs(.sog_manual_ll(fit) - fit$metrics$ll), 1e-6)
  hit <- grep("estimated below zero", w, value = TRUE)
  expect_length(hit, 1L)
  expect_match(hit, "ANX@T5", fixed = TRUE)
  ge <- growth_estimates(fit)
  se <- ge$se[ge$parameter == "residual_variance" & ge$item == "ANX@T5"]
  expect_true(length(se) >= 1L && all(is.finite(se) & se > 0))
  # Copied into a fresh start (refine_from, multiple-group warm starts), the
  # solution keeps the scale its residual variances are carried on.
  cp <- .copy_emission_parameters(init_params(fit$mm, fit$data, NULL), fit$mm)
  expect_equal(cp$parameters$theta, fit$mm$parameters$theta)

  # The remedy the warning names: held at zero, one parameter fewer, a little
  # lower on the likelihood, and no warning.
  w <- character(0)
  z <- withCallingHandlers(
    .sog_fit(X, "curve_of_factors",
             constraints = data.frame(parameter = "variance", item = "ANX@T5", value = 0)),
    warning = function(cw) { w <<- c(w, conditionMessage(cw)); invokeRestart("muffleWarning") })
  expect_equal(unname(z$growth$second_order$residual_variance[1, "ANX@T5"]), 0)
  expect_equal(as.integer(z$metrics$n_params), 31L)
  expect_lt(abs(.sog_manual_ll(z) - z$metrics$ll), 1e-6)
  expect_lt(z$metrics$ll, fit$metrics$ll)
  expect_false(any(grepl("below zero", w)))
})

test_that("a second-order solution copied into a fresh start keeps its loadings", {
  X <- .sog_sim("cf", 200, 17)
  fit <- .sog_fit(X, "curve_of_factors")
  fresh <- init_params(fit$mm, as.matrix(fit$data), NULL)
  cp <- .copy_emission_parameters(fresh, fit$mm)
  expect_equal(.sn_sigma(cp, 1), .sn_sigma(fit$mm, 1))
  expect_equal(cp$design, fit$mm$design)
})
