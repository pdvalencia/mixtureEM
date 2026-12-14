# Latent profile models with within-class residual covariances
# (fit_mixture(residual_covariances =), R/lpa_covariances.R).

lpa_cov_sim <- function(n = 300, seed = 1, miss = 0) {
  set.seed(seed)
  cl <- sample(2, n, TRUE, c(.55, .45))
  M  <- rbind(c(0, 0, 0, 0), c(2, 1.6, 2.2, 1.5))
  S  <- list(matrix(c(1, .5, 0, 0, .5, 1, 0, 0, 0, 0, 1, 0, 0, 0, 0, 1), 4),
             matrix(c(1.4, -.4, 0, 0, -.4, .8, 0, 0, 0, 0, .7, 0, 0, 0, 0, 1.2), 4))
  X <- t(vapply(cl, function(k) M[k, ] + as.vector(rnorm(4) %*% chol(S[[k]])),
                numeric(4)))
  colnames(X) <- paste0("y", 1:4)
  if (miss > 0) {
    X[cbind(seq_len(n), sample(4, n, TRUE))[runif(n) < miss, , drop = FALSE]] <- NA
  }
  X
}

# The mixture log-likelihood written out directly, missing items marginalised.
lpa_cov_ll <- function(X, w, M, S) {
  sum(vapply(seq_len(nrow(X)), function(i) {
    o <- !is.na(X[i, ])
    f <- vapply(seq_along(w), function(k) {
      Sk <- S[[k]][o, o, drop = FALSE]
      r  <- X[i, o] - M[k, o]
      log(w[k]) - 0.5 * (sum(o) * log(2 * pi) +
                           as.numeric(determinant(Sk)$modulus) +
                           sum(r * solve(Sk, r)))
    }, numeric(1))
    max(f) + log(sum(exp(f - max(f))))
  }, numeric(1)))
}

lpa_cov_matrices <- function(fit) {
  rc <- fit$residual_covariances
  pr <- fit$mm$theta_pairs
  lapply(seq_len(fit$n_components), function(k) {
    S <- diag(rc$variances[k, ])
    S[pr] <- S[pr[, 2:1, drop = FALSE]] <- rc$covariances[k, ]
    S
  })
}

test_that("pairs are read in every documented form", {
  items <- paste0("y", 1:4)
  expect_equal(.lpa_residual_pairs("all", items), t(utils::combn(4, 2)))
  expect_equal(.lpa_residual_pairs(c("y2", "y1"), items), matrix(1:2, 1))
  expect_equal(.lpa_residual_pairs("y3 with y1", items), matrix(c(1L, 3L), 1))
  expect_equal(.lpa_residual_pairs(list(c("y4", "y2"), "y1 with y2", c("y2", "y4")),
                                   items),
               rbind(c(1L, 2L), c(2L, 4L)))
  expect_error(.lpa_residual_pairs(c("y1", "z9"), items), "z9")
  expect_error(.lpa_residual_pairs("y1 with y1", items), "itself")
})

test_that("with no free covariance the route reproduces the diagonal model", {
  for (miss in c(0, .15)) for (ve in c(TRUE, FALSE)) {
    X <- lpa_cov_sim(miss = miss)
    D <- diag(4); dimnames(D) <- list(colnames(X), colnames(X))
    a <- fit_mixture(X, n_classes = 2, measurement = "continuous",
                     variances_equal = ve, n_init = 5, random_state = 2,
                     n_cores = 1)
    b <- suppressWarnings(fit_mixture(
      X, n_classes = 2, measurement = "structured_normal", design = D,
      random_effects = "none", residual_equal = ve, theta_prior = TRUE,
      n_init = 5, random_state = 2, n_cores = 1))
    expect_equal(b$metrics$ll, a$metrics$ll, tolerance = 1e-6)
    expect_equal(b$metrics$n_params, a$metrics$n_params)
    o <- order(a$mm$parameters$means[, 1]); p <- order(b$mm$parameters$alpha[, 1])
    expect_equal(unname(b$mm$parameters$alpha[p, ]),
                 unname(a$mm$parameters$means[o, ]), tolerance = 1e-5)
    expect_equal(unname(b$mm$parameters$theta[p, ]),
                 unname(a$mm$parameters$covariances[o, ]), tolerance = 1e-5)
  }
})

test_that("a fit reproduces its own log-likelihood, and counts its parameters", {
  X <- lpa_cov_sim(miss = .1)
  for (spec in list(list(ve = TRUE, ce = TRUE, np = 4 * 2 + 4 + 1 + 1),
                    list(ve = FALSE, ce = FALSE, np = 4 * 2 + 8 + 2 + 1),
                    list(ve = TRUE, ce = FALSE, np = 4 * 2 + 4 + 2 + 1))) {
    fit <- fit_mixture(X, n_classes = 2, measurement = "continuous",
                       residual_covariances = "y1 with y2",
                       variances_equal = spec$ve, covariances_equal = spec$ce,
                       n_init = 5, random_state = 3, n_cores = 1)
    rc <- fit$residual_covariances
    expect_equal(fit$metrics$n_params, spec$np)
    expect_equal(lpa_cov_ll(X, fit$weights, rc$means, lpa_cov_matrices(fit)),
                 fit$metrics$ll, tolerance = 1e-8)
  }
})

test_that("class-varying covariances recover a sign that reverses", {
  X <- lpa_cov_sim(n = 600, seed = 4)
  fit <- fit_mixture(X, n_classes = 2, measurement = "continuous",
                     residual_covariances = list(c("y1", "y2")),
                     variances_equal = FALSE, n_init = 10, random_state = 5,
                     n_cores = 1)
  rc <- fit$residual_covariances
  big <- which.max(rc$means[, "y1"])
  expect_lt(rc$correlations[big, 1], 0)
  expect_gt(rc$correlations[-big, 1], 0)
  expect_match(paste(capture.output(print(fit)), collapse = "\n"),
               "1 residual covariance class-varying \\(y1 with y2\\)")
  est <- measurement_estimates(fit, se = "hessian")
  cv  <- est[est$parameter == "covariance", ]
  expect_equal(nrow(cv), 2L)
  expect_true(all(is.finite(cv$se) & cv$se > 0))
  expect_equal(sort(cv$estimate), sort(unname(rc$covariances[, 1])))
})

test_that("the covariance prior's gradient and curvature are its derivatives", {
  X <- lpa_cov_sim()
  fit <- fit_mixture(X, n_classes = 2, measurement = "continuous",
                     residual_covariances = "all", variances_equal = FALSE,
                     n_init = 3, random_state = 6, n_cores = 1)
  ms <- fit$mm
  ms$parameters$theta <- ms$parameters$theta * 1.3
  s2 <- .marginal_var(X)
  p0 <- .qn_pack_sn(ms)$par
  f  <- function(p) .sn_theta_log_prior(.qn_unpack_sn(ms, p), s2)
  gr <- function(p) .sn_theta_prior_gh(.qn_unpack_sn(ms, p), s2)$g
  fd <- function(fun, i, h) {
    a <- p0; b <- p0; a[i] <- a[i] + h; b[i] <- b[i] - h
    (fun(a) - fun(b)) / (2 * h)
  }
  gh <- .sn_theta_prior_gh(ms, s2)
  expect_equal(gh$g, vapply(seq_along(p0), function(i) fd(f, i, 1e-5), 0),
               tolerance = 1e-6)
  expect_equal(gh$H, vapply(seq_along(p0), function(i) fd(gr, i, 1e-4),
                            numeric(length(p0))), tolerance = 1e-5)
})

test_that("what the route does not cover yet is refused by name", {
  X <- lpa_cov_sim(n = 60)
  expect_error(fit_mixture(X, 2, measurement = "continuous",
                           covariances_equal = FALSE),
               "residual_covariances")
  expect_error(fit_mixture(X, 2, measurement = "binary",
                           residual_covariances = "all"),
               "continuous")
  expect_error(fit_mixture(X, 2, measurement = "continuous",
                           residual_covariances = "all",
                           group = rep(1:2, 30), group_prevalence_equal = TRUE,
                           group_effects = "both"),
               "group_prevalence_equal")
})

test_that("a class flat along a direction is the one-score rule's collapse", {
  X <- lpa_cov_sim()
  fit <- fit_mixture(X, n_classes = 2, measurement = "continuous",
                     residual_covariances = "all", variances_equal = FALSE,
                     covariances_equal = FALSE, n_init = 3, random_state = 6,
                     n_cores = 1)
  post <- exp(fit$log_resp)
  expect_null(.one_score_directions(fit$mm, X))
  expect_null(.one_score_cells(fit$mm, X, post))
  expect_null(fit$degenerate)

  # Class 1 squeezed onto y1 - y2 = const: its y1-y2 correlation set to .9999.
  mm <- fit$mm
  pr <- mm$theta_pairs
  v  <- mm$parameters$theta[1, 1:2]
  p12 <- which(pr[, 1] == 1 & pr[, 2] == 2)
  mm$parameters$theta_cov[1, ] <- 0
  mm$parameters$theta_cov[1, p12] <- 0.9999 * sqrt(prod(v))
  hit <- .one_score_cells(mm, X, post)
  expect_equal(nrow(hit), 1L)
  expect_equal(hit$class, 1L)
  expect_lt(hit$ratio, .one_score_ratio)
  expect_match(hit$direction, "^(-[0-9.]+ y1 [+] y2|y1 - [0-9.]+ y2)$")
  flagged <- .gaussian_boundary(mm, X, post)
  expect_equal(flagged$kind, "direction")
  expect_match(.degeneracy_lines(flagged), "class 1 is flat along")

  # A covariance matrix the classes share is never tested.
  mm$theta_equal <- TRUE; mm$theta_cov_equal <- TRUE
  expect_null(.one_score_directions(mm, X))
})

test_that("plot() and report_methods() read a fit with covariances", {
  X <- lpa_cov_sim()
  fit <- fit_mixture(X, n_classes = 2, measurement = "continuous",
                     residual_covariances = list(c("y1", "y2"), c("y3", "y4")),
                     variances_equal = FALSE, covariances_equal = TRUE,
                     n_init = 3, random_state = 6, n_cores = 1)
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off(), add = TRUE)
  expect_silent(plot(fit))
  expect_silent(plot(fit, type = "bar", scale = "within"))
  txt <- paste(format(report_methods(fit)), collapse = " ")
  expect_match(txt, paste0("residuals of y1 with y2 and y3 with y4 were ",
                           "allowed to covary, with covariances equal across ",
                           "classes and class-specific variances"))
  expect_match(txt, "within-class covariance matrices")
  sim <- simulate(fit, seed = 1, n = 20000)[[1]]
  cl  <- attr(sim, "classes")
  S1  <- stats::cov(sim[cl == 1, ])
  S1f <- lpa_cov_matrices(fit)[[1]]
  expect_equal(S1[1, 2], S1f[1, 2], tolerance = 0.1)
  expect_equal(S1[1, 3], 0, tolerance = 0.05)
})

test_that("the modification index tests only the pairs a fit leaves at zero", {
  X <- lpa_cov_sim(n = 400, seed = 8, miss = .05)
  fit <- fit_mixture(X, n_classes = 2, measurement = "continuous",
                     residual_covariances = "y3 with y4",
                     variances_equal = FALSE, covariances_equal = TRUE,
                     bayes_constants = list(variances = 0, latent = 0),
                     n_init = 3, random_state = 2, n_cores = 1)
  br <- suppressMessages(bivariate_residuals(fit))
  expect_s3_class(br, "bivariate_residuals_gaussian")
  expect_true(all(is.na(br$mi[4, 3, ])))
  expect_equal(sum(!is.na(br$mi)), 5L * 2L)
  expect_true(all(br$mi[!is.na(br$mi)] >= 0))
  # The planted dependence (y1 with y2, opposite signs by class) is the pair
  # flagged in both classes, with EPCs of opposite sign.
  expect_true(all(br$mi[2, 1, ] > 10))
  expect_lt(prod(br$epc[2, 1, ]), 0)
  out <- paste(capture.output(print(br)), collapse = "\n")
  expect_match(out, "already estimates [(]not tested[)]: y3 with y4")
})

test_that("class predictors and a distal outcome ride a fit with covariances", {
  X  <- lpa_cov_sim(n = 400, seed = 11, miss = .05)
  set.seed(12)
  hi <- rowMeans(X, na.rm = TRUE) > 1
  x  <- rnorm(400, ifelse(hi, 0.7, -0.5))
  z  <- rnorm(400, ifelse(hi, 1, 0))
  args <- list(X, n_classes = 2, measurement = "continuous",
               residual_covariances = "y1 with y2", variances_equal = FALSE,
               covariances_equal = FALSE, n_init = 3, random_state = 4,
               n_cores = 1)
  one <- suppressMessages(do.call(fit_mixture, c(args, list(
    predictors = data.frame(x = x), n_steps = 1))))
  # The one-step log-likelihood written out: class shares from the logit.
  B  <- one$sm$parameters$beta
  eta <- cbind(1, x) %*% t(B)
  P  <- exp(eta - apply(eta, 1, max)); P <- P / rowSums(P)
  rc <- one$residual_covariances
  S  <- lpa_cov_matrices(one)
  ll <- sum(vapply(seq_len(nrow(X)), function(i) {
    o <- !is.na(X[i, ])
    f <- vapply(1:2, function(k) {
      r <- X[i, o] - rc$means[k, o]; Sk <- S[[k]][o, o, drop = FALSE]
      log(P[i, k]) - 0.5 * (sum(o) * log(2 * pi) +
        as.numeric(determinant(Sk)$modulus) + sum(r * solve(Sk, r)))
    }, 0)
    max(f) + log(sum(exp(f - max(f))))
  }, 0))
  expect_equal(ll, one$metrics$ll, tolerance = 1e-8)
  expect_true(all(is.finite(confint(one)$x$Upper)))

  fit <- do.call(fit_mixture, args)
  three <- suppressMessages(add_covariates(fit, predictors = data.frame(x = x)))
  expect_equal(sign(coef(three, exponentiate = FALSE)[, "x"]),
               sign(coef(one, exponentiate = FALSE)[, "x"]))
  dist <- suppressMessages(add_outcome(fit, outcome = z, correction = "BCH"))
  hi_class <- which.max(fit$residual_covariances$means[, "y1"])
  expect_gt(dist$sm$parameters$means[hi_class, 1],
            dist$sm$parameters$means[-hi_class, 1])
})

test_that("constraint rows fix and tie means, variances and covariances", {
  X <- lpa_cov_sim(n = 240, seed = 4, miss = .1)
  cons <- data.frame(parameter = c("covariance", "covariance", "mean", "variance"),
                     item = c("y2 with y1", "y3 with y4", "y1", "y4"),
                     class = c(1, 2, 1, 2), value = c(0, NA, 0, 1),
                     label = c(NA, "c34", NA, NA))
  cons <- rbind(cons, data.frame(parameter = "covariance", item = "y3 with y4",
                                 class = 1, value = NA, label = "c34"))
  fit <- fit_mixture(X, n_classes = 2, measurement = "continuous",
                     residual_covariances = "all", variances_equal = FALSE,
                     constraints = cons, n_init = 4, random_state = 2,
                     n_cores = 1)
  rc <- fit$residual_covariances
  expect_equal(unname(rc$covariances[1, "y1 with y2"]), 0)
  expect_equal(unname(rc$covariances[1, "y3 with y4"]),
               unname(rc$covariances[2, "y3 with y4"]))
  expect_equal(unname(rc$means[1, "y1"]), 0)
  expect_equal(unname(rc$variances[2, "y4"]), 1)
  # Type 4 has 2 * (4 + 4 + 6) + 1 = 29; three fixed cells and one tie.
  expect_equal(fit$metrics$n_params, 25)
  expect_equal(fit$metrics$ll, lpa_cov_ll(X, fit$weights, rc$means,
                                          lpa_cov_matrices(fit)),
               tolerance = 1e-8)
  est <- measurement_estimates(fit, se = "hessian")
  fx <- est$constrained %in% "fixed"
  expect_equal(sum(fx), 3L)
  expect_true(all(is.na(est$se[fx])))
  tied <- est[est$constrained %in% "c34", ]
  expect_equal(nrow(tied), 2L)
  expect_equal(tied$se[1], tied$se[2])
})

test_that("a tie over every class reproduces the classes-equal switch", {
  X <- lpa_cov_sim(n = 200, seed = 5)
  eq <- fit_mixture(X, n_classes = 2, measurement = "continuous",
                    residual_covariances = list(c("y1", "y2")),
                    variances_equal = FALSE, covariances_equal = TRUE,
                    n_init = 4, random_state = 3, n_cores = 1)
  tie <- fit_mixture(X, n_classes = 2, measurement = "continuous",
                     residual_covariances = list(c("y1", "y2")),
                     variances_equal = FALSE, covariances_equal = FALSE,
                     constraints = data.frame(parameter = "covariance",
                                              item = "y1 with y2", class = 1:2,
                                              label = "a"),
                     n_init = 4, random_state = 3, n_cores = 1)
  expect_equal(tie$metrics$ll, eq$metrics$ll, tolerance = 1e-6)
  expect_equal(tie$metrics$n_params, eq$metrics$n_params)
  se_eq  <- measurement_estimates(eq, se = "hessian")
  se_tie <- measurement_estimates(tie, se = "hessian")
  k <- function(d) d[order(d$parameter, d$item, d$class), "se"]
  # The class order may differ; the sorted SEs of each kind agree.
  expect_equal(sort(k(se_tie)), sort(k(se_eq)), tolerance = 1e-4)
})

test_that("a constrained fit's prior gradient and curvature are its derivatives", {
  X <- lpa_cov_sim()
  cons <- data.frame(parameter = c("covariance", "variance", "variance"),
                     item = c("y1 with y2", "y3", "y4"), class = c(2, 1, 2),
                     value = c(0.2, NA, NA), label = c(NA, "v", "v"))
  fit <- fit_mixture(X, n_classes = 2, measurement = "continuous",
                     residual_covariances = "all", variances_equal = FALSE,
                     constraints = cons, n_init = 3, random_state = 6,
                     n_cores = 1)
  ms <- fit$mm
  s2 <- .marginal_var(X)
  p0 <- .qn_pack_sn(ms)$par
  expect_equal(length(p0), n_parameters(ms))
  f  <- function(p) .sn_theta_log_prior(.qn_unpack_sn(ms, p), s2)
  gr <- function(p) .sn_theta_prior_gh(.qn_unpack_sn(ms, p), s2)$g
  fd <- function(fun, i, h) {
    a <- p0; b <- p0; a[i] <- a[i] + h; b[i] <- b[i] - h
    (fun(a) - fun(b)) / (2 * h)
  }
  gh <- .sn_theta_prior_gh(ms, s2)
  expect_equal(gh$g, vapply(seq_along(p0), function(i) fd(f, i, 1e-5), 0),
               tolerance = 1e-6)
  expect_equal(gh$H, vapply(seq_along(p0), function(i) fd(gr, i, 1e-4),
                            numeric(length(p0))), tolerance = 1e-5)
})

test_that("constraint rows on a covariance fit are checked", {
  X <- lpa_cov_sim(n = 60)
  fit <- function(cons, ...) fit_mixture(X, 2, measurement = "continuous",
                                         residual_covariances = list(c("y1", "y2")),
                                         constraints = cons, n_init = 1, ...)
  expect_error(fit(data.frame(parameter = "covariance", item = "y1 with y3",
                              class = 1, value = 0), variances_equal = FALSE,
                   covariances_equal = FALSE), "does not free")
  expect_error(fit(data.frame(parameter = "covariance", item = "y1 with y2",
                              class = 1, value = 0)), "covariances_equal")
  expect_error(fit(data.frame(parameter = "variance", item = "y1",
                              class = 1, value = 1)), "variances_equal")
})

lpa_cov_groups <- function(n = 160, seed = 7) {
  set.seed(seed)
  X <- rbind(lpa_cov_sim(n, seed), lpa_cov_sim(n, seed + 1) + 0.3)
  list(X = X, g = rep(c("a", "b"), each = n))
}

test_that("a configural multiple-group fit is the groups' fits side by side", {
  d <- lpa_cov_groups()
  off <- list(categorical = 0, latent = 0, variances = 0)
  fit <- fit_mixture(d$X, 2, measurement = "continuous",
                     residual_covariances = list(c("y1", "y2")),
                     variances_equal = FALSE, covariances_equal = FALSE,
                     group = d$g, n_steps = 1, bayes_constants = off,
                     n_init = 6, random_state = 1, n_cores = 1)
  one <- vapply(c("a", "b"), function(l) fit_mixture(
    d$X[d$g == l, ], 2, measurement = "continuous",
    residual_covariances = list(c("y1", "y2")), variances_equal = FALSE,
    covariances_equal = FALSE, bayes_constants = off, n_init = 6,
    random_state = 1, n_cores = 1)$metrics$ll, 0)
  expect_equal(fit$metrics$ll, sum(one), tolerance = 1e-6)
  # Per group: 2 * (4 means + 4 variances + 1 covariance) + 1 class logit.
  expect_equal(fit$metrics$n_params, 2 * 19)
  est <- measurement_estimates(fit, se = "hessian")
  expect_setequal(stats::na.omit(est$block), c("G1", "G2"))
  expect_true(all(est$item[est$parameter == "covariance"] == "y1 with y2"))
  expect_true(all(is.finite(est$se[est$parameter != "class_logit"])))
  expect_lt(fit$missing_data$prop_missing, 0.01)
  out <- paste(capture.output(measurement_summary(fit)), collapse = "\n")
  expect_match(out, "GROUP a")
  expect_match(out, "GROUP b")
})

test_that("on a multiple-group fit each group's means come from its own cases", {
  # The padded data leaves a case's other groups' columns empty; one M-step
  # must not treat them as cases at the current values, which would hold
  # each group's update back toward where it was.
  d <- lpa_cov_groups()
  fit <- fit_mixture(d$X, 2, measurement = "continuous",
                     residual_covariances = list(c("y1", "y2")),
                     variances_equal = FALSE, covariances_equal = FALSE,
                     group = d$g, n_steps = 1, n_init = 2, random_state = 1,
                     n_cores = 1)
  gf <- factor(d$g)
  Xp <- .pad_group_blocks(d$X, gf)
  set.seed(3)
  r  <- matrix(stats::runif(nrow(Xp) * 2), ncol = 2)
  r  <- r / rowSums(r)
  ms <- m_step(fit$mm, Xp, r)
  for (g in 1:2) {
    rows <- which(as.integer(gf) == g)
    want <- crossprod(r[rows, ], d$X[rows, ]) / colSums(r[rows, ])
    expect_equal(unname(ms$parameters$alpha[, (g - 1) * 4 + 1:4]),
                 unname(want), tolerance = 1e-10)
  }
})

test_that("held equal across groups, the model is one group's with group as a predictor", {
  d <- lpa_cov_groups()
  inv <- fit_mixture(d$X, 2, measurement = "continuous",
                     residual_covariances = "all", group = d$g, n_steps = 1,
                     group_invariant_params = c("means", "covariances"),
                     n_init = 6, random_state = 2, n_cores = 1)
  one <- fit_mixture(d$X, 2, measurement = "continuous",
                     residual_covariances = "all",
                     predictors = data.frame(b = as.numeric(d$g == "b")),
                     n_steps = 1, n_init = 6, random_state = 2, n_cores = 1)
  expect_equal(inv$metrics$ll, one$metrics$ll, tolerance = 1e-5)
  expect_equal(inv$metrics$n_params, one$metrics$n_params)
  rc <- inv$residual_covariances$groups
  expect_equal(rc$a$covariances, rc$b$covariances)
  expect_equal(rc$a$means, rc$b$means)
})

test_that("group invariance on a covariance fit is checked", {
  d <- lpa_cov_groups(n = 40)
  expect_error(fit_mixture(d$X, 2, measurement = "continuous",
                           residual_covariances = "all", group = d$g,
                           n_steps = 1, group_invariant_params = "variances"),
               "group_invariant_params")
  expect_error(fit_mixture(d$X, 2, measurement = "continuous",
                           residual_covariances = "all", group = d$g,
                           n_steps = 1, group_invariant_items = "y9"),
               "group_invariant_items")
})

test_that("a mixed model frees covariances inside its continuous block", {
  set.seed(9)
  X <- lpa_cov_sim(n = 300, seed = 9)
  cls <- as.integer(X[, 1] > 1)
  d <- data.frame(u1 = rbinom(300, 1, ifelse(cls == 1, .8, .2)),
                  u2 = rbinom(300, 1, ifelse(cls == 1, .7, .3)), X)
  meas <- list(binary = c("u1", "u2"), continuous = paste0("y", 1:4))
  fit <- fit_mixture(d, 2, measurement = meas,
                     residual_covariances = list(c("y1", "y2")),
                     variances_equal = TRUE, n_init = 6, random_state = 4,
                     n_cores = 1)
  expect_equal(fit$residual_covariances$pairs, "y1 with y2")
  # 2 * 2 probabilities + 2 * 4 means + 4 variances + 1 covariance + 1 logit.
  expect_equal(fit$metrics$n_params, 18)
  # The fit reproduces its own log-likelihood from the parameters it reports,
  # which holds only if the renumbering of the classes by size moved every
  # block's parameters together.
  Xm <- as.matrix(fit$data)
  le <- log_likelihood(fit$mm, Xm) + rep(log(fit$weights), each = nrow(Xm))
  mx <- apply(le, 1, max)
  expect_equal(sum(mx + log(rowSums(exp(le - mx)))), fit$metrics$ll,
               tolerance = 1e-6)
  est <- measurement_estimates(fit, se = "hessian")
  expect_true(all(is.finite(est$se)))
  expect_true("covariance" %in% est$parameter)
  out <- paste(capture.output(measurement_summary(fit)), collapse = "\n")
  expect_match(out, "Residual Covariances")
  expect_error(fit_mixture(d, 2, measurement = meas, residual_covariances = "all",
                           group = rep(1:2, 150), n_steps = 1),
               "mixed measurement")
})
