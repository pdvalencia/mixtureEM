# fit_mixture(factors = ): the factor mixture (mixture confirmatory factor
# analysis) on the structured-normal emission, R/factor_mixture.R.

.fmm_sim <- function(n = 400, K = 2, seed = 1, na = 0) {
  set.seed(seed)
  lam <- c(1, .8, 1.2, .9, .7, 1.1)
  nu  <- c(0, .5, -.3, .2, 0, .4)
  th  <- c(.5, .6, .4, .7, .5, .6)
  cl  <- sample(K, n, TRUE, c(.6, .4, .3)[seq_len(K)])
  eta <- rnorm(n, c(0, 1.8, -1.5)[cl], 1)
  X <- outer(eta, lam) + rep(nu, each = n) + matrix(rnorm(n * 6), n) * rep(sqrt(th), each = n)
  colnames(X) <- paste0("y", 1:6)
  if (na > 0) X[cbind(sample(n, na, TRUE), sample(2:6, na, TRUE))] <- NA
  X
}
.fmm_ml <- list(categorical = 0, latent = 0, variances = 0)
.fmm_one <- list(F = paste0("y", 1:6))

test_that("one class is maximum-likelihood factor analysis (factanal)", {
  X  <- .fmm_sim(n = 300, K = 1)
  fit <- fit_mixture(X, n_classes = 1, measurement = "continuous",
                     factors = .fmm_one, bayes_constants = .fmm_ml,
                     n_init = 2, random_state = 1, n_cores = 1)
  fa <- stats::factanal(X, factors = 1)
  n <- nrow(X); p <- ncol(X)
  Sn <- stats::cov(X) * (n - 1) / n
  ll_fa <- -n / 2 * (p * log(2 * pi) + as.numeric(determinant(Sn)$modulus) + p +
                       fa$criteria[["objective"]])
  expect_equal(fit$metrics$ll, ll_fa, tolerance = 1e-6)
  fr <- fit$factor_mixture
  std <- fr$loadings[, 1] * sqrt(fr$factor_covariances[[1]][1]) / sqrt(diag(Sn))
  expect_equal(abs(unname(std)), abs(as.vector(fa$loadings)), tolerance = 1e-4)
  expect_equal(fit$metrics$n_params, 18)
})

test_that("a two-class mixture CFA: parameters, constraints, reporting", {
  X <- .fmm_sim()
  fit <- fit_mixture(X, n_classes = 2, measurement = "continuous",
                     factors = .fmm_one, n_init = 4, random_state = 1,
                     n_cores = 1)
  fr <- fit$factor_mixture
  # 6 intercepts, 5 loadings, 6 residual variances, 1 factor variance,
  # 1 factor mean, 1 class logit.
  expect_equal(fit$metrics$n_params, 20)
  expect_equal(unname(fr$loadings[1, 1]), 1)
  expect_equal(unname(fr$factor_means[1, 1]), 0)
  expect_equal(unname(fr$intercepts[1, ]), unname(fr$intercepts[2, ]))
  # The class means are nu + Lambda alpha_k, whichever class is the reference.
  expect_equal(unname(fr$class_means[2, ] - fr$class_means[1, ]),
               unname(fr$loadings[, 1] * fr$factor_means[2, 1]), tolerance = 1e-10)
  # Sorting by size re-anchors exactly: the same likelihood unsorted.
  fit_u <- fit_mixture(X, n_classes = 2, measurement = "continuous",
                       factors = .fmm_one, n_init = 4, random_state = 1,
                       n_cores = 1, order_by_size = FALSE)
  expect_equal(fit_u$metrics$ll, fit$metrics$ll, tolerance = 1e-8)
  me <- measurement_estimates(fit, se = "hessian")
  expect_setequal(unique(me$parameter),
                  c("loading", "intercept", "factor_mean", "factor_variance",
                    "residual_variance", "class_logit"))
  expect_true(is.na(me$se[me$parameter == "loading" & me$item == "F by y1"][1]))
  expect_true(all(is.finite(me$se[me$parameter == "loading" & me$item != "F by y1"])))
  out <- capture.output(print(fit))
  expect_true(any(grepl("first indicator of each loads 1", out)))
  expect_true(any(grepl("factor means free, Class 1 at 0", out)))
  expect_output(measurement_summary(fit), "LOADINGS")
  expect_match(paste(capture.output(report_methods(fit)), collapse = " "),
               "factor mixture model")
})

test_that("class-varying intercepts and factor variances, two factors, FIML", {
  X <- .fmm_sim(n = 300, na = 60)
  fit <- fit_mixture(X, n_classes = 2, measurement = "continuous",
                     factors = list(A = c("y1", "y2", "y3"), B = c("y4", "y5", "y6")),
                     intercepts_equal = FALSE, factor_variances_equal = FALSE,
                     n_init = 2, random_state = 1, n_cores = 1)
  fr <- fit$factor_mixture
  expect_true(is.finite(fit$metrics$ll))
  expect_equal(unname(fr$factor_means), matrix(0, 2, 2))
  # 12 intercepts, 4 loadings, 6 residual variances, 2 x 3 factor
  # (co)variances, 1 class logit.
  expect_equal(fit$metrics$n_params, 29)
})

test_that("the factor mixture's scores equal central differences", {
  X <- .fmm_sim(n = 200, na = 30)
  for (fve in c(TRUE, FALSE)) {
    fit <- fit_mixture(X, n_classes = 2, measurement = "continuous",
                       factors = .fmm_one, factor_variances_equal = fve,
                       n_init = 2, random_state = 1, n_cores = 1)
    pr <- .qn_mixture_problem(fit, fit$data, fit$Y)
    free <- setdiff(seq_along(pr$par), pr$fixed)
    set.seed(3)
    par <- pr$par + rnorm(length(pr$par), sd = 0.05)
    an <- .qn_mixture_scores(pr$unpack(par), pr$lay, fit$data, pr$Yp)
    fd <- .qn_fd_scores(pr$case_ll, par, free)
    expect_lt(max(abs(an$S[, free, drop = FALSE] - fd)), 1e-5)
  }
})

test_that("what a factor mixture cannot do yet is refused by name", {
  X <- .fmm_sim(n = 100)
  expect_error(fit_mixture(X, 2, measurement = "continuous", intercepts_equal = FALSE),
               "name its factors")
  expect_error(fit_mixture(X, 2, measurement = "continuous",
                           factors = list(A = c("y1", "y2", "y3"), B = c("y3", "y4"))),
               "one factor only")
  expect_error(fit_mixture(X, 2, measurement = "continuous", factors = list(A = "y1")),
               "at least two")
  expect_error(fit_mixture(X, 2, measurement = "continuous", factors = list(A = c("y1", "zz"))),
               "not among the indicators")
  expect_error(fit_mixture(X, 2, measurement = "continuous", factors = .fmm_one,
                           group = rep(1:2, 50)),
               "not available yet together with `group`")
  expect_error(compare_mixtures(X, k_range = 1:2, measurement = "continuous",
                                intercepts_equal = FALSE, n_cores = 1),
               "name its factors")
  expect_error(compare_mixtures(X, k_range = 1:2, measurement = "continuous",
                                factors = .fmm_one, residual_covariances = "all",
                                n_cores = 1),
               "together with `residual_covariances`")
})

test_that("class predictors, a distal outcome and a survey design on a factor mixture", {
  set.seed(11)
  n  <- 400
  cl <- sample(2, n, TRUE, c(.6, .4))
  eta <- rnorm(n, c(0, 1.8)[cl], 1)
  X <- outer(eta, c(1, .8, 1.2, .9, .7, 1.1)) +
    rep(c(0, .5, -.3, .2, 0, .4), each = n) + matrix(rnorm(n * 6, sd = .7), n)
  colnames(X) <- paste0("y", 1:6)
  x <- data.frame(x = rnorm(n, c(-.6, .3)[cl]))
  z <- rnorm(n, c(0, 1)[cl])
  args <- list(X, n_classes = 2, measurement = "continuous", factors = .fmm_one,
               bayes_constants = .fmm_ml, n_init = 2, random_state = 1, n_cores = 1)

  # One step: the class regression's SEs from the whole model's information.
  f1 <- do.call(fit_mixture, c(args, list(predictors = x, n_steps = 1)))
  expect_equal(f1$metrics$n_params, 21)
  expect_match(f1$sm$parameters$V_method, "^Observed information \\(one step\\)")
  expect_true(all(is.finite(confint(f1)$x$Upper)))

  # Two steps: the same estimate fit_mixture() and add_covariates() give.
  f0 <- do.call(fit_mixture, args)
  f2 <- suppressMessages(do.call(fit_mixture, c(args, list(predictors = x, n_steps = 2))))
  a2 <- suppressMessages(add_covariates(f0, x, steps = 2))
  expect_equal(coef(f2, exponentiate = FALSE), coef(a2, exponentiate = FALSE),
               tolerance = 1e-6)

  # One-step distal: the class means' covariance is the whole model's (not
  # the M-step's, which treats each case's class as known), and the stored
  # SEs and the contrasts read it.
  fd <- suppressMessages(do.call(fit_mixture, c(args, list(outcome = z, n_steps = 1))))
  p  <- fd$sm$parameters
  expect_match(p$V_method, "^Observed information \\(one step\\)")
  expect_equal(as.vector(p$ses), sqrt(diag(p$Sigma_mu)), tolerance = 1e-10)
  oc <- outcome_contrasts(fd)
  expect_equal(attr(oc, "method"), "observed information of the one-step model")
  expect_equal(oc$se, sqrt(sum(diag(p$Sigma_mu)) - 2 * p$Sigma_mu[1, 2]),
               tolerance = 1e-8)

  # A survey design: design-based SEs at the default `se`, for the class
  # regression of any family, not only the factor mixture.
  w  <- runif(n, .5, 2); st <- rep(1:4, length.out = n)
  psu <- rep(seq_len(n / 8), each = 8)
  fs <- do.call(fit_mixture, c(args, list(predictors = x, n_steps = 1, weights = w,
                                          strata = st, cluster = psu)))
  expect_match(fs$sm$parameters$V_method, "survey-linearized")
  fl <- fit_mixture(X, n_classes = 2, measurement = "continuous", predictors = x,
                    n_steps = 1, weights = w, strata = st, cluster = psu,
                    bayes_constants = .fmm_ml, n_init = 2, random_state = 1, n_cores = 1)
  expect_match(fl$sm$parameters$V_method, "survey-linearized")

  # The sweep with class predictors fits the same one-step model per K.
  cm <- suppressMessages(capture.output(cmp <- compare_mixtures(
    X, k_range = 1:2, measurement = "continuous", factors = .fmm_one,
    predictors = x, bayes_constants = .fmm_ml, n_init = 2, random_state = 1,
    n_cores = 1)))
  expect_equal(cmp$models[[2]]$metrics$ll, f1$metrics$ll, tolerance = 1e-4)
})

test_that("the enumeration: factor mixtures over K, and beside the profile types", {
  X <- .fmm_sim(n = 300)
  cmp <- NULL
  out <- capture.output(cmp <- compare_mixtures(
    X, k_range = 1:2, measurement = "continuous", factors = .fmm_one,
    n_init = 4, random_state = 1, n_cores = 1, vlmr = "robust"))
  # Every row is a factor mixture; the one-class row is the factor model.
  expect_true(all(vapply(cmp$models, function(f) !is.null(f$factor_mixture), NA)))
  f1 <- fit_mixture(X, n_classes = 1, measurement = "continuous",
                    factors = .fmm_one, n_init = 4, random_state = 1, n_cores = 1)
  expect_equal(cmp$fit_table$LL[1], f1$metrics$ll, tolerance = 1e-6)
  expect_equal(cmp$fit_table$Params, c(18, 20))
  expect_true(is.finite(cmp$fit_table$VLMR_p_robust[1]))
  expect_true(any(grepl("one-class row is the factor model", out)))

  tc <- NULL
  out <- capture.output(tc <- compare_mixtures(
    X, k_range = 1:2, measurement = "continuous", factors = .fmm_one,
    covariance_types = 1, n_init = 4, random_state = 1, n_cores = 1))
  expect_s3_class(tc, "mixture_type_comparison")
  expect_identical(names(tc$types), c("Type 1", "Factor mixture"))
  # The profile type is fitted without the factor.
  expect_null(tc$types[["Type 1"]]$models$K2$factor_mixture)
  expect_identical(tc$summary$Structure[2:3],
                   c("factor model, no classes",
                     "factor mixture, classes on the factors"))
  expect_equal(tc$summary$LL[2], cmp$fit_table$LL[1], tolerance = 1e-6)
  expect_identical(tc$best$structure, tc$summary$Structure[which.min(tc$summary$BIC)])
  expect_true(any(grepl("Lubke & Muthen", out)))
})

test_that("blrt() refits the replicates as the factor mixture", {
  X  <- .fmm_sim(n = 200)
  f1 <- fit_mixture(X, n_classes = 1, measurement = "continuous",
                    factors = .fmm_one, n_init = 2, random_state = 1, n_cores = 1)
  f2 <- fit_mixture(X, n_classes = 2, measurement = "continuous",
                    factors = .fmm_one, n_init = 4, random_state = 1, n_cores = 1)
  hits <- new.env()
  hits$n <- 0L
  trace(".fmm_init", function() hits$n <- hits$n + 1L, print = FALSE,
        where = asNamespace("mixtureEM"))
  on.exit(untrace(".fmm_init", where = asNamespace("mixtureEM")), add = TRUE)
  b <- suppressWarnings(blrt(X, 1, 2, measurement = "continuous", n_reps = 2,
                             n_init_boot = 1, fits = list(f1, f2), n_cores = 1,
                             verbose = FALSE))
  expect_gt(hits$n, 0L)
  expect_equal(b$obs_diff, 2 * (f2$metrics$ll - f1$metrics$ll), tolerance = 1e-8)
  expect_length(b$null_dist, 2L)
})

test_that("a class whose implied covariance turns singular is the one-score collapse", {
  X <- .fmm_sim(n = 300)
  fit <- fit_mixture(X, n_classes = 2, measurement = "continuous",
                     factors = .fmm_one, variances_equal = FALSE,
                     factor_variances_equal = FALSE, n_init = 3,
                     random_state = 1, n_cores = 1)
  expect_true(.one_score_has_directions(fit$mm))
  expect_null(.one_score_directions(fit$mm, X))
  expect_null(fit$degenerate)

  # A Heywood case alone (one residual variance of class 2 at 1e-6) leaves
  # the item's spread at lambda^2 psi: not a collapse.
  mm <- fit$mm
  mm$parameters$theta[2, 3] <- 1e-6
  expect_null(.one_score_directions(mm, X))
  # With the class's factor variance gone too, the class closes onto y3 = const.
  mm$parameters$psi[[2]][] <- 1e-6
  hit <- .one_score_directions(mm, X)
  expect_equal(hit$class, 2L)
  expect_lt(hit$ratio, .one_score_ratio)
  expect_match(hit$direction, "^y3$")

  # Shared factor and residual variances are never tested.
  shared <- fit_mixture(X, n_classes = 2, measurement = "continuous",
                        factors = .fmm_one, n_init = 2, random_state = 1,
                        n_cores = 1)
  expect_false(.one_score_has_directions(shared$mm))
})

test_that("loadings by class: count, scores, reference class, reporting", {
  set.seed(7)
  n  <- 400
  cl <- sample(2, n, TRUE, c(.55, .45))
  lam <- rbind(c(1, .8, 1.2, .9, .7, 1.1), c(1, .3, .5, 1.4, 1.2, .4))
  eta <- rnorm(n, c(0, 1.2)[cl], 1)
  X <- eta * lam[cl, ] + rep(c(0, .5, -.3, .2, 0, .4), each = n) +
    matrix(rnorm(n * 6, sd = .7), n)
  colnames(X) <- paste0("y", 1:6)
  X[cbind(sample(n, 40, TRUE), sample(2:6, 40, TRUE))] <- NA
  fit <- fit_mixture(X, n_classes = 2, measurement = "continuous",
                     factors = .fmm_one, loadings_equal = FALSE,
                     n_init = 4, random_state = 1, n_cores = 1)
  fr <- fit$factor_mixture
  # 6 intercepts, 2 x 5 loadings, 6 residual variances, 1 factor variance,
  # 1 factor mean, 1 class logit.
  expect_equal(fit$metrics$n_params, 25)
  expect_type(fr$loadings, "list")
  expect_equal(unname(vapply(fr$loadings, function(L) L[1, 1], 1)), c(1, 1))
  # The reference class keeps its zero factor means wherever the sort put it.
  r <- fr$reference
  expect_equal(unname(fr$factor_means[r, 1]), 0)
  for (k in 1:2)
    expect_equal(unname(fr$class_means[k, ]),
                 unname(fr$intercepts[k, ] + fr$loadings[[k]][, 1] * fr$factor_means[k, 1]),
                 tolerance = 1e-10)
  out <- capture.output(print(fit))
  expect_true(any(grepl(sprintf("loadings class-varying.*Class %d at 0", r), out)))
  me <- measurement_estimates(fit, se = "hessian")
  ld <- me[me$parameter == "loading" & me$item != "F by y1", ]
  expect_equal(nrow(ld), 10L)
  expect_true(all(is.finite(ld$se)))
  expect_false(isTRUE(all.equal(ld$estimate[ld$class == 1], ld$estimate[ld$class == 2])))

  pr <- .qn_mixture_problem(fit, fit$data, fit$Y)
  free <- setdiff(seq_along(pr$par), pr$fixed)
  set.seed(3)
  par <- pr$par + rnorm(length(pr$par), sd = 0.05)
  an <- .qn_mixture_scores(pr$unpack(par), pr$lay, fit$data, pr$Yp)
  fd <- .qn_fd_scores(pr$case_ll, par, free)
  expect_lt(max(abs(an$S[, free, drop = FALSE] - fd)), 1e-5)

  expect_error(fit_mixture(X, 2, measurement = "continuous", loadings_equal = FALSE),
               "name its factors")
})
