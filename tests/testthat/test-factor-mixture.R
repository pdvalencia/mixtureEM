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
  expect_error(compare_mixtures(X, k_range = 1:2, measurement = "continuous",
                                factors = .fmm_one, group = rep(1:2, 50),
                                n_cores = 1),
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

test_that("loading rows in the constraint table: fixed, tied, counted, labelled, scored", {
  X <- .fmm_sim(n = 300, na = 30)
  cn <- data.frame(parameter = "loading", item = c("y3", "y4", "y5"), class = NA,
                   value = c(0.8, NA, NA), label = c(NA, "a", "a"))
  fit <- fit_mixture(X, n_classes = 2, measurement = "continuous", factors = .fmm_one,
                     constraints = cn, n_init = 2, random_state = 1, n_cores = 1)
  L <- fit$factor_mixture$loadings
  expect_equal(L["y3", 1], 0.8)
  expect_equal(L["y4", 1], L["y5", 1])
  expect_equal(fit$metrics$n_params, 18)          # 20 free, one fixed, one tie
  me <- measurement_estimates(fit, se = "hessian")
  ld <- me[me$parameter == "loading", ]
  expect_equal(ld$constrained[ld$item == "F by y3"], c("fixed", "fixed"))
  expect_equal(ld$constrained[ld$item == "F by y5"], c("a", "a"))
  expect_true(all(is.na(ld$se[ld$item == "F by y3"])))
  expect_equal(ld$se[ld$item == "F by y4"], ld$se[ld$item == "F by y5"])
  expect_true(all(is.finite(ld$se[ld$item == "F by y2"])))
  pr <- .qn_mixture_problem(fit, fit$data, fit$Y)
  free <- setdiff(seq_along(pr$par), pr$fixed)
  set.seed(3)
  par <- pr$par + rnorm(length(pr$par), sd = 0.05)
  an <- .qn_mixture_scores(pr$unpack(par), pr$lay, fit$data, pr$Yp)
  fd <- .qn_fd_scores(pr$case_ll, par, free)
  expect_lt(max(abs(an$S[, free, drop = FALSE] - fd)), 1e-5)

  # Loadings by class, every one tied across the classes, is the shared model.
  X <- .fmm_sim(n = 300)
  eq <- fit_mixture(X, n_classes = 2, measurement = "continuous", factors = .fmm_one,
                    bayes_constants = .fmm_ml, n_init = 4, random_state = 2, n_cores = 1)
  tie <- data.frame(parameter = "loading", item = paste0("y", 2:6), class = NA,
                    label = paste0("l", 2:6))
  bc <- fit_mixture(X, n_classes = 2, measurement = "continuous", factors = .fmm_one,
                    loadings_equal = FALSE, constraints = tie, bayes_constants = .fmm_ml,
                    n_init = 4, random_state = 2, n_cores = 1)
  expect_equal(bc$metrics$ll, eq$metrics$ll, tolerance = 1e-6)
  expect_equal(bc$metrics$n_params, eq$metrics$n_params)

  expect_error(fit_mixture(X, 2, measurement = "continuous", factors = .fmm_one,
                           constraints = data.frame(parameter = "loading", item = "y1",
                                                    class = 1, value = 2)),
               "first indicator of F")
  expect_error(fit_mixture(X, 2, measurement = "continuous", residual_covariances = "all",
                           constraints = data.frame(parameter = "loading", item = "y2",
                                                    class = 1, value = 2)),
               "no factors")
  expect_error(fit_mixture(X, 2, measurement = "continuous", factors = .fmm_one,
                           constraints = data.frame(parameter = "loading", item = "y2",
                                                    class = 1, group = 2, value = 2)),
               "has no groups")
})

test_that("known groups: configural, metric through the table, scalar anchored", {
  set.seed(11)
  X <- rbind(.fmm_sim(n = 250, seed = 4), .fmm_sim(n = 250, seed = 5) * 1.2 + 0.3)
  g <- rep(c("a", "b"), each = 250)
  # Configural: nothing shared across groups, so the groups' own fits side by side.
  conf <- fit_mixture(X, n_classes = 2, measurement = "continuous", factors = .fmm_one,
                      group = g, n_steps = 1, bayes_constants = .fmm_ml,
                      n_init = 4, random_state = 1, n_cores = 1)
  one <- vapply(c("a", "b"), function(h)
    fit_mixture(X[g == h, ], n_classes = 2, measurement = "continuous", factors = .fmm_one,
                bayes_constants = .fmm_ml, n_init = 4, random_state = 1,
                n_cores = 1)$metrics$ll, 1)
  expect_equal(conf$metrics$ll, sum(one), tolerance = 1e-5)
  expect_equal(conf$metrics$n_params, 2 * 19 + 2)
  # Metric: the shortcut and the same ties written as table rows agree.
  met <- fit_mixture(X, n_classes = 2, measurement = "continuous", factors = .fmm_one,
                     group = g, group_invariant_params = "loadings", n_steps = 1,
                     bayes_constants = .fmm_ml, n_init = 4, random_state = 1, n_cores = 1)
  tab <- fit_mixture(X, n_classes = 2, measurement = "continuous", factors = .fmm_one,
                     group = g, n_steps = 1, bayes_constants = .fmm_ml,
                     constraints = data.frame(parameter = "loading", item = paste0("y", 2:6),
                                              class = NA, group = NA,
                                              label = paste0("l", 2:6)),
                     n_init = 4, random_state = 1, n_cores = 1)
  expect_equal(tab$metrics$ll, met$metrics$ll, tolerance = 1e-5)
  expect_equal(met$metrics$n_params, conf$metrics$n_params - 5)
  expect_equal(tab$metrics$n_params, met$metrics$n_params)
  # Scalar: intercepts shared by the groups, the second group's factor mean free
  # in every class. The intercepts must stay shared after the classes are sorted.
  sca <- fit_mixture(X, n_classes = 2, measurement = "continuous", factors = .fmm_one,
                     group = g, group_invariant_params = c("loadings", "intercepts"),
                     n_steps = 1, bayes_constants = .fmm_ml, n_init = 4,
                     random_state = 1, n_cores = 1)
  nu <- sca$factor_mixture$intercepts
  expect_equal(unname(nu[, 1:6]), unname(nu[, 7:12]))
  expect_equal(sca$metrics$n_params, met$metrics$n_params - 6 + 1)
  me <- measurement_estimates(sca, se = "hessian")
  expect_true(all(is.finite(me$se[me$parameter == "residual_variance"])))
  expect_error(fit_mixture(X, 2, measurement = "continuous", factors = .fmm_one,
                           group = g, group_invariant_items = "y2"),
               "not available for a factor mixture")
})

test_that("an item residual variance whose maximum is below zero is estimated there, and says so", {
  # y6 carries no error beyond the factor, so the maximum puts its residual
  # variance a little below zero while each class's Sigma stays positive
  # definite.
  set.seed(5); n <- 300
  lam <- c(1, .8, 1.2, .9, .7, 1.1); nu <- c(0, .5, -.3, .2, 0, .4)
  cl  <- sample(2, n, TRUE, c(.6, .4)); eta <- rnorm(n, c(0, 1.8)[cl], 1)
  X <- round(outer(eta, lam) + rep(nu, each = n) + matrix(rnorm(n * 6), n) *
               rep(sqrt(c(.5, .6, .4, .7, .5, 0)), each = n), 3)
  colnames(X) <- paste0("y", 1:6)
  go <- function(...) {
    w <- character(0)
    fit <- withCallingHandlers(
      fit_mixture(X, n_classes = 2, measurement = "continuous", factors = .fmm_one,
                  bayes_constants = .fmm_ml, n_init = 4, random_state = 1,
                  n_cores = 1, ...),
      warning = function(cw) { w <<- c(w, conditionMessage(cw)); invokeRestart("muffleWarning") })
    list(fit = fit, w = w)
  }
  r <- go(); fit <- r$fit
  th <- fit$mm$parameters$theta
  expect_lt(th[1, 6], 0)
  expect_true(all(th[, 1:5] > 0.3))
  expect_equal(fit$metrics$n_params, 20)
  # The reported log-likelihood is the mixture density at the reported
  # parameters, written out.
  d <- vapply(1:2, function(k) {
    S <- .sn_sigma(fit$mm, k)
    expect_gt(min(eigen(S, only.values = TRUE)$values), 0)
    ch <- chol(S)
    z <- backsolve(ch, t(X) - .sn_mu(fit$mm, k), transpose = TRUE)
    log(fit$weights[k]) - sum(log(diag(ch))) - 3 * log(2 * pi) - colSums(z^2) / 2
  }, numeric(n))
  m <- apply(d, 1, max)
  expect_lt(abs(sum(m + log(rowSums(exp(d - m)))) - fit$metrics$ll), 1e-6)
  # The scores with the residual variances on their own scale.
  expect_true(isTRUE(fit$mm$theta_nat))
  pr <- .qn_mixture_problem(fit, fit$data, fit$Y)
  free <- setdiff(seq_along(pr$par), pr$fixed)
  set.seed(3)
  par <- pr$par + rnorm(length(pr$par), sd = 0.002)
  an <- .qn_mixture_scores(pr$unpack(par), pr$lay, fit$data, pr$Yp)
  fd <- .qn_fd_scores(pr$case_ll, par, free)
  expect_lt(max(abs(an$S[, free, drop = FALSE] - fd)), 1e-5)
  # One warning names the item and the value and gives both remedies.
  hit <- grep("estimated below zero", r$w, value = TRUE)
  expect_length(hit, 1L)
  expect_match(hit, "y6 (", fixed = TRUE)
  expect_match(hit, "item = \"y6\", value = 0", fixed = TRUE)
  expect_match(hit, "similar item", fixed = TRUE)
  # The first remedy is accepted: y6 held at zero, one parameter fewer, no
  # warning, and a lower maximum.
  r0 <- go(constraints = data.frame(parameter = "variance", item = "y6",
                                    class = NA, value = 0))
  expect_equal(unname(r0$fit$mm$parameters$theta[, 6]), c(0, 0))
  expect_equal(r0$fit$metrics$n_params, 19)
  expect_false(any(grepl("below zero", r0$w)))
  expect_lt(r0$fit$metrics$ll, fit$metrics$ll)
})
