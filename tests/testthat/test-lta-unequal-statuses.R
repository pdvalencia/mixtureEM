# A different number of statuses at each occasion: fit_lta(n_statuses =
# c(...)). The engine pads every occasion to the largest K; these tests check
# that the padding is exact (two occasions reproduce fit_joint_classes(), equal
# numbers reproduce the scalar fit), that it is out of the parameter count, and
# that no printout or accessor shows it.

# Three occasions, 3 -> 2 -> 3 statuses, binary items.
.unequal_sim <- function(n = 500, seed = 21, J = 5) {
  set.seed(seed)
  P3 <- rbind(rep(.85, J), rep(.15, J), c(.85, .85, .15, .15, .15)[seq_len(J)])
  P2 <- P3[1:2, ]
  z1 <- sample.int(3, n, TRUE, c(.4, .3, .3))
  t12 <- rbind(c(.85, .15), c(.15, .85), c(.5, .5))
  t23 <- rbind(c(.8, .1, .1), c(.1, .7, .2))
  z2 <- vapply(z1, function(k) sample.int(2, 1, prob = t12[k, ]), 1L)
  z3 <- vapply(z2, function(k) sample.int(3, 1, prob = t23[k, ]), 1L)
  draw <- function(z, P) t(vapply(z, function(k) rbinom(J, 1, P[k, ]), numeric(J)))
  X <- cbind(draw(z1, P3), draw(z2, P2), draw(z3, P3))
  colnames(X) <- sprintf("y%d_%d", rep(seq_len(J), 3), rep(1:3, each = J))
  X
}

.fit_u <- function(X, K = c(3, 2, 3), ...)
  suppressMessages(suppressWarnings(fit_lta(X, n_statuses = K, times = 3,
    measurement = "binary", n_init = 4, random_state = 5, n_cores = 1, ...)))

test_that("two occasions reproduce fit_joint_classes() exactly", {
  X <- .unequal_sim()[, 1:10]
  for (sm in c(1, 0)) {
    bc <- if (sm == 0) list(categorical = 0)
    fj <- suppressWarnings(fit_joint_classes(X[, 1:5], X[, 6:10], n_x = 3,
      n_y = 2, n_init = 4, random_state = 5, n_cores = 1, smoothing = sm,
      bayes_constants = bc, standard_errors = FALSE))
    fl <- suppressWarnings(fit_lta(X, measurement = "binary", n_statuses = c(3, 2), times = 2,
      n_init = 4, random_state = 5, n_cores = 1, smoothing = sm,
      bayes_constants = bc, standard_errors = FALSE))
    expect_identical(fl$metrics$ll, fj$metrics$ll)
    expect_identical(fl$n_params, fj$n_params)
    expect_equal(transition_matrix(fl)[[1]], fj$tau[[1]][1:3, 1:2],
                 ignore_attr = TRUE, tolerance = 0)
  }
})

test_that("equal numbers of statuses are the ordinary model", {
  X <- .unequal_sim()
  a <- .fit_u(X, K = 3, measurement_invariance = "none",
              standard_errors = FALSE)
  b <- .fit_u(X, K = c(3, 3, 3), measurement_invariance = "none",
              standard_errors = FALSE)
  expect_identical(b$metrics$ll, a$metrics$ll)
  expect_identical(b$n_params, a$n_params)
  expect_null(b$n_statuses_by_occasion)
})

test_that("the padding is out of the count, and measurement defaults to free", {
  X <- .unequal_sim()
  f <- .fit_u(X)
  expect_identical(f$longitudinal$time_invariance, "none")
  expect_identical(f$n_statuses_by_occasion, c(3L, 2L, 3L))
  # delta 2, transitions 3 x 1 + 2 x 2, items 5 x (3 + 2 + 3)
  expect_identical(as.integer(f$n_params), 2L + 3L + 4L + 40L)
  expect_equal(f$metrics$bic, -2 * f$metrics$ll + f$n_params * log(nrow(X)))
})

test_that("no printout or accessor shows a status that does not exist", {
  X <- .unequal_sim()
  f <- .fit_u(X)
  tm <- transition_matrix(f)
  expect_identical(lapply(tm, dim), list(`T1 -> T2` = c(3L, 2L),
                                         `T2 -> T3` = c(2L, 3L)))
  for (m in tm) expect_equal(unname(rowSums(m)), rep(1, nrow(m)))
  P <- status_prevalences(f)
  expect_true(is.na(P[2, 3]))
  expect_false(anyNA(P[c(1, 3), ]))
  cs <- class_sizes(f)
  expect_identical(nrow(cs), 8L)
  expect_equal(sum(cs$proportion[cs$occasion == "T2"]), 1)
  post <- class_assignments(f, "posterior")
  expect_identical(vapply(post, ncol, 1L), c(T1 = 3L, T2 = 2L, T3 = 3L))
  pat <- transition_patterns(f)
  expect_identical(nrow(pat), 18L)
  expect_equal(sum(pat$proportion), 1)

  out <- capture.output(print(f))
  expect_true(any(grepl("Latent statuses    : 3, 2, 3 (by occasion)", out,
                        fixed = TRUE)))
  out <- capture.output(summary(f))
  expect_false(any(grepl("Status 3 .*0\\.000", out)))
  out <- capture.output(measurement_summary(f))
  i <- grep("--- T2 ---", out, fixed = TRUE)
  expect_false(any(grepl("Class 3", out[i:(i + 8)])))
  out <- capture.output(classification_diagnostics(f))
  expect_true(any(grepl("Assigned 2", out)))
  rm <- paste(capture.output(print(report_methods(f))), collapse = " ")
  expect_match(rm, "(3, 2 and 3 statuses, in occasion order)", fixed = TRUE)
  pdf(NULL); on.exit(grDevices::dev.off())
  expect_silent(plot(f, "transitions"))
  expect_silent(plot(f, "profiles"))
})

test_that("unequal statuses are refused where they have no meaning", {
  X <- .unequal_sim()
  expect_error(.fit_u(X, measurement_invariance = "full"),
               "cannot all be held equal")
  expect_error(.fit_u(X, transition_invariance = "full"),
               "transition table of the same shape")
  expect_error(.fit_u(X, mover_stayer = TRUE), "not available yet with")
  expect_error(.fit_u(X, group = rep(1:2, length.out = nrow(X))), "group")
  expect_error(.fit_u(X, predictors_transition = data.frame(x = rnorm(nrow(X))),
                      transition_effects = "by_origin"), "transition_effects")
  expect_error(.fit_u(X, K = c(3, 2)), "the data have 3 occasions")
  expect_error(.fit_u(X, measurement_invariance = "partial",
                      invariant_statuses = 1:3), "occasion 2 has only")
  expect_error(.fit_u(X, K = c(3, 2.5, 3)), "whole numbers")
})

test_that("a status tie over the shared statuses fits and is counted", {
  X <- .unequal_sim()
  f <- .fit_u(X, measurement_invariance = "partial", invariant_statuses = 1:2,
              standard_errors = FALSE)
  # statuses 1-2 tied over all three occasions: 2 x 5 cells instead of 6 x 5
  expect_identical(as.integer(f$n_params), 2L + 3L + 4L + 40L - 20L)
})

test_that("forbidden moves are given in each pair's own shape", {
  X <- .unequal_sim()
  fb <- list(matrix(c(FALSE, TRUE, FALSE, FALSE, FALSE, FALSE), 3, 2),
             matrix(FALSE, 2, 3))
  f <- .fit_u(X, forbidden_transitions = fb, standard_errors = FALSE)
  expect_identical(transition_matrix(f)[[1]][2, 1], 0)
  expect_error(.fit_u(X, forbidden_transitions = matrix(FALSE, 3, 3)),
               "list of one matrix per pair")
})

test_that("covariates on the transitions reproduce the joint model in both shapes", {
  X <- .unequal_sim()
  set.seed(9); x <- data.frame(x = rnorm(nrow(X)))
  for (KK in list(c(3, 2), c(2, 3))) {
    cols <- if (KK[1] == 3) 1:10 else c(6:10, 11:15)
    fj <- suppressWarnings(fit_joint_classes(X[, cols[1:5]], X[, cols[6:10]],
      n_x = KK[1], n_y = KK[2], predictors_x = x, predictors_y = x,
      n_init = 4, random_state = 5, n_cores = 1, standard_errors = FALSE))
    fl <- suppressWarnings(fit_lta(X[, cols], measurement = "binary", n_statuses = KK, times = 2,
      predictors_initial = x, predictors_transition = x, n_init = 4,
      random_state = 5, n_cores = 1, standard_errors = FALSE))
    expect_identical(fl$metrics$ll, fj$metrics$ll)
    expect_identical(fl$n_params, fj$n_params)
    expect_identical(fl$tau_beta, fj$tau_beta)
  }
})

test_that("each pair's transition regression has its own destinations", {
  X <- .unequal_sim()
  set.seed(9); x <- data.frame(x = rnorm(nrow(X)))
  f <- .fit_u(X, predictors_initial = x, predictors_transition = x)
  # rows: destinations but the last; columns: intercept, origin dummies, x
  expect_identical(lapply(f$tau_beta, dim), list(c(2L, 4L), c(3L, 3L)))
  # delta 2 x 2, pair 1: 1 x (1 + 2 + 1), pair 2: 2 x (1 + 1 + 1), items 40
  expect_identical(as.integer(f$n_params), 4L + 4L + 6L + 40L)
  out <- capture.output(lta_covariate_summary(f))
  expect_true(any(grepl("last status of each occasion", out)))
  expect_false(any(grepl("to Status 3", out[grep("occasion 1 -> 2", out):
                                              grep("occasion 2 -> 3", out)])))
  expect_true(all(is.finite(sqrt(diag(vcov(f))))))
})

test_that("compare_longitudinal() compares numbers of statuses per occasion", {
  X <- .unequal_sim()
  cmp <- suppressMessages(suppressWarnings(compare_longitudinal(X, measurement = "binary",
    k_range = list(c(3, 2, 3), c(3, 3, 3), 2), model = "lta", times = 3,
    n_init = 4, random_state = 5, n_cores = 1, verbose = FALSE)))
  tab <- cmp$fit_table
  expect_identical(tab$Classes, c("3-2-3", "3-3-3", "2"))
  expect_identical(names(cmp$models), c("K3-2-3", "K3-3-3", "K2"))
  # Each row is the fit itself: the same count and likelihood as fitting it.
  f <- .fit_u(X)
  expect_identical(tab$Params[1], f$n_params)
  expect_equal(tab$LL[1], f$metrics$ll, tolerance = 1e-8)
  expect_identical(cmp$best_k, tab$Classes[which.min(tab$BIC)])
  # Every row frees the items over time, so the rows differ in counts alone.
  f3 <- .fit_u(X, K = 3, measurement_invariance = "none")
  expect_identical(tab$Params[2], f3$n_params)
  expect_equal(tab$LL[2], f3$metrics$ll, tolerance = 1e-8)
  expect_false(any(tab$NoGain))
  out <- capture.output(print(cmp))
  expect_true(any(grepl("Best model according to BIC: 3-2-3 statuses", out,
                        fixed = TRUE)) || cmp$best_k != "3-2-3")
  pdf(NULL); on.exit(dev.off(), add = TRUE)
  expect_silent(plot(cmp))
  rm <- report_methods(cmp)
  expect_true(any(grepl("3-2-3, 3-3-3 and 2 statuses", unlist(rm), fixed = TRUE)))
  expect_s3_class(report_methods(cmp, k = c(3, 3, 3)), "methods_report")
  expect_error(blrt(cmp), "no such pairs")
  expect_error(compare_longitudinal(X, measurement = "binary", k_range = list(c(3, 2, 3)),
                                    model = "rmlca", times = 3),
               "for model = \"lta\" only")
})

test_that("the variance prior is spread over each occasion's real statuses", {
  set.seed(7)
  n <- 300; J <- 3; Ks <- c(3, 2, 3)
  mu <- rbind(c(-2, -2, -2), c(2, 2, 2), c(-2, 2, 0))
  X <- do.call(cbind, lapply(Ks, function(k)
    mu[sample.int(k, n, TRUE), ] + matrix(rnorm(n * J), n)))
  colnames(X) <- sprintf("y%d_%d", rep(seq_len(J), 3), rep(1:3, each = J))
  f <- suppressWarnings(fit_lta(X, n_statuses = Ks, times = 3,
    measurement = "continuous", n_init = 4, random_state = 5, n_cores = 1))
  ns <- asNamespace("mixtureEM")
  a <- ns$.bayes_alpha(f$mm$models[[1]], "variances")
  vt <- 0
  for (t in 1:3) {
    s2 <- ns$.marginal_var(f$data[, ns$.time_block_cols(t, J), drop = FALSE], NULL)
    v  <- f$mm$models[[t]]$parameters$covariances[seq_len(Ks[t]), , drop = FALSE]
    vt <- vt - 0.5 * (a / Ks[t]) * sum(log(v) + sweep(1 / v, 2, s2, "*"))
  }
  expect_equal(ns$.lta_log_prior(f, f$data, 1, NULL),
               ns$.lta_log_prior_dt(f, 1) + vt, tolerance = 1e-10)
})
