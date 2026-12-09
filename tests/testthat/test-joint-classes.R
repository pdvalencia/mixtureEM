# ==============================================================================
# Two latent class variables in one model: fit_joint_classes()
# ==============================================================================
#
# Structural checks. The fit is the padded two-occasion LTA, so it must keep
# that fit's likelihood exactly while counting only the parameters that touch
# data, and its coefficients must be the reference-class contrasts of the
# fitted table.

sim_joint <- function(n, K1, K2, Ja, Js, seed) {
  set.seed(seed)
  x <- sample(seq_len(K1), n, TRUE)
  y <- vapply(x, function(a) sample(seq_len(K2), 1, prob = c(4, rep(1, K2 - 1))[
    (seq_len(K2) - a) %% K2 + 1]), integer(1))
  A <- sapply(seq_len(Ja), function(j) rbinom(n, 1, c(0.85, 0.15, 0.5)[x]))
  S <- sapply(seq_len(Js), function(j) rbinom(n, 1, c(0.85, 0.15, 0.5)[y]))
  list(A = A, S = S)
}

test_that("unequal classes and items: same likelihood as the padded fit, padding not counted", {
  d <- sim_joint(500, 3, 2, 5, 4, seed = 21)
  f <- fit_joint_classes(d$A, d$S, n_x = 3, n_y = 2, n_init = 5,
                         random_state = 2, smoothing = 0,
                         bayes_constants = list(categorical = 0))
  X <- cbind(d$A, d$S, NA)
  forb <- matrix(FALSE, 3, 3); forb[, 3] <- TRUE
  g <- fit_lta(X, n_statuses = 3, times = 2, measurement = "binary",
               measurement_invariance = "none", forbidden_transitions = forb,
               n_init = 5, random_state = 2, smoothing = 0,
               bayes_constants = list(categorical = 0), standard_errors = FALSE)
  expect_equal(f$metrics$ll, g$metrics$ll, tolerance = 1e-6)
  # (3 - 1) x + 3 x (2 - 1) association + 3 x 5 + 2 x 4 items = 28; the
  # padded fit also counts the padded item (3) and the padded y class (4).
  expect_equal(f$n_params, 28)
  expect_equal(g$n_params - f$n_params, 7)
  expect_equal(f$metrics$bic, -2 * f$metrics$ll + log(500) * 28)

  expect_equal(unname(rowSums(f$conditional)), rep(1, 3))
  expect_equal(sum(f$joint), 1, tolerance = 1e-8)
})

test_that("the coefficients are the reference-class contrasts of the fitted table", {
  d <- sim_joint(500, 3, 3, 4, 4, seed = 22)
  f <- fit_joint_classes(d$A, d$S, n_x = 3, n_y = 3, n_init = 5,
                         random_state = 3)
  a  <- f$association
  lt <- log(f$conditional)
  lo <- function(k, j) lt[k, j] - lt[k, 3]
  expect_equal(nrow(a), 6)
  expect_equal(a$estimate[a$y == "Y#2" & a$term == "Intercept"], lo(3, 2),
               tolerance = 1e-8)
  expect_equal(a$estimate[a$y == "Y#1" & a$term == "X#2"],
               lo(2, 1) - lo(3, 1), tolerance = 1e-8)
  expect_true(all(is.finite(a$se) & a$se > 0))
  expect_output(print(f), "P\\(y \\| x\\)")
})

test_that("y_effects names covariates and is checked", {
  d <- sim_joint(300, 2, 2, 4, 4, seed = 23)
  z <- data.frame(w = rnorm(300), x = rnorm(300))
  f <- fit_joint_classes(d$A, d$S, n_x = 2, n_y = 2, predictors_y = z,
                         y_effects = c(w = "by_x"), n_init = 3,
                         random_state = 4)
  a <- f$association
  expect_setequal(a$term, c("Intercept", "X#1", "w", "x"))
  expect_equal(sum(a$term == "w"), 2)          # base and the X#1 difference
  expect_error(fit_joint_classes(d$A, d$S, predictors_y = z,
                                 y_effects = c(v = "by_x")), "not in")
})

test_that("a smaller x: without covariates, the same model as the swap", {
  d <- sim_joint(500, 2, 3, 4, 5, seed = 25)
  args <- list(n_init = 5, random_state = 2, smoothing = 0,
               bayes_constants = list(categorical = 0), standard_errors = FALSE)
  f <- do.call(fit_joint_classes, c(list(d$A, d$S, n_x = 2, n_y = 3), args))
  g <- do.call(fit_joint_classes, c(list(d$S, d$A, n_x = 3, n_y = 2), args))
  expect_lt(abs(f$metrics$ll - g$metrics$ll), 1e-4)
  # (2 - 1) x + 2 x (3 - 1) association + 2 x 4 + 3 x 5 items = 28, and the
  # swap counts the same model the other way round.
  expect_equal(f$n_params, 28)
  expect_equal(g$n_params, 28)
  expect_equal(f$delta[3], 0)
  expect_equal(dim(f$joint), c(2L, 3L))
  expect_equal(sort(as.vector(f$joint)), sort(as.vector(g$joint)),
               tolerance = 1e-3)
})

test_that("a smaller x with covariates on both: the padded class is no category", {
  d <- sim_joint(400, 2, 3, 4, 5, seed = 26)
  z <- data.frame(w = rbinom(400, 1, 0.5))
  f <- fit_joint_classes(d$A, d$S, n_x = 2, n_y = 3, predictors_x = z,
                         predictors_y = z, y_effects = c(w = "by_x"),
                         n_init = 3, random_state = 5)
  # x logit on [1, w] = 2; items 2 x 4 + 3 x 5 = 23; two y logits on
  # [1, X#1, w, w x X#1] = 8. 33 in all.
  expect_equal(f$n_params, 33)
  expect_equal(dim(f$delta_beta), c(2L, 2L))
  expect_equal(dim(f$tau_beta[[1]]), c(3L, 4L))
  expect_true(all(exp(.lta_log_delta(f))[, 3] < 1e-290))
  expect_equal(unname(rowSums(f$conditional)), rep(1, 2))
  a <- f$association
  expect_equal(nrow(a), 8)
  expect_true(all(is.finite(a$se) & a$se > 0))
})

test_that("covariates on a smaller y: the padded class has no category", {
  d <- sim_joint(400, 3, 2, 5, 4, seed = 24)
  z <- data.frame(w = rbinom(400, 1, 0.5))
  f <- fit_joint_classes(d$A, d$S, n_x = 3, n_y = 2, predictors_y = z,
                         n_init = 3, random_state = 5)
  # (3 - 1) x + 3 x 5 + 2 x 4 items + one y logit on [1, 2 X, w] = 29.
  expect_equal(f$n_params, 29)
  expect_equal(dim(f$tau_beta[[1]]), c(2L, 4L))
  lt <- .lta_log_tau(f)[[1]]
  expect_true(all(vapply(lt, function(M) all(exp(M[, 3]) < 1e-290), TRUE)))
  expect_equal(unname(rowSums(f$conditional)), rep(1, 3))
  a <- f$association
  expect_equal(a$term, c("Intercept", "X#1", "X#2", "w"))
  expect_true(all(is.finite(a$se) & a$se > 0))
  # a forbidden move that is not a whole destination still has no logit form
  forb <- matrix(FALSE, 3, 3); forb[1, 3] <- TRUE
  expect_error(fit_lta(cbind(d$A, d$S, NA), measurement = "binary", n_statuses = 3, times = 2,
                       forbidden_transitions = forb, predictors_transition = z,
                       n_init = 1), "whole destinations")
})

test_that("ordinal items with unequal item counts: the padded item stays finite", {
  # The padding is an all-missing item column; at zero priors its counts are
  # 0/0, which once turned every start's log-likelihood into NaN.
  d <- sim_joint(400, 3, 2, 5, 4, seed = 25)
  d$A[, 1:2] <- d$A[, 1:2] + rbinom(400 * 2, 1, 0.3)     # three categories
  d$S[, 1:2] <- d$S[, 1:2] + rbinom(400 * 2, 1, 0.3)     # paired alike
  f <- fit_joint_classes(d$A, d$S, n_x = 3, n_y = 2,
                         measurement_x = "ordinal", measurement_y = "ordinal",
                         n_init = 2, random_state = 6, smoothing = 0,
                         bayes_constants = list(categorical = 0),
                         standard_errors = FALSE)
  expect_true(is.finite(f$metrics$ll))
  expect_false(anyNA(f$mm$models[[2]]$parameters$pis))
})

test_that("two-step: step 1 is the two separate LCAs, step 2 keeps their items", {
  d <- sim_joint(500, 3, 2, 5, 4, seed = 25)
  z <- data.frame(w = rbinom(500, 1, 0.5))
  zero <- list(categorical = 0)
  f <- fit_joint_classes(d$A, d$S, n_x = 3, n_y = 2, n_steps = 2,
                         predictors_y = z, y_effects = c(w = "by_x"),
                         n_init = 5, random_state = 6, smoothing = 0,
                         bayes_constants = zero)
  # With no association the joint likelihood factorises, so step 1's is the
  # sum of the two separate analyses'.
  la <- fit_mixture(d$A, n_classes = 3, measurement = "binary", n_init = 5,
                    random_state = 6, smoothing = 0, bayes_constants = zero)
  ls <- fit_mixture(d$S, n_classes = 2, measurement = "binary", n_init = 5,
                    random_state = 6, smoothing = 0, bayes_constants = zero)
  expect_equal(f$step1$metrics$ll, la$metrics$ll + ls$metrics$ll,
               tolerance = 1e-5)
  expect_identical(f$mm$models, f$step1$mm$models)
  expect_gte(f$metrics$ll, f$step1$metrics$ll)
  expect_true(isTRUE(f$se$twostep))
  idx2 <- .lta_par_split(.lta_par_layout(f))$structural
  expect_true(all(diag(f$se$vcov)[idx2] >= diag(f$se$twostep_V2) - 1e-12))
  expect_output(print(f), "Two-step")
  expect_error(fit_joint_classes(d$A, d$S, n_steps = 3), "1 or 2")
})

test_that("item slopes: step 1 is the two separate LCAs with their DIF, step 2 keeps them", {
  d <- sim_joint(600, 2, 2, 4, 4, seed = 27)
  set.seed(28)
  x <- rbinom(600, 1, 0.5)
  # Shift one item on each side for x = 1, whatever the class.
  d$A[, 2] <- ifelse(x == 1 & runif(600) < 0.3, 1, d$A[, 2])
  d$S[, 3] <- ifelse(x == 1 & runif(600) < 0.3, 1, d$S[, 3])
  colnames(d$A) <- paste0("a", 1:4); colnames(d$S) <- paste0("s", 1:4)
  px <- data.frame(x = x)
  zero <- list(categorical = 0)
  pi <- list(a2 = px, s3 = px)
  f <- fit_joint_classes(d$A, d$S, n_steps = 2, predictors_x = px,
                         predictors_y = px, predictors_items = pi,
                         n_init = 5, random_state = 3, smoothing = 0,
                         bayes_constants = zero)
  # Step 1 regresses each variable on x beside the item slopes, and without
  # the association the likelihood factorises into the two LCAs.
  lca <- function(Y, it) fit_mixture(Y + 1, n_classes = 2, measurement = "ordinal",
                                     cats = rep(2L, 4),
                                     predictors = ~ x, data = px,
                                     predictors_items = setNames(list(~ x), it),
                                     n_init = 5, random_state = 3, smoothing = 0,
                                     bayes_constants = zero)
  la <- lca(d$A, "a2"); ls <- lca(d$S, "s3")
  expect_equal(f$step1$metrics$ll, la$metrics$ll + ls$metrics$ll,
               tolerance = 1e-5)
  expect_identical(f$dif$beta, f$step1$dif$beta)
  expect_true(all(f$dif$beta[, c(2, 7), 1] != 0))
  expect_true(isTRUE(f$se$twostep))
  idx2 <- .lta_par_split(.lta_par_layout(f))$structural
  expect_true(all(diag(f$se$vcov)[idx2] >= diag(f$se$twostep_V2) - 1e-12))

  # One step: two slopes beyond the model without them.
  g1 <- fit_joint_classes(d$A, d$S, predictors_x = px, predictors_y = px,
                          predictors_items = pi, n_init = 5, random_state = 3,
                          smoothing = 0, bayes_constants = zero)
  g0 <- fit_joint_classes(d$A, d$S, predictors_x = px, predictors_y = px,
                          n_init = 5, random_state = 3, smoothing = 0,
                          bayes_constants = zero, standard_errors = FALSE)
  expect_equal(g1$n_params, g0$n_params + 2)
  expect_gte(g1$metrics$ll, f$metrics$ll - 1e-6)

  expect_error(fit_joint_classes(d$A, d$S, predictors_items = px), "named list")
  expect_error(fit_joint_classes(unname(d$A), d$S, predictors_items = pi),
               "column names")
})

test_that("a binary item paired with a three-category one: no empty category", {
  # Paired by position, the binary `y` items would inherit the third
  # category of the `x` items beside them; the stacked layout gives each
  # item its own.
  d <- sim_joint(400, 3, 2, 5, 4, seed = 30)
  d$A[, 1:2] <- d$A[, 1:2] + rbinom(400 * 2, 1, 0.3)
  f <- fit_joint_classes(d$A, d$S, n_x = 3, n_y = 2,
                         measurement_x = "ordinal", measurement_y = "binary",
                         n_init = 2, random_state = 7, smoothing = 0,
                         bayes_constants = list(categorical = 0),
                         standard_errors = FALSE)
  expect_true(f$joint_stacked)
  # (3 - 1) x + 3 x (2 - 1) association + 3 x (2 x 2 + 3) + 2 x 4 items.
  expect_equal(f$n_params, 34)
})

test_that("the stacked layout prices each item's prior once, over its own classes", {
  # Each item is one measurement equation, answered at one occasion, so it
  # carries one prior term spread over its own variable's classes: the `x`
  # items over 3, the `y` items over 2, never over the padded third `y` row.
  d <- sim_joint(400, 3, 2, 5, 4, seed = 30)
  d$A[, 1:2] <- d$A[, 1:2] + rbinom(400 * 2, 1, 0.3)
  g <- fit_joint_classes(d$A, d$S, n_x = 3, n_y = 2,
                         measurement_x = "ordinal", measurement_y = "binary",
                         n_init = 2, random_state = 7, standard_errors = FALSE)
  expect_true(g$joint_stacked)
  X <- as.matrix(g$data)
  m <- g$mm$models[[1]]
  a <- .bayes_alpha(m, "categorical")
  items <- cbind(d$A, d$S)
  hand <- .lta_log_prior_dt(g, 1)
  for (j in seq_len(ncol(items))) {
    rows <- seq_len(if (j <= ncol(d$A)) 3 else 2)
    v  <- items[, j]
    mj <- tabulate(match(v, sort(unique(v)))) / sum(!is.na(v))
    p  <- m$parameters$pis[rows, .ordinal_pis_cols(m$cats, j), drop = FALSE]
    hand <- hand + (a / length(rows)) * sum(sweep(log(p), 2, mj, "*"))
  }
  expect_equal(.lta_log_prior(g, X, alpha = 1), hand, tolerance = 1e-10)
  # The finish climbs the same number.
  pen <- .lta_penalty(g, X, .lta_par_layout(g), 1)
  expect_equal(pen$value, hand, tolerance = 1e-10)
})

test_that("no association: the two separate LCAs, tested on (K1 - 1)(K2 - 1) df", {
  d <- sim_joint(500, 3, 2, 5, 4, seed = 29)
  zero <- list(categorical = 0)
  f0 <- fit_joint_classes(d$A, d$S, n_x = 3, n_y = 2, association = "none",
                          n_init = 5, random_state = 8, smoothing = 0,
                          bayes_constants = zero)
  f1 <- fit_joint_classes(d$A, d$S, n_x = 3, n_y = 2, n_init = 5,
                          random_state = 8, smoothing = 0,
                          bayes_constants = zero)
  la <- fit_mixture(d$A, n_classes = 3, measurement = "binary", n_init = 5,
                    random_state = 8, smoothing = 0, bayes_constants = zero)
  ls <- fit_mixture(d$S, n_classes = 2, measurement = "binary", n_init = 5,
                    random_state = 8, smoothing = 0, bayes_constants = zero)
  expect_equal(f0$metrics$ll, la$metrics$ll + ls$metrics$ll, tolerance = 1e-5)
  # (3 - 1) x + (2 - 1) y + 3 x 5 + 2 x 4 items.
  expect_equal(f0$n_params, 26)
  lt <- lr_test(f0, f1)
  expect_equal(lt$df, 2)
  expect_equal(lt$statistic, 2 * (f1$metrics$ll - f0$metrics$ll))
  # The y share is one logit, its SE the observed information's.
  expect_equal(f0$association$term, "Intercept")
  expect_equal(f0$association$estimate,
               log(f0$conditional[1, 1] / f0$conditional[1, 2]), tolerance = 1e-8)
  expect_true(is.finite(f0$association$se) && f0$association$se > 0)
  expect_equal(unname(f0$conditional[1, ]), unname(f0$conditional[3, ]))
  expect_output(print(f0), "No association")
  z <- data.frame(w = rbinom(500, 1, 0.5))
  expect_error(fit_joint_classes(d$A, d$S, n_x = 3, n_y = 2,
                                 predictors_y = z, y_effects = "by_x",
                                 association = "none"),
               "needs the association")
})

test_that("no association, two-step: tested against the association on one step 1", {
  d <- sim_joint(500, 3, 2, 5, 4, seed = 31)
  z <- data.frame(w = rbinom(500, 1, 0.5))
  zero <- list(categorical = 0)
  fit <- function(...) fit_joint_classes(d$A, d$S, n_x = 3, n_y = 2,
                                         n_steps = 2, n_init = 5,
                                         random_state = 9, smoothing = 0,
                                         bayes_constants = zero, ...)
  f1 <- fit(predictors_y = z)
  f0 <- fit(predictors_y = z, association = "none")
  expect_identical(f0$mm$models, f1$mm$models)
  expect_true(isTRUE(f0$se$twostep))
  expect_setequal(f0$association$term, c("Intercept", "w"))
  expect_equal(lr_test(f0, f1)$df, 2)
  # Step 1 is the model with every structural parameter at zero, counted
  # without the padding: the association and w's slope.
  expect_equal(lr_test(f1$step1, f1)$df, 3)
  # Without covariates the no-association model is step 1 itself.
  g0 <- fit(association = "none")
  expect_equal(g0$metrics$ll, f1$step1$metrics$ll, tolerance = 1e-8)
  expect_equal(lr_test(g0, f1)$df, 3)
})

test_that("no association, two-step, covariates on x only: the two-step SEs", {
  # The y side is one shared prevalence vector, outside the ordinary packing;
  # its two-step variance is taken on the reduced vector.
  d <- sim_joint(500, 3, 2, 5, 4, seed = 31)
  z <- data.frame(w = rbinom(500, 1, 0.5))
  f <- fit_joint_classes(d$A, d$S, n_x = 3, n_y = 2, n_steps = 2,
                         predictors_x = z, association = "none", n_init = 5,
                         random_state = 9, smoothing = 0,
                         bayes_constants = list(categorical = 0))
  expect_false(is.null(f$se))
  expect_true(isTRUE(f$se$twostep))
  expect_match(f$se$method, "Two-step pseudo-ML")
  idx2 <- .lta_par_split(.lta_par_layout(f))$structural
  v <- diag(f$se$vcov)[idx2]
  expect_true(all(is.finite(v)))
  # The x regression's corrected variance carries step 1's uncertainty.
  expect_true(all(v >= diag(f$se$twostep_V2) - 1e-12))
  expect_true(all(is.finite(f$association$se) & f$association$se > 0))
})

test_that("two-step: a step 1 handed over is reused, or continued from the two LCAs", {
  d <- sim_joint(500, 3, 2, 5, 4, seed = 33)
  z <- data.frame(w = rbinom(500, 1, 0.5))
  zero <- list(categorical = 0)
  fit <- function(...) fit_joint_classes(d$A, d$S, n_x = 3, n_y = 2,
                                         n_steps = 2, n_init = 3,
                                         random_state = 4, smoothing = 0,
                                         bayes_constants = zero, ...)
  f1 <- fit(predictors_y = z)
  # Step 1 searched as the two LCAs is still the joint step-1 model at their
  # solution, and an EM run from it moves nothing.
  la <- fit_mixture(d$A, n_classes = 3, measurement = "binary", n_init = 3,
                    random_state = 4, smoothing = 0,
                    bayes_constants = list(categorical = 0, latent = 0))
  ls <- fit_mixture(d$S, n_classes = 2, measurement = "binary", n_init = 3,
                    random_state = 4, smoothing = 0,
                    bayes_constants = list(categorical = 0, latent = 0))
  expect_equal(f1$step1$metrics$ll, la$metrics$ll + ls$metrics$ll,
               tolerance = 1e-6)
  expect_lte(f1$step1$n_iter, 5)

  # A previous fit's step 1, reused: the same fit as one searching its own.
  f2  <- fit(predictors_y = z, y_effects = c(w = "by_x"))
  f2r <- fit(predictors_y = z, y_effects = c(w = "by_x"), step1 = f1)
  expect_identical(f2r$step1$mm$models, f2$step1$mm$models)
  expect_equal(f2r$metrics$ll, f2$metrics$ll, tolerance = 1e-10)
  expect_equal(f2r$n_params, f2$n_params)
  expect_equal(f2r$step1$n_params, f1$step1$n_params)
  expect_equal(lr_test(f1, f2r)$df, lr_test(f1, f2)$df)

  # The two LCAs, handed over.
  f3 <- fit(predictors_y = z, step1 = list(x = la, y = ls))
  expect_equal(f3$metrics$ll, f1$metrics$ll, tolerance = 1e-6)
  # The redirected no-association fit is step 1 itself.
  g0 <- fit(association = "none", step1 = f1)
  expect_equal(g0$metrics$ll, f1$step1$metrics$ll, tolerance = 1e-6)

  expect_error(fit(predictors_y = z, step1 = list(x = ls, y = la)), "n_x")
  expect_error(fit_joint_classes(d$A[, -1], d$S, n_x = 3, n_y = 2,
                                 n_steps = 2, step1 = f1), "other items")
  expect_error(fit_joint_classes(d$A, d$S, n_x = 3, n_y = 2, step1 = f1),
               "n_steps = 2")
})

test_that("two-step SEs: step 1's curvature is kept for the next model on that step 1 only", {
  d <- sim_joint(400, 3, 2, 5, 4, seed = 35)
  z <- data.frame(w = rbinom(400, 1, 0.5))
  cache <- mixtureEM:::.lta_curvature_cache
  real  <- mixtureEM:::.lta_shared_curvature_fit
  runs  <- 0L
  local_mocked_bindings(.lta_shared_curvature_fit = function(...) {
    runs <<- runs + 1L
    real(...)
  })
  fit <- function(...) fit_joint_classes(d$A, d$S, n_x = 3, n_y = 2,
                                         n_steps = 2, n_init = 3,
                                         random_state = 4, n_cores = 1, ...)
  rm(list = ls(cache), envir = cache)
  f1 <- fit(predictors_y = z)
  expect_equal(runs, 1L)
  # A second structural model on the same step 1 reads the kept curvature,
  # and its variance is the one a cold call computes.
  f2 <- fit(predictors_y = z, y_effects = c(w = "by_x"), step1 = f1)
  expect_equal(runs, 1L)
  rm(list = ls(cache), envir = cache)
  f2c <- fit(predictors_y = z, y_effects = c(w = "by_x"), step1 = f1)
  expect_equal(runs, 2L)
  expect_identical(f2$se$vcov, f2c$se$vcov)
  # Other smoothing is another step-1 objective, never the kept curvature.
  s1 <- f1$step1
  X  <- as.matrix(s1$data)
  a  <- mixtureEM:::.lta_shared_curvature(s1, X, alpha = 0.25)
  b  <- mixtureEM:::.lta_shared_curvature(s1, X, alpha = 2)
  expect_equal(runs, 4L)
  expect_false(isTRUE(all.equal(a$V, b$V)))
})

test_that("the default prior is spread over each variable's own classes, never the padding", {
  # Both directions: a smaller `y` (padded destination) with fewer `y`
  # items, and a smaller `x` (padded origin) with fewer `x` items. The
  # penalty's value and gradient must be the log-prior's, the fit must be
  # stationary on the penalised objective, and moving a padded cell -- a
  # padded class's item probabilities or a padded item column -- must leave
  # the log-prior where it was.
  cases <- list(list(K1 = 3, K2 = 2, Ja = 5, Js = 4),
                list(K1 = 2, K2 = 3, Ja = 4, Js = 5))
  for (cc in cases) {
    d   <- sim_joint(400, cc$K1, cc$K2, cc$Ja, cc$Js, seed = 31)
    fit <- fit_joint_classes(d$A, d$S, n_x = cc$K1, n_y = cc$K2, n_init = 3,
                             random_state = 1, standard_errors = FALSE)
    X   <- as.matrix(fit$data)
    w   <- fit$weights_vec
    lay <- .lta_par_layout(fit)
    par <- .lta_par_pack(fit, lay)
    lp  <- function(p) .lta_log_prior(.lta_par_unpack(p, fit, lay), X, 1)
    obj <- function(p) sum(w * .lta_ll_case(fit, X, p, lay)) + lp(p)
    fd  <- function(f) vapply(seq_along(par), function(j) {
      e <- numeric(length(par)); e[j] <- 1e-6
      (f(par + e) - f(par - e)) / 2e-6 }, 0)
    info <- paste(cc$K1, "x", cc$K2)
    expect_lt(max(abs(fd(obj))), 1e-3, label = info)
    pen <- .lta_penalty(fit, X, lay, 1)
    expect_equal(pen$value, lp(par), tolerance = 1e-10, info = info)
    expect_lt(max(abs(pen$gradient - fd(lp))), 1e-6, label = info)

    # The smaller variable also has the shorter item list here, so one
    # occasion holds both kinds of padding: its last status and last item.
    K  <- fit$n_statuses
    t_pad <- if (cc$K1 < K) 1L else 2L
    moved <- fit
    pis <- moved$mm$models[[t_pad]]$parameters$pis
    pis[K, ] <- 0.37
    pis[, max(cc$Ja, cc$Js)] <- 0.21
    moved$mm$models[[t_pad]]$parameters$pis <- pis
    expect_equal(.lta_log_prior(moved, X, 1), .lta_log_prior(fit, X, 1),
                 tolerance = 1e-12, info = info)
  }
})

test_that("measurement_summary() reports each variable's items under its own classes", {
  # Paired layout (binary items): block 1 holds x's items, block 2 y's.
  d <- sim_joint(400, 3, 2, 4, 3, seed = 41)
  colnames(d$A) <- paste0("a", 1:4); colnames(d$S) <- paste0("s", 1:3)
  f <- fit_joint_classes(d$A, d$S, n_x = 3, n_y = 2, n_init = 2,
                         random_state = 3, standard_errors = FALSE)
  expect_false(f$joint_stacked)
  out <- capture.output(tab <- measurement_summary(f))
  expect_true(any(grepl("Y#2", out)))
  expect_false(any(grepl("occasion|Item_", out)))
  expect_equal(unique(tab$item[tab$block == "x"]), paste0("a", 1:4))
  expect_equal(unique(tab$item[tab$block == "y"]), paste0("s", 1:3))
  expect_equal(nrow(tab), 4 * 3 + 3 * 2)
  pis <- f$mm$models
  r <- tab[tab$item == "a2" & tab$class == 3, ]
  expect_equal(r$estimate, unname(pis[[1]]$parameters$pis[3, 2]))
  expect_equal(r$overall, mean(d$A[, 2]))
  r <- tab[tab$item == "s3" & tab$class == 2, ]
  expect_equal(r$estimate, unname(pis[[2]]$parameters$pis[2, 3]))

  # Stacked layout (a three-category item beside binary ones): every
  # category of the three-category items, which sum to one in each class.
  d <- sim_joint(400, 3, 2, 5, 4, seed = 30)
  d$A[, 1:2] <- d$A[, 1:2] + rbinom(400 * 2, 1, 0.3)
  g <- fit_joint_classes(d$A, d$S, n_x = 3, n_y = 2,
                         measurement_x = "ordinal", measurement_y = "binary",
                         n_init = 2, random_state = 7, standard_errors = FALSE)
  expect_true(g$joint_stacked)
  out <- capture.output(tab <- measurement_summary(g))
  expect_true(any(grepl("ca_item1 (Cat 3)", out, fixed = TRUE)))
  expect_equal(nrow(tab), (2 * 3 + 3 * 1) * 3 + 4 * 2)
  sums <- tapply(tab$estimate[tab$item == "ca_item1"],
                 tab$class[tab$item == "ca_item1"], sum)
  expect_equal(as.vector(sums), rep(1, 3), tolerance = 1e-10)
  expect_equal(tab$overall[tab$item == "ca_item2" & tab$category == 3][1],
               mean(d$A[, 2] == 2))
  expect_equal(tab$overall[tab$item == "cs_item4"][1], mean(d$S[, 4]))
})

test_that("measurement_estimates() shows each variable's own items and classes, no padding", {
  # Paired: a smaller y (2 classes, 3 items) beside x (3 classes, 4 items).
  d <- sim_joint(400, 3, 2, 4, 3, seed = 41)
  colnames(d$A) <- paste0("a", 1:4); colnames(d$S) <- paste0("s", 1:3)
  f <- fit_joint_classes(d$A, d$S, n_x = 3, n_y = 2, n_init = 2,
                         random_state = 3)
  me <- suppressMessages(measurement_estimates(f, se = "hessian"))
  expect_equal(nrow(me), 4 * 3 + 3 * 2)
  expect_true(all(c("variable", "class") %in% names(me)))
  expect_false(any(c("occasion", "status", "block") %in% names(me)))
  expect_equal(unique(me$item[me$variable == "x"]), paste0("a", 1:4))
  expect_equal(unique(me$item[me$variable == "y"]), paste0("s", 1:3))
  expect_true(all(me$class[me$variable == "y"] <= 2))
  tab <- measurement_summary(f)
  expect_equal(me$estimate, tab$estimate[match(
    paste(me$variable, me$item, me$class),
    paste(tab$block, tab$item, tab$class))])
  expect_equal(dim(attr(me, "vcov")), c(18L, 18L))
  expect_equal(me$se, sqrt(diag(attr(me, "vcov"))), ignore_attr = TRUE)

  # Stacked: a three-category item set beside binary items.
  d <- sim_joint(400, 3, 2, 5, 4, seed = 30)
  d$A[, 1:2] <- d$A[, 1:2] + rbinom(400 * 2, 1, 0.3)
  g <- fit_joint_classes(d$A, d$S, n_x = 3, n_y = 2,
                         measurement_x = "ordinal", measurement_y = "binary",
                         n_init = 2, random_state = 7)
  me <- suppressMessages(measurement_estimates(g, se = "hessian"))
  tab <- measurement_summary(g)
  key <- function(v, i, k, c) paste(v, i, k, ifelse(is.na(c), 2, c))
  # The table lists both categories of a two-category item; the summary
  # shows the second. Every summary row is in the table, at its value.
  m <- match(key(tab$block, tab$item, tab$class, tab$category),
             key(me$variable, me$item, me$class, me$category))
  expect_false(anyNA(m))
  expect_equal(me$estimate[m], tab$estimate)
  expect_equal(nrow(me), 2 * 3 * 3 + 3 * 2 * 3 + 4 * 2 * 2)
  expect_true(all(me$class[me$variable == "y"] <= 2))
  expect_setequal(unique(me$item[me$variable == "y"]), paste0("cs_item", 1:4))
})

test_that("an argument fit_lta() does not take is refused, never ignored", {
  d <- sim_joint(120, 2, 2, 3, 3, seed = 5)
  # The names from before the x/y renaming used to fit 2 x 2 silently.
  expect_error(fit_joint_classes(d$A, d$S, n_ca = 3, n_init = 1),
               "`n_ca`; use `n_x`")
  expect_error(fit_joint_classes(d$A, d$S, constraints = data.frame(), n_init = 1),
               "does not know `constraints`")
  expect_error(fit_joint_classes(d$A, d$S, group = rep(1:2, 60), n_init = 1),
               "does not fit multiple-group models")
})

sim_joint_cont <- function(n, K1, K2, Ja, Js, seed) {
  set.seed(seed)
  x <- sample(seq_len(K1), n, TRUE)
  y <- vapply(x, function(a) sample(seq_len(K2), 1, prob = c(4, rep(1, K2 - 1))[
    (seq_len(K2) - a) %% K2 + 1]), integer(1))
  A <- sapply(seq_len(Ja), function(j) rnorm(n, c(0, 1.6, 0.8)[x], 1))
  S <- sapply(seq_len(Js), function(j) rnorm(n, c(0, 1.6, 0.8)[y], 1))
  list(A = A, S = S)
}
cont <- list(measurement_x = "continuous", measurement_y = "continuous")

test_that("continuous items, equal item counts: the two-occasion LTA with unequal statuses", {
  d <- sim_joint_cont(400, 3, 2, 3, 3, seed = 61)
  f <- do.call(fit_joint_classes, c(list(d$A, d$S, n_x = 3, n_y = 2, n_init = 3,
                                         random_state = 4, standard_errors = FALSE),
                                    cont))
  expect_false(f$joint_stacked)
  g <- fit_lta(cbind(d$A, d$S), n_statuses = c(3, 2), times = 2,
               measurement = "continuous", measurement_invariance = "none",
               n_init = 3, random_state = 4, standard_errors = FALSE)
  expect_equal(f$metrics$ll, g$metrics$ll, tolerance = 1e-6)
  # (3 - 1) x + 3 x (2 - 1) association + 2 x (3 x 3 + 2 x 3) means and variances.
  expect_equal(f$n_params, 35)
  expect_equal(f$n_params, g$n_params)
})

test_that("continuous items, unequal item counts: stacked, the prior priced once per item", {
  d <- sim_joint_cont(400, 3, 2, 4, 3, seed = 62)
  off <- list(smoothing = 0, bayes_constants = list(variances = 0))
  f0 <- do.call(fit_joint_classes, c(list(d$A, d$S, n_x = 3, n_y = 2,
                                          association = "none", n_init = 5,
                                          random_state = 2), cont, off))
  expect_true(f0$joint_stacked)
  lpa <- function(Y, K) fit_mixture(Y, n_classes = K, measurement = "continuous",
                                    variances_equal = FALSE, n_init = 5,
                                    random_state = 2, smoothing = 0,
                                    bayes_constants = list(variances = 0))
  la <- lpa(d$A, 3); ls <- lpa(d$S, 2)
  expect_equal(f0$metrics$ll, la$metrics$ll + ls$metrics$ll, tolerance = 1e-5)
  # (3 - 1) x + (2 - 1) y + 2 x (3 x 4 + 2 x 3) means and variances.
  expect_equal(f0$n_params, 39)

  # Default priors: the log-prior EM climbs is the one the finish climbs, and
  # the padded y class's items carry none of it.
  g <- do.call(fit_joint_classes, c(list(d$A, d$S, n_x = 3, n_y = 2, n_init = 2,
                                         random_state = 3, standard_errors = FALSE),
                                    cont))
  X  <- as.matrix(g$data)
  lp <- .lta_log_prior(g, X, alpha = 1)
  expect_equal(.lta_penalty(g, X, .lta_par_layout(g), 1)$value, lp,
               tolerance = 1e-8)
  moved <- g
  for (t in 1:2) {
    v <- moved$mm$models[[t]]$parameters$covariances
    v[3, 5:7] <- 7.5
    moved$mm$models[[t]]$parameters$covariances <- v
  }
  expect_equal(.lta_log_prior(moved, X, 1), lp, tolerance = 1e-12)
})

test_that("continuous items: summary, step 1 and refusals", {
  d <- sim_joint_cont(300, 2, 2, 3, 3, seed = 63)
  colnames(d$A) <- paste0("a", 1:3); colnames(d$S) <- paste0("s", 1:3)
  f <- do.call(fit_joint_classes, c(list(d$A, d$S, n_init = 2, random_state = 1,
                                         standard_errors = FALSE), cont))
  out <- capture.output(tab <- measurement_summary(f))
  expect_true(any(grepl("item means and variances by x class", out)))
  expect_false(any(grepl("probability of a 1", out)))
  expect_equal(nrow(tab), (3 + 3) * 2 * 2)
  r <- tab[tab$item == "s2" & tab$class == 1 & tab$parameter == "variance", ]
  expect_equal(r$estimate, unname(f$mm$models[[2]]$parameters$covariances[1, 2]))
  expect_equal(tab$overall[tab$item == "a1" & tab$parameter == "mean"][1],
               mean(d$A[, 1]))

  # Two-step: step 1 is the two separate profile analyses.
  t2 <- do.call(fit_joint_classes, c(list(d$A, d$S, n_steps = 2, n_init = 2,
                                          random_state = 1), cont))
  la <- fit_mixture(d$A, n_classes = 2, measurement = "continuous",
                    variances_equal = FALSE, n_init = 2, random_state = 1)
  expect_identical(t2$n_steps, 2L)
  expect_true(is.finite(t2$association$se[1]))
  expect_error(do.call(fit_joint_classes, c(list(d$A, d$S, n_steps = 2,
                                                 step1 = list(x = la, y = la)), cont)),
               "must be fit_mixture() fits", fixed = TRUE)

  expect_error(do.call(fit_joint_classes, c(list(d$A, d$S,
                         predictors_items = list(a1 = data.frame(z = rnorm(300)))),
                         cont)),
               "binary and ordinal items only")
})

# A continuous side beside a binary or ordinal one: each occasion holds a mixed
# block (continuous sub-model for x's items, binary/ordinal for y's).
sim_joint_mixed <- function(n, K1, K2, Ja, Js, seed, cats = 2, miss = 0,
                            sep = 1) {
  set.seed(seed)
  x <- sample(seq_len(K1), n, TRUE)
  y <- vapply(x, function(a) sample(seq_len(K2), 1, prob = c(4, rep(1, K2 - 1))[
    (seq_len(K2) - a) %% K2 + 1]), integer(1))
  A <- sapply(seq_len(Ja), function(j) rnorm(n, sep * c(0, 1.6, 0.8)[x], 1))
  S <- sapply(seq_len(Js), function(j) {
    u <- runif(n)
    if (cats == 2) as.integer(u < c(0.85, 0.15, 0.5)[y])
    else 1L + (u > c(0.7, 0.15, 0.3)[y]) + (u > c(0.9, 0.5, 0.8)[y])
  })
  if (miss > 0) S[matrix(runif(n * Js) < miss, n)] <- NA
  list(A = A, S = S)
}

test_that("a continuous side beside a binary one: the two separate analyses, and the full scores", {
  # Separated, so plain ML on the profile side has a maximum to reach.
  d <- sim_joint_mixed(400, 3, 2, 4, 5, seed = 71, miss = 0.1, sep = 2.5)
  off <- list(smoothing = 0, bayes_constants = list(categorical = 0, variances = 0))
  f0 <- do.call(fit_joint_classes, c(list(d$A, d$S, n_x = 3, n_y = 2,
                                          measurement_x = "continuous",
                                          association = "none", n_init = 5,
                                          random_state = 2), off))
  expect_true(f0$joint_stacked)
  expect_s3_class(f0$mm$models[[1]], "nested")
  la <- fit_mixture(d$A, n_classes = 3, measurement = "continuous",
                    variances_equal = FALSE, n_init = 5, random_state = 2,
                    smoothing = 0, bayes_constants = list(variances = 0))
  ls <- fit_mixture(d$S, n_classes = 2, measurement = "binary", n_init = 5,
                    random_state = 2, smoothing = 0,
                    bayes_constants = list(categorical = 0))
  expect_equal(f0$metrics$ll, la$metrics$ll + ls$metrics$ll, tolerance = 1e-5)
  # (3 - 1) x + (2 - 1) y + 2 x 3 x 4 means and variances + 2 x 5 probabilities.
  expect_equal(f0$n_params, 37)

  # With the association: every parameter is scored (no conditional SEs),
  # and the analytic scores are the derivatives of the likelihood.
  f <- do.call(fit_joint_classes, c(list(d$A, d$S, n_x = 3, n_y = 2,
                                         measurement_x = "continuous",
                                         n_init = 3, random_state = 2), off))
  expect_true(.lta_par_packable(f))
  expect_true(all(is.finite(f$association$se)))
  X <- as.matrix(f$data); w <- f$weights_vec
  layout <- .lta_par_layout(f)
  par <- .lta_par_pack(f, layout)
  sc <- .lta_score_matrix(f, X)
  expect_equal(ncol(sc$S), length(par))
  expect_false(sc$conditional)
  analytic <- colSums(sweep(sc$S, 1, w, "*"))
  at <- function(v) sum(w * .lta_ll_case(f, X, v, layout))
  eps <- 1e-5
  for (i in unique(round(seq(1, length(par), length.out = 12)))) {
    up <- dn <- par; up[i] <- up[i] + eps; dn[i] <- dn[i] - eps
    fd <- (at(up) - at(dn)) / (2 * eps)
    expect_lt(abs(analytic[i] - fd) / max(1, abs(fd)), 1e-4)
  }
  # The round trip through the packed vector is exact.
  expect_equal(.lta_par_pack(.lta_par_unpack(par, f, layout), layout), par,
               tolerance = 1e-10)
})

test_that("a mixed pair under the default priors: one objective, none of it on the padding", {
  d <- sim_joint_mixed(400, 3, 2, 4, 5, seed = 72)
  g <- fit_joint_classes(d$A, d$S, n_x = 3, n_y = 2, measurement_x = "continuous",
                         n_init = 2, random_state = 3, standard_errors = FALSE)
  X  <- as.matrix(g$data)
  lp <- .lta_log_prior(g, X, alpha = 1)
  expect_true(is.finite(lp))
  expect_equal(.lta_penalty(g, X, .lta_par_layout(g), 1)$value, lp,
               tolerance = 1e-8)
  # The padded y class (3) carries no prior on y's items.
  moved <- g
  for (t in 1:2) moved$mm$models[[t]]$models$binary$parameters$pis[3, ] <- 0.9
  expect_equal(.lta_log_prior(moved, X, 1), lp, tolerance = 1e-12)
})

test_that("binary/ordinal beside continuous: summary, coding, step 1", {
  d <- sim_joint_mixed(300, 2, 3, 3, 4, seed = 73, cats = 3)
  colnames(d$A) <- paste0("a", 1:3); colnames(d$S) <- paste0("s", 1:4)
  f <- fit_joint_classes(d$A, d$S, n_x = 2, n_y = 3, measurement_x = "continuous",
                         measurement_y = "ordinal", n_init = 2, random_state = 1,
                         standard_errors = FALSE)
  out <- capture.output(tab <- measurement_summary(f))
  expect_true(any(grepl("item means and variances by x class", out)))
  expect_true(any(grepl("item response probabilities by y class", out)))
  expect_equal(nrow(tab), 3 * 2 * 2 + 4 * 3 * 3)
  r <- tab[tab$item == "s2" & tab$class == 1 & tab$parameter == "probability", ]
  expect_equal(sum(r$estimate), 1, tolerance = 1e-10)
  expect_equal(tab$overall[tab$item == "a1" & tab$parameter == "mean"][1],
               mean(d$A[, 1]))

  # Binary x beside continuous y; a 1/2-coded binary side is the same fit.
  e <- sim_joint_mixed(300, 2, 2, 3, 4, seed = 74)
  b01 <- fit_joint_classes(e$S, e$A, measurement_y = "continuous", n_init = 2,
                           random_state = 1, standard_errors = FALSE)
  b12 <- fit_joint_classes(e$S + 1L, e$A, measurement_y = "continuous", n_init = 2,
                           random_state = 1, standard_errors = FALSE)
  expect_equal(b12$metrics$ll, b01$metrics$ll, tolerance = 1e-8)

  # Two-step: step 1 is a profile analysis and a class analysis.
  t2 <- fit_joint_classes(e$S, e$A, measurement_y = "continuous", n_steps = 2,
                          n_init = 2, random_state = 1)
  expect_identical(t2$n_steps, 2L)
  expect_true(is.finite(t2$association$se[1]))
  lb <- fit_mixture(e$S, n_classes = 2, measurement = "binary", n_init = 2,
                    random_state = 1)
  expect_error(fit_joint_classes(e$S, e$A, measurement_y = "continuous",
                                 n_steps = 2, step1 = list(x = lb, y = lb)),
               "(continuous), as this fit is", fixed = TRUE)
})

test_that("residual associations: Hagenaars's house building, symmetric and directed", {
  # Y = the open question (A, C), Z = the coin task (B, D); A and B are
  # answered in the same interview. Hagenaars (1988, pp. 398-399) prints
  # L2 1.94 on 3 df for a symmetric A-B link and 1.67 for A -> B, and 45.37
  # on 4 df without it. The estimates are the maximum-likelihood values.
  x <- house_building[c("open_nov70", "open_dec70")]
  y <- house_building[c("coins_nov70", "coins_dec70")]
  plain <- list(categorical = 0)
  s <- fit_joint_classes(x, y, residual_associations = c("open_nov70", "coins_nov70"),
                         smoothing = 0, bayes_constants = plain, n_init = 5,
                         random_state = 1, n_cores = 1)
  d <- fit_joint_classes(x, y, residual_associations = "open_nov70 -> coins_nov70",
                         smoothing = 0, bayes_constants = plain, n_init = 5,
                         random_state = 1, n_cores = 1)
  expect_s3_class(d, "joint_assoc")
  # Within half a unit of the fourth decimal the values are printed to.
  near4 <- function(x, y) expect_lt(max(abs(x - y)), 5.1e-5)
  near4(s$log_likelihood, -2905.5096)
  near4(d$log_likelihood, -2905.3799)
  expect_equal(c(s$n_params, d$n_params), c(12L, 12L))
  near4(s$associations$estimate, 1.0096)
  near4(s$associations$se, 0.1425)
  near4(d$associations$estimate, 1.0266)
  near4(d$associations$se, 0.1447)
  as <- absolute_fit(s); ad <- absolute_fit(d)
  near4(c(as$g2, ad$g2), c(1.9310, 1.6717))
  expect_equal(c(as$df, ad$df), c(3, 3))
  expect_equal(sum(d$joint), 1, tolerance = 1e-10)
  expect_equal(unname(rowSums(d$conditional)), c(1, 1))
  out <- capture.output(print(d))
  expect_true(any(grepl("open_nov70 -> coins_nov70", out, fixed = TRUE)))
  expect_false(any(grepl("missing items", out)))
  # Against the model without the link: one parameter, and the statistic is
  # the drop in L2.
  none <- fit_joint_classes(x, y, smoothing = 0, bayes_constants = plain,
                            n_init = 5, random_state = 1, n_cores = 1)
  lr <- suppressMessages(lr_test(none, d))
  expect_lt(abs(lr$statistic - (45.3722 - 1.6717)), 1e-3)
})

test_that("residual associations: what fit_joint_classes() refuses", {
  x <- house_building[c("open_nov70", "open_dec70")]
  y <- house_building[c("coins_nov70", "coins_dec70")]
  expect_error(fit_joint_classes(x, y, residual_associations = "open_nov70 -> open_dec70"),
               "same latent variable", fixed = TRUE)
  expect_error(fit_joint_classes(x, y, residual_associations = c("open_nov70", "nope")),
               "'nope'", fixed = TRUE)
  expect_error(fit_joint_classes(x, y, n_y = 3,
                                 residual_associations = c("open_nov70", "coins_nov70")),
               "different n_x and n_y", fixed = TRUE)
  expect_error(fit_joint_classes(x, y, residual_associations = list(
                 "open_nov70 -> coins_nov70", c("open_nov70", "coins_dec70"))),
               "cannot be in another link", fixed = TRUE)
})
