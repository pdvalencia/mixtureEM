# measurement_estimates() on a latent transition model (R/lta_measurement_se.R).
# Fixtures from helper-lta-packing.R.

.me_fit <- function(...) suppressWarnings(fit_lta(
  .lta_refine_sim(n = 250, K = 2, Tn = 2, J = 4), n_statuses = 2, times = 2,
  measurement = "binary", smoothing = 0, bayes_constants = .ml, n_init = 5, random_state = 3,
  n_cores = 1, ...))

test_that("an invariant LTA reports each item parameter once, with SEs", {
  fit <- .me_fit()
  me <- measurement_estimates(fit, "hessian")
  expect_equal(nrow(me), 4 * 2)
  expect_true(all(me$occasion == "all"))
  expect_named(me, c("occasion", "parameter", "item", "category", "status",
                     "estimate", "se", "z", "p_value", "boundary"))
  expect_true(all(is.finite(me$se)))
  # The delta method on a logit: se(p) = p (1 - p) se(logit), the logit's
  # variance read off the fit's own covariance.
  lay  <- .lta_par_layout(fit)
  cols <- .lta_layout_cols(lay)
  b    <- Find(function(b) b$kind == "rho" && b$j == 2, cols)
  p    <- fit$mm$models[[1]]$parameters$pis[, 2]
  ref  <- p * (1 - p) * sqrt(diag(fit$se$vcov)[b$cols])
  got  <- me$se[me$item == unique(me$item)[2]]
  expect_equal(got, ref, tolerance = 1e-5)
})

test_that("the variance is formed again for an estimator the fit lacks", {
  fit_h <- .me_fit()
  fit_r <- .me_fit(standard_errors = "robust")
  h1 <- measurement_estimates(fit_h, "hessian")
  h2 <- measurement_estimates(fit_r, "hessian")   # recomputed
  expect_equal(h2$se, h1$se, tolerance = 1e-6)
  r1 <- measurement_estimates(fit_h, "robust")    # recomputed
  r2 <- measurement_estimates(fit_r, "robust")
  expect_equal(r1$se, r2$se, tolerance = 1e-6)
  expect_false(isTRUE(all.equal(r1$se, h1$se, tolerance = 1e-4)))
  o <- measurement_estimates(fit_h, "opg")
  expect_true(all(is.finite(o$se)))
  expect_identical(attr(o, "method"), "Outer product of the case scores")
})

test_that("a non-invariant LTA reports each occasion", {
  fit <- .me_fit(measurement_invariance = "none")
  me <- measurement_estimates(fit, "hessian")
  expect_equal(nrow(me), 2 * 4 * 2)
  expect_setequal(unique(me$occasion), fit$longitudinal$time_labels)
  expect_true(all(is.finite(me$se)))
})

test_that("ordinal items are labelled by item and category", {
  X <- .lta_ordinal_sim(n = 150, Tn = 2)
  fit <- suppressWarnings(fit_lta(X, n_statuses = 2, times = 2,
    measurement = "ordinal", n_init = 3, random_state = 1, n_cores = 1))
  me <- measurement_estimates(fit, "hessian")
  expect_equal(nrow(me), sum(c(3, 3, 2)) * 2)
  expect_equal(me$category[me$status == 1], c(1, 2, 3, 1, 2, 3, 1, 2))
  expect_true(all(is.finite(me$se)))
})

test_that("categorical items get the standard errors of the same model fitted as ordinal", {
  # With a free threshold per status the ordinal model is the nominal one
  # written in cumulative logits, and a nominal item is packed that way.
  X <- .lta_ordinal_sim(n = 150, Tn = 2)
  fit <- function(meas) suppressWarnings(fit_lta(X, n_statuses = 2, times = 2,
    measurement = meas, n_init = 3, random_state = 1, n_cores = 1))
  fc <- fit("categorical"); fo <- fit("ordinal")
  expect_equal(fc$metrics$ll, fo$metrics$ll, tolerance = 1e-8)
  expect_false(isTRUE(fc$se$conditional))
  mc <- measurement_estimates(fc, "hessian")
  mo <- measurement_estimates(fo, "hessian")
  expect_true(all(is.finite(mc$se)))
  key <- function(d) paste(d$item, d$category, d$status, d$occasion)
  mo <- mo[match(key(mc), key(mo)), ]
  expect_equal(mc$estimate, mo$estimate, tolerance = 1e-6)
  expect_equal(mc$se, mo$se, tolerance = 1e-5)
  # The analytic scores against central differences of the log-likelihood.
  lay <- .lta_par_layout(fc); par <- .lta_par_pack(fc, lay)
  g <- colSums(fc$weights_vec * .lta_score_matrix(fc, X)$S)
  fd <- vapply(seq_along(par), function(j) {
    h <- 1e-5 * max(1, abs(par[j])); a <- par; a[j] <- a[j] + h
    b <- par; b[j] <- b[j] - h
    sum(fc$weights_vec * (.lta_ll_case(fc, X, a, lay) -
                            .lta_ll_case(fc, X, b, lay))) / (2 * h)
  }, numeric(1))
  expect_lt(max(abs(g - fd)), 1e-5)
})

test_that("item covariates are refused and a stepwise fit reports step 1", {
  fit <- .me_fit()
  dif <- fit; dif$dif <- list(beta = 0)
  expect_error(measurement_estimates(dif), "predictors_items")
  st <- fit; st$n_steps <- 2L; st$step1 <- fit
  expect_equal(measurement_estimates(st, "hessian")$se,
               measurement_estimates(fit, "hessian")$se)
})

test_that("categorical items coded from 0 are refused with the coding rule", {
  X <- .lta_ordinal_sim(n = 60, Tn = 2) - 1L
  expect_error(suppressWarnings(fit_lta(X, n_statuses = 2, times = 2,
    measurement = "categorical", n_init = 1, n_cores = 1)),
    "start at 1")
})
