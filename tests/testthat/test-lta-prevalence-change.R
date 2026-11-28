# ==============================================================================
# prevalence_change(): the change in each status's share between occasions,
# with delta-method standard errors from the fit's own covariance.
#
#   (a) the change is the difference of status_prevalences()'s rows;
#   (b) with two statuses and two occasions the change in status 1's share is
#       d1 (t11 - 1) + (1 - d1) t21, whose gradient on the packed logits can
#       be written by hand, so the standard error is checked exactly;
#   (c) the Wald test's size: K - 1 df per comparison, the 1-df statistic is
#       the row's z squared, and to = "all" stacks every later occasion;
#   (d) the refusals, and the covariate and two-step fits it also serves.
# ==============================================================================

.pc_cache <- new.env(parent = emptyenv())

.pc_data <- function(Tn = 2L, n = 500L, seed = 11L) {
  set.seed(seed)
  s <- matrix(0L, n, Tn)
  s[, 1] <- sample(1:2, n, TRUE, c(0.6, 0.4))
  for (t in 2:Tn) {
    stay <- ifelse(s[, t - 1] == 1, 0.75, 0.9)
    s[, t] <- ifelse(stats::runif(n) < stay, s[, t - 1], 3L - s[, t - 1])
  }
  do.call(cbind, lapply(seq_len(Tn), function(t)
    sapply(1:4, function(j) stats::rbinom(n, 1, ifelse(s[, t] == 1, 0.85, 0.15)))))
}

.pc_fit <- function(Tn = 2L, ...) {
  key <- paste(Tn, ...length())
  if (is.null(.pc_cache[[key]]))
    .pc_cache[[key]] <- suppressMessages(fit_lta(.pc_data(Tn), n_statuses = 2,
      measurement = "binary", times = Tn, n_init = 3, random_state = 1, n_cores = 1, ...))
  .pc_cache[[key]]
}

test_that("the change is the difference of the reported shares", {
  fit <- .pc_fit(3L)
  pc <- prevalence_change(fit, from = 1, to = 3)
  P <- status_prevalences(fit)
  expect_equal(pc$change, as.vector(P[3, ] - P[1, ]), tolerance = 1e-10)
  expect_equal(pc$share_from, as.vector(P[1, ]))
  expect_equal(sum(pc$change), 0, tolerance = 1e-10)
  expect_equal(pc$se[1], pc$se[2], tolerance = 1e-6)
})

test_that("the standard error is the hand-derived delta method (K = 2, T = 2)", {
  fit <- .pc_fit(2L)
  pc <- prevalence_change(fit)
  d1 <- fit$delta_c[[1]][1]
  t11 <- fit$tau_c[[1]][[1]][1, 1]
  t21 <- fit$tau_c[[1]][[1]][2, 1]
  # Packed order: the delta logit, then tau row 1's and row 2's logits, each
  # anchored on the last status.
  layout <- mixtureEM:::.lta_par_layout(fit)
  kinds <- vapply(layout, function(b) b$kind, "")
  expect_identical(kinds[1:3], c("delta", "tau", "tau"))
  g <- c(d1 * (1 - d1) * (t11 - 1 - t21),
         d1 * t11 * (1 - t11),
         (1 - d1) * t21 * (1 - t21))
  V <- fit$se$vcov[1:3, 1:3]
  expect_equal(pc$change[1], d1 * (t11 - 1) + (1 - d1) * t21, tolerance = 1e-10)
  expect_equal(pc$se[1], sqrt(sum(g * (V %*% g))), tolerance = 1e-6)
  test <- attr(pc, "test")
  expect_identical(test$df, 1L)
  expect_equal(test$statistic, pc$z[1]^2, tolerance = 1e-8)
})

test_that("to = 'all' tests every later occasion at once", {
  fit <- .pc_fit(3L)
  pc <- prevalence_change(fit, to = "all")
  expect_identical(nrow(pc), 4L)
  expect_identical(attr(pc, "test")$df, 2L)
  expect_identical(unique(pc$occasion), rownames(status_prevalences(fit))[2:3])
  one <- prevalence_change(fit, to = 2)
  expect_equal(pc$se[1:2], one$se, tolerance = 1e-10)
  expect_output(print(pc), "Status 1: .*change .* points")
  expect_output(print(pc), "Wald chi-square .* on 2 df")
})

test_that("prevalence_change() refuses what it cannot test", {
  fit <- .pc_fit(2L)
  expect_error(prevalence_change(fit, from = 2, to = 2), "same occasion")
  expect_error(prevalence_change(fit, to = 5), "one occasion")
  expect_error(prevalence_change(list()), "latent transition model")
  bare <- fit; bare$se <- NULL
  expect_error(prevalence_change(bare), "no covariance matrix")
  free <- suppressMessages(fit_lta(.pc_data(2L), measurement = "binary", n_statuses = 2, times = 2,
    measurement_invariance = "none", n_init = 3, random_state = 1, n_cores = 1))
  expect_error(prevalence_change(free), "free across occasions")
})

test_that("covariate and two-step fits are served through their own covariance", {
  Y <- .pc_data(2L)
  set.seed(5); x <- data.frame(x = stats::rnorm(nrow(Y)))
  cov1 <- suppressMessages(fit_lta(Y, measurement = "binary", n_statuses = 2, times = 2,
    predictors_initial = x, predictors_transition = x, n_init = 3,
    random_state = 1, n_cores = 1))
  pc1 <- prevalence_change(cov1)
  P <- status_prevalences(cov1)
  expect_equal(pc1$change, as.vector(P[2, ] - P[1, ]), tolerance = 1e-8)
  expect_true(all(is.finite(pc1$se) & pc1$se > 0))
  two <- suppressMessages(fit_lta(Y, measurement = "binary", n_statuses = 2, times = 2,
    predictors_initial = x, predictors_transition = x, n_steps = 2,
    n_init = 3, random_state = 1, n_cores = 1))
  pc2 <- prevalence_change(two)
  expect_true(all(is.finite(pc2$se) & pc2$se > 0))
})
