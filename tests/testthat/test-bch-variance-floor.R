# ==============================================================================
# A BCH-weighted class variance at or below zero.
#
# BCH weights are signed, so where classes overlap a class's weighted sum of
# squares for a continuous outcome can be negative. The weighted likelihood
# then has no maximum; the M-step holds the variance at its floor and flags
# it, and the step-3 fit stops with a message naming the remedies rather than
# reporting a variance at the floor or failing inside the standard errors.
# ==============================================================================

test_that("the M-step flags a class whose signed variance is not positive", {
  y <- c(0, 0.1, -0.1, 2, 2.1, 1.9)
  # Class 2's weights put negative mass on the cases far from its mean.
  W <- cbind(c(1, 1, 1, 0, 0, 0), c(-.6, -.6, -.6, 1, 1, .2))
  st <- mixtureEM:::distal_continuous_model(2)
  st$variances <- "class_specific"
  st <- mixtureEM:::m_step.distal_continuous(st, matrix(y), W)
  expect_identical(st$var_floored, c(FALSE, TRUE))
  expect_error(mixtureEM:::.bch_check_variances(st),
               "not positive in every class.*variances = \"equal\"")
  st$variances <- "equal"
  st <- mixtureEM:::m_step.distal_continuous(st, matrix(y), abs(W))
  expect_false(any(st$var_floored))
  expect_null(mixtureEM:::.bch_check_variances(st))
})

test_that("add_outcome() refuses a BCH fit with a negative class variance", {
  set.seed(8)
  n <- 200; K <- 3
  cl <- sample(1:K, n, TRUE, c(.6, .3, .1))
  P <- rbind(c(.6, .6, .6, .6, .6), c(.4, .4, .5, .5, .4), c(.5, .4, .6, .4, .5))
  X <- sapply(1:5, function(j) rbinom(n, 1, P[cl, j]))
  y <- rnorm(n, c(0, .3, .6)[cl], .3)
  fit <- suppressWarnings(suppressMessages(fit_mixture(X, n_classes = K,
           measurement = "binary", n_init = 3, random_state = 1, n_cores = 1)))
  # Only meaningful where the hand BCH variance is negative on this fit.
  A <- exp(fit$log_resp)
  Wb <- A %*% solve(crossprod(A, A) / colSums(A))
  m <- colSums(Wb * y) / colSums(Wb)
  v <- colSums(Wb * outer(y, m, "-")^2) / colSums(Wb)
  skip_if(all(v > 0), "this platform's fit gives no negative BCH variance")
  for (se in c("corrected", "robust"))
    expect_error(suppressMessages(add_outcome(fit, y, variances = "class_specific",
                                              se = se)),
                 "BCH-weighted variance of the outcome is not positive")
  eq <- suppressMessages(add_outcome(fit, y, variances = "equal"))
  expect_true(all(eq$sm$parameters$covariances > 1e-5))
})
