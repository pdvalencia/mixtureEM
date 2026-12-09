# add_outcome(confounders =, causal =): the average effect of latent class
# membership on a distal outcome. The estimates are checked against their
# definitions built by hand from the step-1 posteriors, the BCH weights and
# the propensity model, which pins down where the propensity weights enter:
# on the BCH weights, after the classification error is inverted.

.causal_data <- function(n = 600, seed = 11) {
  set.seed(seed)
  C1 <- rnorm(n)
  eta <- cbind(0, 0.3 + C1, -0.2 - C1)
  P <- exp(eta) / rowSums(exp(eta))
  X <- apply(P, 1, function(p) sample.int(3, 1, prob = p))
  prof <- rbind(rep(.85, 5), c(.85, .85, .85, .15, .15), rep(.15, 5))
  Y <- t(vapply(X, function(x) rbinom(5, 1, prof[x, ]), numeric(5)))
  colnames(Y) <- paste0("Y", 1:5)
  z <- C1 + (X == 2) + 2 * (X == 3) + rnorm(n)
  zb <- rbinom(n, 1, plogis(C1 + (X == 2)))
  list(Y = Y, d = data.frame(z = z, zb = zb, C1 = C1))
}

local({
  s <- .causal_data()
  fit <- suppressMessages(fit_mixture(s$Y, n_classes = 3, measurement = "binary",
                                      n_init = 5, random_state = 1))
  resp <- exp(fit$log_resp)

  test_that("bray weights the modal BCH rows after the correction", {
    r <- add_outcome(fit, ~ z, data = s$d, confounders = ~ C1, causal = "bray")
    expect_s3_class(r, "causal_outcome")
    B <- .bch_weights(resp, get_modal_resp(resp), rep(1, nrow(resp)))
    w <- 1 / rowSums(r$propensities * resp)
    mu <- colSums(B * w * s$d$z) / colSums(B * w)
    expect_equal(unname(r$means), mu, tolerance = 1e-12)
    expect_equal(unname(coef(r)), mu[-1] - mu[1], tolerance = 1e-12)
    expect_equal(dim(vcov(r)), c(2L, 2L))
    expect_equal(sqrt(diag(vcov(r))), r$ate$se, ignore_attr = TRUE)
    # The propensities are the ML step 3 of class on the confounders.
    g <- suppressMessages(add_covariates(fit, s$d["C1"], correction = "ML",
                                         assignment = "proportional"))
    expect_equal(r$propensities, exp(log_likelihood(g$sm, g$Y)),
                 tolerance = 1e-8, ignore_attr = TRUE)
  })

  test_that("class_ipw weights each case's class cell by 1 / P", {
    r <- add_outcome(fit, ~ z, data = s$d, confounders = ~ C1,
                     causal = "class_ipw")
    B <- .bch_weights(resp, resp, rep(1, nrow(resp)))
    W <- B / r$propensities
    expect_equal(unname(r$means), colSums(W * s$d$z) / colSums(W),
                 tolerance = 1e-12)
  })

  test_that("ps_covariate is the class contrast of the stacked regression", {
    r <- add_outcome(fit, ~ z, data = s$d, confounders = ~ C1,
                     causal = "ps_covariate")
    B <- .bch_weights(resp, resp, rep(1, nrow(resp)))
    P <- r$propensities[, 1:2]
    Xc <- cbind(P, P^2, P[, 1] * P[, 2])
    n <- nrow(P)
    R <- cbind(kronecker(diag(3), matrix(1, n, 1)), Xc[rep(seq_len(n), 3), ])
    w <- as.vector(B)
    b <- solve(crossprod(R, R * w), crossprod(R, w * rep(s$d$z, 3)))
    expect_equal(unname(coef(r)), c(b[2] - b[1], b[3] - b[1]),
                 tolerance = 1e-10)
    # A binary outcome: the effect on the probability, averaged over cases.
    rb <- add_outcome(fit, ~ zb, data = s$d, confounders = ~ C1,
                      causal = "ps_covariate")
    expect_true(rb$binary)
    expect_true(all(rb$means > 0 & rb$means < 1))
  })

  test_that("a binary outcome whose corrected class share leaves 0-1 is refused", {
    # Negative BCH weight on a case with outcome 0 lifts class 2's share of
    # 1s above one; the logit has no maximum there.
    y <- c(1, 1, 1, 0, 0, 0)
    W <- cbind(c(1, 1, 1, 1, 1, 1), c(1, 1, 1, -0.5, 0, 0))
    P <- cbind(rep(.5, 6), rep(.5, 6))
    expect_error(.causal_ps_covariate(W, y, P, TRUE), "outside 0-1")
  })

  test_that("a missing outcome keeps the case in the classification table", {
    d2 <- s$d; d2$z[1:30] <- NA
    r <- add_outcome(fit, ~ z, data = d2, confounders = ~ C1, causal = "bray")
    B <- .bch_weights(resp, get_modal_resp(resp), rep(1, nrow(resp)))
    w <- 1 / rowSums(r$propensities * resp)
    ok <- !is.na(d2$z)
    mu <- colSums((B * w * d2$z)[ok, ]) / colSums((B * w)[ok, ])
    expect_equal(unname(r$means), mu, tolerance = 1e-12)
    expect_equal(r$n_used, sum(ok))
  })

  test_that("the diagnostics and the printout come with the estimate", {
    r <- add_outcome(fit, ~ z, data = s$d, confounders = ~ C1, causal = "bray")
    expect_named(r$balance, c("confounder", "contrast", "before", "after"))
    expect_equal(nrow(r$overlap), 3L)
    out <- capture.output(print(r))
    expect_true(any(grepl("Average effect of class membership", out)))
    expect_true(any(grepl("Diagnostics", out)))
    expect_true(all(nchar(out) <= 300))
  })

  test_that("confounders alone use the propensity score as covariate", {
    r0 <- add_outcome(fit, ~ z, data = s$d, confounders = ~ C1)
    r1 <- add_outcome(fit, ~ z, data = s$d, confounders = ~ C1,
                      causal = "ps_covariate")
    expect_identical(r0$method, "ps_covariate")
    expect_equal(coef(r0), coef(r1))
    out <- capture.output(print(r0))
    expect_true(any(grepl("same for people with different confounders", out)))
    expect_true(all(nchar(out) <= 300))
  })

  test_that("causal refuses what it cannot estimate", {
    expect_error(add_outcome(fit, ~ z, data = s$d, causal = "bray"),
                 "name them in `confounders`")
    expect_error(add_outcome(fit, ~ z, data = s$d, confounders = ~ C1,
                             causal = "ipw"), "must be one of")
    expect_error(add_outcome(fit, ~ z, data = s$d, confounders = ~ C1,
                             causal = "bray", covariates = ~ C1),
                 "not available together")
    expect_error(add_outcome(fit, ~ z, data = s$d, confounders = ~ C1,
                             causal = "bray", assignment = "proportional"),
                 "modal assignment")
    d2 <- s$d; d2$C1[3] <- NA
    expect_error(add_outcome(fit, ~ z, data = d2, confounders = ~ C1,
                             causal = "bray"), "miss")
    d3 <- s$d; d3$k <- factor(sample(letters[1:3], nrow(d3), TRUE))
    expect_error(add_outcome(fit, ~ k, data = d3, confounders = ~ C1,
                             causal = "bray"), "3 categories")
    g <- rep(c("a", "b"), length.out = nrow(s$Y))
    gfit <- suppressMessages(fit_mixture(s$Y, n_classes = 2,
                                         measurement = "binary", group = g,
                                         group_effects = "prevalence",
                                         n_init = 2, random_state = 1))
    expect_error(add_outcome(gfit, ~ z, data = s$d, confounders = ~ C1),
                 "multiple-group")
  })
})
