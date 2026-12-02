# add_covariates(confounders =): the average effect of an observed treatment
# on latent class membership (Clouth, Pauws, Mols & Vermunt, 2022). Checked
# against its definition: inverse propensity weights from a logit of the
# treatment on the confounders, multiplying step 3's pseudo-likelihood
# contributions while the classification table stays step 1's alone.

.causal_class_data <- function(n = 600, seed = 21) {
  set.seed(seed)
  C1 <- sample(c(-.5, .5), n, TRUE); C2 <- sample(-2:2, n, TRUE)
  Z  <- rbinom(n, 1, plogis(C1 + C2))
  eta <- cbind(0, .5 + C1 + C2 + Z, .5 + C1 + C2 + 2 * Z)
  P <- exp(eta) / rowSums(exp(eta))
  X <- apply(P, 1, function(p) sample.int(3, 1, prob = p))
  prof <- rbind(rep(.85, 6), c(.85, .85, .85, .15, .15, .15), rep(.15, 6))
  Y <- t(vapply(X, function(x) rbinom(6, 1, prof[x, ]), numeric(6)))
  colnames(Y) <- paste0("Y", 1:6)
  list(Y = Y, d = data.frame(Z = Z, C1 = C1, C2 = C2))
}

local({
  s <- .causal_class_data()
  p0 <- list(latent = 0, categorical = 0, poisson = 0, variances = 0)
  fit <- suppressMessages(fit_mixture(s$Y, n_classes = 3, measurement = "binary",
                                      n_init = 5, random_state = 1,
                                      bayes_constants = p0))
  resp <- exp(fit$log_resp)

  test_that("the weights are inverse propensities of the treatment received", {
    r <- suppressMessages(add_covariates(fit, ~ Z, data = s$d,
                                         confounders = ~ C1 + C2))
    g <- stats::glm(Z ~ C1 + C2, binomial, data = s$d)
    p <- ifelse(s$d$Z == 1, fitted(g), 1 - fitted(g))
    w <- (1 / p) * nrow(s$d) / sum(1 / p)
    expect_equal(r$treatment_effect$weights, w, tolerance = 1e-6)
    expect_equal(mean(r$treatment_effect$weights), 1)
  })

  test_that("the weights enter step 3, never the classification table", {
    r <- suppressMessages(add_covariates(fit, ~ Z, data = s$d,
                                         confounders = ~ C1 + C2, se = "robust"))
    w <- r$treatment_effect$weights
    # Step 3's pseudo-log-likelihood (Clouth et al., 2022, eq. 8), proportional
    # assignment, the table from step 1's posteriors alone.
    Cn <- sweep(t(resp) %*% resp, 1, colSums(resp), "/")
    M  <- cbind(1, s$d$Z)
    obj <- function(b, Cn) {
      B <- rbind(matrix(b, 2, 2, byrow = TRUE), 0)
      Th <- exp(M %*% t(B)); Th <- Th / rowSums(Th)
      sum(w * resp * log(Th %*% Cn))
    }
    beta <- r$sm$parameters$beta
    b0 <- as.vector(t(sweep(beta, 2, beta[3, ])[1:2, ]))
    gr <- function(Cn) vapply(seq_along(b0), function(j) {
      h <- 1e-6; e <- replace(numeric(4), j, h)
      (obj(b0 + e, Cn) - obj(b0 - e, Cn)) / (2 * h)
    }, numeric(1))
    expect_lt(max(abs(gr(Cn))), 1e-4)
    # Built from the weighted posteriors instead, the table gives a different
    # maximum: the order matters.
    Cw <- sweep(t(resp * w) %*% resp, 1, colSums(resp * w), "/")
    expect_gt(max(abs(gr(Cw))), 1e-2)
  })

  test_that("with confounders unrelated to the treatment it is the plain step 3", {
    d <- s$d
    d$Z <- rep(0:1, each = nrow(d) / 2)
    d$C1 <- rep(d$C1[seq_len(nrow(d) / 2)], 2)
    r <- suppressMessages(add_covariates(fit, ~ Z, data = d, confounders = ~ C1))
    expect_equal(r$treatment_effect$weights, rep(1, nrow(d)), tolerance = 1e-8)
    g <- suppressMessages(add_covariates(fit, data.frame(Z = factor(d$Z)),
                                         correction = "ML"))
    expect_equal(r$sm$parameters$beta, g$sm$parameters$beta, tolerance = 1e-8)
  })

  test_that("the effect is the difference of the implied class shares", {
    r <- suppressMessages(add_covariates(fit, ~ Z, data = s$d,
                                         confounders = ~ C1 + C2))
    te <- r$treatment_effect
    B <- r$sm$parameters$beta
    P <- exp(cbind(1, 0:1) %*% t(B)); P <- P / rowSums(P)
    expect_equal(unname(te$proportions), P, tolerance = 1e-12)
    expect_equal(te$ate$estimate, P[2, ] - P[1, ], tolerance = 1e-12)
    expect_true(all(te$ate$se > 0))
    expect_named(te$balance, c("confounder", "contrast", "before", "after"))
    expect_lt(max(abs(te$balance$after)), max(abs(te$balance$before)))
    out <- capture.output(print(r))
    expect_true(any(grepl("Effect of Z on class membership", out)))
    expect_true(all(nchar(out) <= 300))
  })

  test_that("a treatment of three groups gets a multinomial propensity", {
    d <- s$d; d$Z <- ifelse(d$Z == 1 & d$C2 > 0, 2L, d$Z)
    r <- suppressMessages(add_covariates(fit, ~ Z, data = d,
                                         confounders = ~ C1 + C2))
    expect_equal(r$treatment_effect$levels, c("0", "1", "2"))
    expect_equal(nrow(r$treatment_effect$ate), 6L)
    expect_equal(dim(r$treatment_effect$propensities), c(nrow(d), 3L))
    expect_equal(rowSums(r$treatment_effect$propensities), rep(1, nrow(d)))
  })

  test_that("confounders refuses what it cannot estimate", {
    expect_error(add_covariates(fit, ~ Z + C1, data = s$d, confounders = ~ C2),
                 "one variable")
    expect_error(add_covariates(fit, ~ Z, data = s$d, confounders = ~ C1,
                                correction = "BCH"), "ML")
    expect_error(add_covariates(fit, ~ Z, data = s$d, confounders = ~ C1,
                                n_steps = 2), "three-step")
    d <- s$d; d$Z[2] <- NA
    expect_error(add_covariates(fit, ~ Z, data = d, confounders = ~ C1),
                 "miss")
    d <- s$d; d$C1[2] <- NA
    expect_error(add_covariates(fit, ~ Z, data = d, confounders = ~ C1),
                 "confounder")
    d <- s$d; d$Z <- 1
    expect_error(add_covariates(fit, ~ Z, data = d, confounders = ~ C1),
                 "2 to 10")
  })
})
