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

# When the treatment also acts on some items (Clouth, Pauws & Vermunt, 2023):
# step 1 carries its direct effects and its effect on the class (Vermunt &
# Magidson, 2021), and step 3 corrects with one classification table per
# treatment group.
local({
  s <- .causal_class_data(n = 800, seed = 5)
  set.seed(9)
  flip <- s$d$Z == 1 & runif(nrow(s$Y)) < .35   # the treatment raises Y3, Y6
  s$Y[flip, c(3, 6)] <- 1
  p0 <- list(latent = 0, categorical = 0, poisson = 0, variances = 0)
  dif <- list(Y3 = ~ Z, Y6 = ~ Z)
  fB <- suppressMessages(fit_mixture(s$Y, n_classes = 3, measurement = "binary",
                                     predictors = ~ Z, predictors_items = dif,
                                     data = s$d, n_init = 5, random_state = 1,
                                     n_cores = 1, bayes_constants = p0))
  resp <- exp(fB$log_resp)          # step 1's posteriors, P(X | y, z)

  test_that("step 3 maximises the objective with a table per treatment group", {
    r <- suppressMessages(add_covariates(fB, ~ Z, data = s$d,
                                         confounders = ~ C1 + C2, se = "robust"))
    expect_identical(r$treatment_effect$tables, "per group")
    w <- r$treatment_effect$weights
    tab <- function(rows) sweep(t(resp[rows, ]) %*% resp[rows, ], 1,
                                colSums(resp[rows, ]), "/")
    T0 <- tab(s$d$Z == 0); T1 <- tab(s$d$Z == 1)
    M  <- cbind(1, s$d$Z)
    obj <- function(b, grouped) {
      B <- rbind(matrix(b, 2, 2, byrow = TRUE), 0)
      Th <- exp(M %*% t(B)); Th <- Th / rowSums(Th)
      Zk <- if (grouped) {
        out <- Th %*% T0; i <- s$d$Z == 1; out[i, ] <- Th[i, ] %*% T1; out
      } else Th %*% tab(rep(TRUE, nrow(resp)))
      sum(w * resp * log(Zk))
    }
    beta <- r$sm$parameters$beta
    b0 <- as.vector(t(sweep(beta, 2, beta[3, ])[1:2, ]))
    gr <- function(grouped) vapply(seq_along(b0), function(j) {
      h <- 1e-6; e <- replace(numeric(4), j, h)
      (obj(b0 + e, grouped) - obj(b0 - e, grouped)) / (2 * h)
    }, numeric(1))
    expect_lt(max(abs(gr(TRUE))), 1e-4)
    expect_gt(max(abs(gr(FALSE))), 1e-2)
    out <- capture.output(print(r))
    expect_true(any(grepl("a table per treatment group", out)))
  })

  test_that("one group's table is the pooled table", {
    A <- resp[, c(2, 1, 3)]
    one <- .cn_grouped(resp, A, rep(1, nrow(resp)), rep(1L, nrow(resp)))
    pooled <- sweep(t(resp) %*% A, 1, colSums(resp), "/")
    expect_equal(one$tabs[[1]], pooled, tolerance = 1e-14)
    P <- resp[, 3:1]
    expect_equal(.cn_mult(P, one), P %*% pooled, tolerance = 1e-14)
    expect_equal(.cn_tmult(P, one), P %*% t(pooled), tolerance = 1e-14)
  })

  test_that("the corrected standard errors carry step 1's class regression", {
    rr <- suppressMessages(add_covariates(fB, ~ Z, data = s$d,
                                          confounders = ~ C1 + C2, se = "robust"))
    rc <- suppressMessages(add_covariates(fB, ~ Z, data = s$d,
                                          confounders = ~ C1 + C2))
    expect_equal(rc$sm$parameters$beta, rr$sm$parameters$beta, tolerance = 1e-8)
    expect_true(all(is.finite(rc$treatment_effect$ate$se)))
    expect_true(all(rc$treatment_effect$ate$se >= rr$treatment_effect$ate$se - 1e-10))
    expect_match(rc$sm$parameters$V_method, "corrected")
  })

  test_that("a step 1 with direct effects but no effect on the class is refused", {
    fA <- suppressMessages(fit_mixture(s$Y, n_classes = 3, measurement = "binary",
                                       predictors_items = dif, data = s$d,
                                       n_init = 3, random_state = 1, n_cores = 1,
                                       bayes_constants = p0))
    expect_error(suppressMessages(add_covariates(fA, ~ Z, data = s$d,
                                                 confounders = ~ C1 + C2)),
                 "does not predict the classes")
    expect_warning(suppressMessages(add_covariates(fA, data.frame(Z = s$d$Z),
                                                   correction = "ML")),
                   "does not predict the classes")
  })

  test_that("the class-regression step 1 is for the ML three-step only", {
    expect_error(suppressMessages(add_covariates(fB, ~ Z, data = s$d,
                                                 correction = "BCH")),
                 "ML three-step")
    expect_error(suppressMessages(add_outcome(fB, s$d$C1)), "one step")
    fC <- suppressMessages(fit_mixture(s$Y, n_classes = 3, measurement = "binary",
                                       predictors = ~ C1, predictors_items = dif,
                                       data = s$d, n_init = 2, random_state = 1,
                                       n_cores = 1))
    expect_error(suppressMessages(add_covariates(fC, ~ Z, data = s$d)), "one step")
  })
})
