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

  test_that("fiml integrates a missing predictor through its group's table", {
    dm <- s$d
    set.seed(12)
    dm$C1[runif(nrow(dm)) < ifelse(dm$Z == 1, .30, .10)] <- NA
    f <- suppressMessages(add_covariates(fB, ~ Z + C1, data = dm,
                                         correction = "ML", assignment = "modal",
                                         missing_predictors = "fiml",
                                         se = "hessian"))
    expect_equal(f$step3_counts$fiml, sum(is.na(dm$C1)))
    # Independent of R/fiml_predictors.R: one table per treatment group from
    # step 1's posteriors, Gauss-Hermite over C1 | Z.
    w  <- max.col(resp, ties.method = "first")
    Tg <- lapply(0:1, function(z) { k <- dm$Z == z
      sweep(t(resp[k, ]) %*% diag(3)[w[k], ], 1, colSums(resp[k, ]), "/") })
    cw <- t(sapply(seq_along(w), function(i) Tg[[dm$Z[i] + 1]][, w[i]]))
    nq <- 40; J <- matrix(0, nq, nq); b <- sqrt(seq_len(nq - 1) / 2)
    J[cbind(1:(nq - 1), 2:nq)] <- b; J[cbind(2:nq, 1:(nq - 1))] <- b
    e  <- eigen(J, symmetric = TRUE)
    gx <- e$values * sqrt(2); gw <- e$vectors[1, ]^2
    x <- dm$C1; h <- dm$Z; m <- is.na(x)
    nll <- function(t) tryCatch(nll0(t), error = function(e) Inf)
    nll0 <- function(t) {
      S  <- matrix(c(exp(t[9]), t[10], 0, exp(t[11])), 2); S <- S %*% t(S)
      pk <- function(xv, hv) { e1 <- exp(t[1] + t[2] * hv + t[3] * xv)
        e2 <- exp(t[4] + t[5] * hv + t[6] * xv); cbind(e1, e2, 1) / (1 + e1 + e2) }
      R  <- chol(S); E <- cbind(h, x) - matrix(t[7:8], length(x), 2, byrow = TRUE)
      lf <- ifelse(m, stats::dnorm(h, t[7], sqrt(S[1, 1]), log = TRUE),
                   -0.5 * rowSums(t(backsolve(R, t(E), transpose = TRUE))^2) -
                     sum(log(diag(R))) - log(2 * pi))
      cm <- t[8] + S[2, 1] / S[1, 1] * (h - t[7])
      cs <- sqrt(S[2, 2] - S[2, 1]^2 / S[1, 1])
      a  <- rowSums(pk(ifelse(m, 0, x), h) * cw)
      a[m] <- Reduce(`+`, lapply(seq_len(nq), function(q)
        gw[q] * rowSums(pk(cm[m] + cs * gx[q], h[m]) * cw[m, ])))
      -sum(lf + log(a))
    }
    B  <- f$sm$parameters$beta
    B  <- sweep(B, 2, B[3, ])
    pm <- f$sm$parameters$predictor_model
    L0 <- t(chol(pm$covariance))
    t0 <- c(B[1, ], B[2, ], pm$mean, log(L0[1, 1]), L0[2, 1], log(L0[2, 2]))
    expect_equal(unname(-nll(t0)), sum(f$lower_bound), tolerance = 1e-8)
    o <- stats::optim(t0 + 0.02, nll, method = "BFGS",
                      control = list(reltol = 1e-14, maxit = 1000))
    expect_gte(o$value, nll(t0) - 1e-6)
    expect_equal(unname(o$par[1:6]), unname(t0[1:6]), tolerance = 1e-3)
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

# On a multiple-group fit whose classes differ in size by group, step 3 keeps
# the group beside the treatment, with a table per group. Unless the treatment
# is the group, the class regression carries the treatment, the group and
# their product, and the effect is averaged over the groups' mix.
local({
  s <- .causal_class_data(n = 900, seed = 8)
  set.seed(3)
  grp <- sample(1:2, nrow(s$Y), TRUE)
  s$Y[grp == 2, 5:6] <- rbinom(sum(grp == 2) * 2, 1, .7)   # items differ by group
  s$d$grp <- grp
  p0 <- list(latent = 0, categorical = 0, poisson = 0, variances = 0)
  fg <- suppressMessages(fit_mixture(s$Y, n_classes = 3, measurement = "binary",
                                     group = grp, n_init = 5, random_state = 1,
                                     n_cores = 1, bayes_constants = p0))
  r <- suppressMessages(add_covariates(fg, ~ Z, data = s$d,
                                       confounders = ~ C1 + C2, se = "robust"))
  beta <- r$sm$parameters$beta
  shares <- as.vector(table(grp)) / length(grp)

  test_that("the group joins the treatment in step 3 and in the propensities", {
    expect_equal(ncol(beta), 4L)
    expect_true(any(grepl(":group:", colnames(beta))))
    g <- stats::glm(Z ~ C1 + C2 + factor(grp), binomial, data = s$d)
    p <- ifelse(s$d$Z == 1, fitted(g), 1 - fitted(g))
    expect_equal(r$treatment_effect$weights, (1 / p) * nrow(s$d) / sum(1 / p),
                 tolerance = 1e-6)
    expect_equal(r$treatment_effect$groups$shares, shares)
    expect_true(any(grepl("Averaged over the groups",
                          utils::capture.output(print(r)))))
  })

  test_that("step 3 maximises the weighted objective with step 1's table per group", {
    resp <- exp(.step1_e(fg, fg$data)$log_resp)
    w  <- r$treatment_effect$weights
    M  <- cbind(1, s$d$Z, grp == 2, s$d$Z * (grp == 2))
    tabs <- function(ww) lapply(1:2, function(h) {
      i <- grp == h
      sweep(t(resp[i, ] * ww[i]) %*% resp[i, ], 1, colSums(resp[i, ] * ww[i]), "/")
    })
    obj <- function(b, Cn) {
      B <- rbind(matrix(b, 2, 4, byrow = TRUE), 0)
      Th <- exp(M %*% t(B)); Th <- Th / rowSums(Th)
      Z <- Th
      for (h in 1:2) Z[grp == h, ] <- Th[grp == h, ] %*% Cn[[h]]
      sum(w * resp * log(Z))
    }
    b0 <- as.vector(t(sweep(beta, 2, beta[3, ])[1:2, ]))
    gr <- function(Cn) vapply(seq_along(b0), function(j) {
      e <- replace(numeric(8), j, 1e-6)
      (obj(b0 + e, Cn) - obj(b0 - e, Cn)) / 2e-6
    }, numeric(1))
    expect_lt(max(abs(gr(tabs(rep(1, length(w)))))), 1e-3)
    expect_gt(max(abs(gr(tabs(w)))), 1e-2)
  })

  test_that("the effect is the class shares averaged over the groups, with delta SEs", {
    eff <- function(b) {
      B <- matrix(b, 3, 4, byrow = TRUE)
      P <- function(z) Reduce(`+`, lapply(1:2, function(h) {
        x <- c(1, z, h == 2, z * (h == 2))
        e <- exp(drop(B %*% x)); shares[h] * e / sum(e)
      }))
      P(1) - P(0)
    }
    b <- as.vector(t(beta))
    a <- r$treatment_effect$ate
    expect_equal(a$estimate, eff(b), tolerance = 1e-10)
    J <- vapply(seq_along(b), function(j) {
      e <- replace(numeric(12), j, 1e-6); (eff(b + e) - eff(b - e)) / 2e-6
    }, numeric(3))
    expect_equal(a$se, sqrt(diag(J %*% r$sm$parameters$V_robust %*% t(J))),
                 tolerance = 1e-5)
  })

  test_that("a treatment that is the group needs no more columns, and empty cells stop", {
    rg <- suppressMessages(add_covariates(fg, ~ grp, data = s$d,
                                          confounders = ~ C1, se = "robust"))
    expect_equal(ncol(rg$sm$parameters$beta), 2L)
    expect_true(rg$treatment_effect$groups$treatment_is_group)
    g <- stats::glm(I(grp == 2) ~ C1, binomial, data = s$d)
    p <- ifelse(grp == 2, fitted(g), 1 - fitted(g))
    expect_equal(rg$treatment_effect$weights, (1 / p) * nrow(s$d) / sum(1 / p),
                 tolerance = 1e-6)
    d <- s$d; d$Z[grp == 2] <- 0
    expect_error(suppressMessages(add_covariates(fg, ~ Z, data = d,
                                                 confounders = ~ C1)),
                 "every group")
  })
})
