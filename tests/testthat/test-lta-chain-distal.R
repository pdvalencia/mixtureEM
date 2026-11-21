# A distal outcome on the latent class above a mixture latent Markov chain
# (fit_lta(n_classes > 1, distal = , distal_on = "chain" / "both")): the type
# of change predicting a later outcome, fitted in one step. The reported
# log-likelihood is checked against a brute-force sum over every class and
# status path; the class x last-status form against its own likelihood after
# the statuses are relabelled by prevalence; the count, the table, the
# contrast and the refusals are checked directly.

.chain_distal_sim <- function(n = 300, both = FALSE, seed = 5) {
  set.seed(seed)
  J <- 4; Tn <- 3
  rho <- rbind(rep(.85, J), rep(.15, J))
  cl <- sample.int(2, n, TRUE, c(.4, .6))
  tau <- list(rbind(c(.6, .4), c(.4, .6)), rbind(c(.95, .05), c(.1, .9)))
  z <- matrix(0L, n, Tn)
  for (i in seq_len(n)) {
    z[i, 1] <- sample.int(2, 1, prob = c(.5, .5))
    for (t in 2:Tn) z[i, t] <- sample.int(2, 1, prob = tau[[cl[i]]][z[i, t - 1], ])
  }
  X <- do.call(cbind, lapply(seq_len(Tn), function(t)
    matrix(rbinom(n * J, 1, rho[z[, t], ]), n)))
  y <- if (both) rnorm(n, c(0, .5, .8, 1.5)[(cl - 1) * 2 + z[, Tn]]) else
    rnorm(n, c(0, 1)[cl], c(1, 1.2)[cl])
  list(X = X, y = y, J = J, Tn = Tn)
}

.chain_distal_fit <- function(sim, on = "chain", ...)
  suppressWarnings(fit_lta(sim$X, n_statuses = 2, times = sim$Tn,
                           n_classes = 2, distal = sim$y, distal_on = on,
                           n_init = 4, n_cores = 1, random_state = 1, ...))

# log P(items, y) summed over class and status path, from the fitted tables.
.chain_distal_brute <- function(fit, sim) {
  K <- 2; Tn <- sim$Tn; J <- sim$J; C <- 2
  paths <- as.matrix(expand.grid(rep(list(seq_len(K)), Tn)))
  d <- fit$mm$distal
  ll <- 0
  for (i in seq_len(nrow(sim$X))) {
    tot <- 0
    for (c in seq_len(C)) for (p in seq_len(nrow(paths))) {
      s  <- paths[p, ]
      pr <- fit$class_weights[c] * fit$delta[c, s[1]]
      for (t in 2:Tn) pr <- pr * fit$tau[[c]][[t - 1]][s[t - 1], s[t]]
      for (t in seq_len(Tn)) {
        rho <- fit$mm$models[[t]]$parameters$pis[s[t], ]
        x <- sim$X[i, (t - 1) * J + seq_len(J)]
        pr <- pr * prod(rho^x * (1 - rho)^(1 - x))
      }
      r <- if (identical(d$on, "both")) (c - 1) * K + s[Tn] else c
      pr <- pr * stats::dnorm(sim$y[i], d$mean[r, 1], sqrt(d$var[r, 1]))
      tot <- tot + pr
    }
    ll <- ll + log(tot)
  }
  unname(ll)
}

test_that("an outcome on the chain class adds to the likelihood exactly", {
  sim <- .chain_distal_sim(n = 150)
  fit <- .chain_distal_fit(sim)
  expect_equal(fit$loglik, .chain_distal_brute(fit, sim), tolerance = 1e-8)

  # 1 class + 2 x 1 initial + 2 x 2 x 2 transition + 2 x 4 items + 2 x 2
  # outcome.
  expect_equal(fit$n_params, 1L + 2L + 8L + 8L + 4L)
  expect_equal(nrow(fit$distal), 4L)
  expect_true(all(c("class", "parameter", "estimate", "se") %in%
                    names(fit$distal)))
  expect_true(all(is.finite(fit$distal$se) & fit$distal$se > 0))
  cs <- outcome_contrasts(fit)
  expect_equal(nrow(cs), 1L)
  expect_equal(abs(cs$estimate), abs(diff(fit$mm$distal$mean[, 1])),
               tolerance = 1e-10)
})

test_that("an outcome on class and last status survives status relabelling", {
  sim <- .chain_distal_sim(n = 150, both = TRUE)
  fit <- .chain_distal_fit(sim, on = "both")
  expect_equal(fit$loglik, .chain_distal_brute(fit, sim), tolerance = 1e-8)
  # The fit's own case log-likelihood at its packed parameters, which is
  # what the standard errors difference.
  lay <- .lta_par_layout(fit)
  expect_equal(sum(.lta_ll_case(fit, fit$data, .lta_par_pack(fit, lay), lay)),
               fit$loglik, tolerance = 1e-8)
  expect_equal(nrow(fit$distal), 8L)
  expect_true(all(c("class", "status") %in% names(fit$distal)))
})

test_that("the outcome's prior follows bayes_constants", {
  sim <- .chain_distal_sim(n = 150)
  st  <- list(mm = list(distal = list(on = "chain")),
              bayes_constants = list(variances = 0, categorical = 0))
  expect_equal(unname(.lta_distal_prior(st)), c(0, 0))
  st$bayes_constants <- list(variances = 2, categorical = 3)
  expect_equal(unname(.lta_distal_prior(st)), c(2, 3))
  st$mm$distal$on <- "last"
  expect_equal(unname(.lta_distal_prior(st)), c(0, 0))
})

test_that("distal_on is refused where it does not apply", {
  sim <- .chain_distal_sim(n = 60)
  expect_error(fit_lta(sim$X, n_statuses = 2, times = 3, n_classes = 2,
                       distal_on = "chain"), "give the outcome")
  expect_error(fit_lta(sim$X, n_statuses = 2, times = 3, distal = sim$y,
                       distal_on = "chain"), "n_classes >= 2")
  expect_error(fit_lta(sim$X, n_statuses = 2, times = 3, n_classes = 2,
                       distal = sim$y, distal_on = "chain", n_steps = 3),
               "n_steps = 1")
  expect_error(fit_lta(sim$X, n_statuses = 2, times = 3, n_classes = 2,
                       distal = sim$y, distal_on = "chain",
                       random_intercept = "binary"), "random_intercept")
})
