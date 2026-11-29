# add_outcome() on a mixture latent transition model: the outcome on the type
# of change (the chain class) or on the type of change with the last status,
# with the classes held at the fitted model. The fitted transition model is
# handed to the step-3 machinery as a frozen measurement model; these tests
# check that it reproduces the model's own class (and class x last-status)
# posteriors, its own case log-likelihood at its own parameters, a hand-built
# BCH estimate, and the refusals.

.stepwise_lta_sim <- function(n = 250, seed = 11) {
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
  list(X = X, y = rnorm(n, c(0, 1)[cl], c(1, 1.2)[cl]), J = J, Tn = Tn)
}

.stepwise_lta_fit <- function(sim, ...)
  suppressWarnings(fit_lta(sim$X, n_statuses = 2, times = sim$Tn,
                           measurement = "binary", n_classes = 2, n_init = 4, n_cores = 1,
                           random_state = 1, ...))

# The default fixture and its fit, built once for the whole file.
.stepwise_cache <- new.env()
.stepwise_fixture <- function() {
  if (is.null(.stepwise_cache$fit)) {
    .stepwise_cache$sim <- .stepwise_lta_sim()
    .stepwise_cache$fit <- .stepwise_lta_fit(.stepwise_cache$sim)
  }
  list(sim = .stepwise_cache$sim, fit = .stepwise_cache$fit)
}

# P(class c, S_T = k | items) by summing every status path, from the tables.
.stepwise_pair_brute <- function(fit, sim, rows) {
  K <- 2; Tn <- sim$Tn; J <- sim$J
  paths <- as.matrix(expand.grid(rep(list(seq_len(K)), Tn)))
  t(vapply(rows, function(i) {
    out <- numeric(2 * K)
    for (c in 1:2) for (p in seq_len(nrow(paths))) {
      s  <- paths[p, ]
      pr <- fit$class_weights[c] * fit$delta[c, s[1]]
      for (t in 2:Tn) pr <- pr * fit$tau[[c]][[t - 1]][s[t - 1], s[t]]
      for (t in seq_len(Tn)) {
        r <- fit$mm$models[[t]]$parameters$pis[s[t], ]
        x <- sim$X[i, (t - 1) * J + seq_len(J)]
        pr <- pr * prod(r^x * (1 - r)^(1 - x))
      }
      j <- (c - 1) * K + s[Tn]
      out[j] <- out[j] + pr
    }
    out / sum(out)
  }, numeric(4)))
}

test_that("the frozen transition model reproduces its own posteriors and likelihood", {
  fx  <- .stepwise_fixture(); sim <- fx$sim; fit <- fx$fit

  px <- mixtureEM:::.lta_stepwise_proxy(fit, "chain")
  expect_lt(max(abs(exp(px$log_resp) - fit$class_posterior)), 1e-10)
  # Step 1's case log-likelihood at its own packed vector is the model's.
  ll <- mixtureEM:::.step1_ll_case(px, px$data, mixtureEM:::.step1_pack(px))
  expect_lt(max(abs(ll - fit$ll_case)), 1e-8)

  pb <- mixtureEM:::.lta_stepwise_proxy(fit, "both")
  P  <- exp(pb$log_resp)
  # Each class's pairs add up to its class posterior, and every pair matches
  # the sum over status paths.
  expect_lt(max(abs(P[, 1:2] %*% c(1, 1) - fit$class_posterior[, 1])), 1e-10)
  expect_lt(max(abs(P[1:6, ] - .stepwise_pair_brute(fit, sim, 1:6))), 1e-10)
  ll2 <- mixtureEM:::.step1_ll_case(pb, pb$data, mixtureEM:::.step1_pack(pb))
  expect_lt(max(abs(ll2 - fit$ll_case)), 1e-8)
})

test_that("BCH on the chain classes is the BCH-weighted mean", {
  fx  <- .stepwise_fixture(); sim <- fx$sim; fit <- fx$fit
  out <- suppressMessages(add_outcome(fit, sim$y, correction = "BCH",
                                      se = "robust"))
  R <- fit$class_posterior
  W <- mixtureEM:::.bch_weights(R, R, rep(1, nrow(R)))
  expect_equal(as.vector(out$sm$parameters$means),
               as.vector(colSums(W * sim$y) / colSums(W)), tolerance = 1e-10)
  expect_s3_class(out, "lta_outcome")
  txt <- capture.output(print(out))
  expect_true(any(grepl("type of change", txt)))
  # The corrected standard errors add step 1's uncertainty: never narrower.
  cor <- suppressMessages(add_outcome(fit, sim$y, correction = "BCH"))
  expect_true(all(cor$sm$parameters$ses >= out$sm$parameters$ses - 1e-12))
})

test_that("the two-step and the ML correction run on the chain classes", {
  fx  <- .stepwise_fixture(); sim <- fx$sim; fit <- fx$fit
  ml <- suppressWarnings(suppressMessages(
    add_outcome(fit, sim$y, correction = "ML", se = "robust")))
  ts <- suppressMessages(add_outcome(fit, sim$y, steps = 2))
  expect_equal(ml$n_steps, 3L)
  expect_equal(ts$n_steps, 2L)
  for (f in list(ml, ts)) {
    m <- f$sm$parameters$means[, 1]
    expect_true(all(is.finite(m)) && all(is.finite(f$sm$parameters$ses)))
    expect_true(abs(diff(m)) > 0.3)
  }
  oc <- outcome_contrasts(ts)
  expect_true(is.finite(oc$se[1]) && oc$se[1] > 0)
})

test_that("fit_lta(n_steps = 2 or 3) with distal_on hands off to add_outcome()", {
  fx  <- .stepwise_fixture(); sim <- fx$sim; fit <- fx$fit
  by_hand <- suppressMessages(add_outcome(fit, sim$y))
  routed  <- suppressWarnings(suppressMessages(
    fit_lta(sim$X, measurement = "binary", n_statuses = 2, times = sim$Tn, n_classes = 2,
            n_init = 4, n_cores = 1, random_state = 1, distal = sim$y,
            distal_on = "chain", n_steps = 3)))
  expect_s3_class(routed, "lta_outcome")
  expect_equal(routed$sm$parameters$means, by_hand$sm$parameters$means,
               tolerance = 1e-10)
  two <- suppressWarnings(suppressMessages(
    fit_lta(sim$X, measurement = "binary", n_statuses = 2, times = sim$Tn, n_classes = 2,
            n_init = 4, n_cores = 1, random_state = 1, distal = sim$y,
            distal_on = "chain", n_steps = 2)))
  expect_equal(two$n_steps, 2L)
})

test_that("the stepwise route refuses what it does not describe", {
  sim <- .stepwise_lta_sim(n = 150)
  one <- suppressWarnings(fit_lta(sim$X, measurement = "binary", n_statuses = 2, times = sim$Tn,
                                  n_init = 2, n_cores = 1, random_state = 1))
  # One chain: the type of change needs a mixture; the last status does not.
  expect_error(add_outcome(one, sim$y, distal_on = "chain"), "type of change")
  last1 <- suppressWarnings(suppressMessages(add_outcome(one, sim$y)))
  expect_identical(last1$distal_on, "last")
  # A mixture: "last" is the status at the last wave, summed over the classes.
  fit <- .stepwise_lta_fit(sim)
  last2 <- suppressWarnings(suppressMessages(
    add_outcome(fit, sim$y, distal_on = "last")))
  expect_identical(nrow(last2$sm$parameters$means), 2L)
  lca <- suppressWarnings(fit_mixture(sim$X[, 1:4], n_classes = 2,
                                      measurement = "binary", n_init = 2,
                                      random_state = 1))
  expect_error(add_outcome(lca, sim$y, distal_on = "chain"),
               "latent transition model only")
  one_step <- suppressWarnings(fit_lta(sim$X, measurement = "binary", n_statuses = 2, times = sim$Tn,
                                       n_classes = 2, distal = sim$y,
                                       distal_on = "chain", n_init = 2,
                                       n_cores = 1, random_state = 1))
  expect_error(add_outcome(one_step, sim$y), "already carries a distal")
})

test_that("add_covariates() predicts the type of change", {
  fx <- .stepwise_fixture()
  fit <- fx$fit
  set.seed(5)
  x <- rnorm(nrow(fx$sim$X), ifelse(max.col(fit$class_posterior) == 1, 0, 1))
  three <- suppressMessages(add_covariates(fit, cbind(x = x)))
  expect_output(print(three), "Predictors of the type of change")
  expect_equal(rownames(coef(three))[1], "Class 1 (Ref)")
  expect_true(all(is.finite(vcov(three))))
  two <- suppressMessages(add_covariates(fit, cbind(x = x), n_steps = 2))
  expect_match(two$sm$parameters$V_method, "Two-step pseudo-ML")
  chain <- suppressWarnings(fit_lta(fx$sim$X, n_statuses = 2, times = fx$sim$Tn,
                                    measurement = "binary", n_init = 2,
                                    n_cores = 1, random_state = 1, se = FALSE))
  expect_error(add_covariates(chain, cbind(x = x)), "needs a mixture")
})
