# ==============================================================================
# A distal outcome under the BCH three-step latent transition model
# (fit_lta(n_steps = 3, correction = "BCH", distal = )), on the last status or
# on the whole status path (distal_on = "path").
#
# The outcome's term in the BCH-weighted objective shares no parameter with
# the transitions, so (a) adding it leaves the transitions exactly where they
# were, (b) its estimates are the weighted moments of the outcome within each
# cell, the weights being the case's path weights summed over the paths that
# end in that cell, and (c) its sandwich variance is that of a weighted mean.
# Each of these is checked against a hand computation from the fit's own
# `threestep$bch_weights`.
# ==============================================================================

.bd_cache <- new.env(parent = emptyenv())

.bd_sim <- function() {
  if (!is.null(.bd_cache$d)) return(.bd_cache$d)
  set.seed(42)
  n <- 700; K <- 2; Tn <- 2; J <- 5
  S <- matrix(0L, n, Tn)
  S[, 1] <- sample.int(K, n, TRUE, c(.55, .45))
  S[, 2] <- ifelse(runif(n) < .8, S[, 1], 3L - S[, 1])
  rho <- rbind(rep(.85, J), rep(.15, J))
  X <- matrix(NA_integer_, n, J * Tn)
  for (t in 1:Tn) for (j in 1:J) X[, (t - 1) * J + j] <- rbinom(n, 1, rho[S[, t], j])
  y  <- rnorm(n, c(0, 1)[S[, 2]] + 0.5 * (S[, 1] == 2), c(1, 1.4)[S[, 2]])
  yb <- rbinom(n, 1, c(.3, .7)[S[, 2]])
  .bd_cache$d <- list(X = X, y = y, yb = yb)
  .bd_cache$d
}

.bd_fit <- function(...) {
  d <- .bd_sim()
  fit_lta(d$X, n_statuses = 2, times = 2, measurement = "binary", n_init = 3,
          random_state = 1, n_cores = 1, n_steps = 3, correction = "BCH", ...)
}

.bd_last <- function() {
  if (is.null(.bd_cache$last))
    .bd_cache$last <- .bd_fit(distal = data.frame(y = .bd_sim()$y,
                                                  yb = .bd_sim()$yb))
  .bd_cache$last
}

# The case weights on each cell: paths summed onto their last status, or the
# path weights themselves.
.bd_cell_w <- function(fit, on) {
  W <- fit$threestep$bch_weights
  if (on == "path") return(W)
  g <- as.matrix(expand.grid(rep(list(1:2), 2)))
  sapply(1:2, function(k) rowSums(W[, g[, 2] == k, drop = FALSE]))
}

test_that("a BCH outcome leaves the transitions exactly where they were", {
  f0 <- .bd_fit()
  f1 <- .bd_last()
  expect_equal(f1$tau, f0$tau, tolerance = 1e-12)
  expect_equal(f1$delta, f0$delta, tolerance = 1e-12)
  expect_equal(unname(f1$loglik_parts[["transitions"]]), f0$loglik,
               tolerance = 1e-10)
})

test_that("step 3's log-likelihood and parameter count are the BCH objective's", {
  for (f in list(.bd_fit(), .bd_last())) {
    l3 <- logLik(f, step = 3)
    expect_equal(as.numeric(l3), f$loglik, tolerance = 1e-12)
    expect_equal(attr(l3, "df"), f$n_params)
    expect_equal(f$metrics$bic, -2 * f$loglik + log(f$metrics$n_eff) * f$n_params,
                 tolerance = 1e-12)
  }
})

test_that("the outcome's estimates are the weighted moments in each cell", {
  f  <- .bd_last()
  d  <- .bd_sim()
  Wk <- .bd_cell_w(f, "last")
  tab <- f$distal
  for (k in 1:2) {
    m <- sum(Wk[, k] * d$y) / sum(Wk[, k])
    v <- sum(Wk[, k] * (d$y - m)^2) / sum(Wk[, k])
    p <- sum(Wk[, k] * d$yb) / sum(Wk[, k])
    expect_equal(tab$estimate[tab$outcome == "y" & tab$parameter == "mean" &
                                tab$status == k], m, tolerance = 1e-10)
    expect_equal(tab$estimate[tab$outcome == "y" & tab$parameter == "variance" &
                                tab$status == k], v, tolerance = 1e-10)
    expect_equal(tab$estimate[tab$outcome == "yb" & tab$status == k], p,
                 tolerance = 1e-10)
  }
})

test_that("each mean's standard error is the sandwich of a weighted mean", {
  f  <- .bd_last()
  d  <- .bd_sim()
  Wk <- .bd_cell_w(f, "last")
  tab <- f$distal
  for (k in 1:2) {
    nk <- sum(Wk[, k])
    m  <- sum(Wk[, k] * d$y) / nk
    se <- sqrt(sum(Wk[, k]^2 * (d$y - m)^2)) / nk
    expect_equal(tab$se[tab$outcome == "y" & tab$parameter == "mean" &
                          tab$status == k], se, tolerance = 1e-6)
  }
})

test_that("a missing outcome drops out of the outcome's term only", {
  d <- .bd_sim()
  y <- d$y
  y[seq(1, length(y), by = 7)] <- NA
  f  <- .bd_fit(distal = data.frame(y = y))
  f0 <- .bd_last()
  expect_equal(f$tau, f0$tau, tolerance = 1e-12)
  Wk <- .bd_cell_w(f, "last")
  ok <- !is.na(y)
  m1 <- sum(Wk[ok, 1] * y[ok]) / sum(Wk[ok, 1])
  expect_equal(f$distal$estimate[f$distal$parameter == "mean" &
                                   f$distal$status == 1], m1, tolerance = 1e-10)
  expect_identical(f$step3_counts$n[f$step3_counts$block == "distal"],
                   as.integer(sum(ok)))
})

test_that("distal_on = \"path\" gives one row per status path", {
  d <- .bd_sim()
  f <- .bd_fit(distal = data.frame(y = d$y), distal_on = "path")
  tab <- f$distal
  means <- tab[tab$parameter == "mean", ]
  expect_identical(means$path, c("1-1", "2-1", "1-2", "2-2"))
  W <- .bd_cell_w(f, "path")
  for (g in 1:4)
    expect_equal(means$estimate[g], sum(W[, g] * d$y) / sum(W[, g]),
                 tolerance = 1e-10)
  # Its parameter count: the structural model plus a mean and a variance per
  # path.
  expect_identical(f$n_params, .bd_fit()$n_params + 8L)
  ct <- outcome_contrasts(f)
  expect_identical(nrow(ct$contrasts %||% ct), 6L)
})

test_that("the path cell is BCH's alone, and needs an outcome", {
  d <- .bd_sim()
  base <- list(d$X, n_statuses = 2, times = 2, measurement = "binary",
               n_init = 1, n_cores = 1)
  expect_error(do.call(fit_lta, c(base, list(n_steps = 3, assignment = "modal",
                                             distal = data.frame(y = d$y),
                                             distal_on = "path"))),
               "needs `n_steps = 3` and `correction = \"BCH\"`")
  expect_error(do.call(fit_lta, c(base, list(n_steps = 1,
                                             distal = data.frame(y = d$y),
                                             distal_on = "path"))),
               "needs `n_steps = 3`")
  expect_error(do.call(fit_lta, c(base, list(n_steps = 3, correction = "BCH",
                                             distal_on = "path"))),
               "give the outcome in `distal`")
})

test_that("a cell with no positive weighted spread is refused, not reported", {
  dist <- list(Y = matrix(c(0, 1, 2, 3), ncol = 1), type = "gaussian",
               names = "y", on = "last")
  grid <- as.matrix(expand.grid(1:2, 1:2))
  # Status 2's weights put more mass on the cases near its mean than the
  # total, so its weighted sum of squares is negative.
  w <- cbind(c(1, 1, 1, 1), 0, c(-1, 1.5, 1.5, -1), 0)
  expect_error(mixtureEM:::.lta_bch_distal_fit(dist, w, grid, 2L),
               "no interior maximum")
})

test_that("one shared variance pools the cells' spread and keeps their means", {
  d  <- .bd_sim()
  f0 <- .bd_fit(distal = data.frame(y = d$y))
  f  <- .bd_fit(distal = data.frame(y = d$y), distal_variances = "equal")
  Wk <- .bd_cell_w(f, "last")
  tab <- f$distal
  m  <- tab$estimate[tab$parameter == "mean"]
  expect_equal(m, f0$distal$estimate[f0$distal$parameter == "mean"],
               tolerance = 1e-12)
  r  <- outer(d$y, m, "-")
  s2 <- sum(Wk * r^2) / sum(Wk)
  v  <- tab[tab$parameter == "variance", ]
  expect_equal(v$estimate, rep(s2, 2), tolerance = 1e-10)
  # One variance instead of two.
  expect_identical(f$n_params, f0$n_params - 1L)
  # The means' block of the Hessian is orthogonal to the log standard
  # deviation's at the maximum, so the shared variance's sandwich reduces to
  # the outer product of its own score over its curvature, squared.
  sc <- rowSums(Wk * (r^2 / s2 - 1))
  se_logsd <- sqrt(sum(sc^2)) / (2 * sum(Wk))
  expect_equal(v$se, rep(2 * s2 * se_logsd, 2), tolerance = 1e-6)
  # The transitions do not move.
  expect_equal(f$tau, f0$tau, tolerance = 1e-12)
})

test_that("a shared variance fits where a cell's own variance has no maximum", {
  grid <- as.matrix(expand.grid(1:2, 1:2))
  w <- cbind(c(1, 1, 1, 1), 0, c(-1, 1.5, 1.5, -1), 0)
  dist <- list(Y = matrix(c(0, 1, 2, 3), ncol = 1), type = "gaussian",
               names = "y", on = "last")
  expect_error(mixtureEM:::.lta_bch_distal_fit(dist, w, grid, 2L),
               "distal_variances = \"equal\"")
  dist$variances <- "equal"
  fit <- mixtureEM:::.lta_bch_distal_fit(dist, w, grid, 2L)
  # Status 1: mean 1.5, sum of squares 5 on weight 4; status 2: mean 1.5,
  # sum of squares -3.75 on weight 1. Pooled: 1.25 / 5.
  expect_equal(fit$dist$var[, 1], c(0.25, 0.25), tolerance = 1e-12)
  expect_identical(ncol(fit$S), 3L)
  expect_identical(dim(fit$H), c(3L, 3L))
})

test_that("distal_variances is checked before anything is fitted", {
  d <- .bd_sim()
  base <- list(d$X, n_statuses = 2, times = 2, measurement = "binary",
               n_init = 1, n_cores = 1)
  expect_error(do.call(fit_lta, c(base, list(n_steps = 3, correction = "BCH",
                                             distal_variances = "equal"))),
               "give the outcome in `distal`")
  expect_error(do.call(fit_lta, c(base, list(n_steps = 3, correction = "BCH",
                                             distal = data.frame(y = d$y),
                                             distal_variances = "pooled"))),
               "must be \"free\" or \"equal\"")
  expect_error(do.call(fit_lta, c(base, list(n_classes = 2,
                                             distal = data.frame(y = d$y),
                                             distal_on = "chain",
                                             distal_variances = "equal"))),
               "not yet available")
})
