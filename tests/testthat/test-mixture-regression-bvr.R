# Two-level and longitudinal residuals of a mixture regression. With one class
# every statistic is a closed formula of the data, recomputed here by hand.

off <- list(latent = 0, categorical = 0, poisson = 0, variances = 0)

long_data <- function(seed, N = 30, T = 4) {
  set.seed(seed)
  d <- data.frame(id = rep(seq_len(N), each = T), t = rep(seq_len(T), N))
  u <- rnorm(N, 0, 0.8)
  d$y <- 2 + u[d$id] + 0.3 * d$t + rnorm(nrow(d))
  d$u <- rpois(nrow(d), exp(0.5 + 0.4 * u[d$id]))
  d$b <- rbinom(nrow(d), 1, plogis(u[d$id]))
  d
}

# Within-person pairs (all, or `lag` positions apart), both values observed.
hand_pairs <- function(d, v, lag = NULL) {
  A <- B <- integer(0)
  for (g in split(seq_len(nrow(d)), d$id)) {
    cm <- utils::combn(length(g), 2)
    if (!is.null(lag)) cm <- cm[, cm[2, ] - cm[1, ] == lag, drop = FALSE]
    A <- c(A, g[cm[1, ]]); B <- c(B, g[cm[2, ]])
  }
  k <- !is.na(d[[v]][A]) & !is.na(d[[v]][B])
  list(a = d[[v]][A[k]], b = d[[v]][B[k]])
}

hand_numeric <- function(d, v, scaled) {
  d$pos <- ave(d$id, d$id, FUN = seq_along)
  o <- d[!is.na(d[[v]]), ]
  y <- o[[v]]; e <- y - mean(y); s2 <- mean(e^2)
  N <- length(unique(d$id)); T <- max(o$pos); n <- nrow(o)
  case <- sum(tapply(e, o$id, sum)^2 / tapply(e, o$id, length)) / s2 / (N - 1)
  S <- T * sum(o$pos == 1)
  time <- sum(tapply(e, o$pos, sum)^2 / tapply(e, o$pos, length)) / (T - 1) /
    (sum(y^2) / S - (sum(y) / S)^2)
  rc <- function(p) {
    a <- c(p$a, p$b); b <- c(p$b, p$a); m <- mean(a)
    c(cov = mean((a - m) * (b - m)), v = mean((a - m)^2), n = length(p$a))
  }
  ap <- rc(hand_pairs(d, v))
  pairs <- ap[["n"]] * ap[["cov"]]^2 * (if (scaled) s2^2 else 1) / ap[["v"]]^4 / (n / N)
  lags <- sapply(1:2, function(l) { r <- rc(hand_pairs(d, v, l)); N * (r[["cov"]] / r[["v"]])^2 })
  c(Case = case, Pairs = pairs, Time = time, Lag1 = lags[1], Lag2 = lags[2])
}

test_that("one-class continuous residuals equal their closed forms, gaps included", {
  d <- long_data(1)
  set.seed(2); d$y[sample(nrow(d), 20)] <- NA
  d <- d[!(d$id %% 5 == 0 & d$t == 4), ]          # some people have three rows
  fit <- fit_mixture_regression(d, id = "id", n_classes = 1, bayes_constants = off,
    outcomes = list(y = list(family = "gaussian")), n_cores = 1)
  b <- bivariate_residuals(fit)
  expect_s3_class(b, "bivariate_residuals_long")
  expect_equal(unlist(b["y", ]), hand_numeric(d, "y", TRUE), tolerance = 1e-8)
})

test_that("one-class count residuals use the unscaled pair difference", {
  d <- long_data(3)
  fit <- fit_mixture_regression(d, id = "id", n_classes = 1, bayes_constants = off,
    outcomes = list(u = list(family = "poisson")), n_cores = 1)
  expect_equal(unlist(bivariate_residuals(fit)["u", ]), hand_numeric(d, "u", FALSE),
               tolerance = 1e-8)
})

test_that("one-class binary residuals are Pearson statistics per degree of freedom", {
  d <- long_data(4)
  fit <- fit_mixture_regression(d, id = "id", n_classes = 1, bayes_constants = off,
    outcomes = list(b = list(family = "binomial")), n_cores = 1)
  got <- unlist(bivariate_residuals(fit)["b", ])
  x2 <- function(n) { E <- outer(rowSums(n), colSums(n)) / sum(n); k <- E > 0; sum((n[k] - E[k])^2 / E[k]) }
  N <- 30; T <- 4
  d$pos <- ave(d$id, d$id, FUN = seq_along)
  # with one class the expected table is the independence table
  expect_equal(got[["Time"]], x2(table(d$b, d$pos)) / (T - 1), tolerance = 1e-8)
  p <- hand_pairs(d, "b", 1)
  expect_equal(got[["Lag1"]], x2(table(p$a, p$b)) / (length(p$a) / N), tolerance = 1e-6)
  pb <- mean(d$b)
  nc <- cbind(tapply(1 - d$b, d$id, sum), tapply(d$b, d$id, sum))
  Ec <- matrix(c(T * (1 - pb), T * pb), N, 2, byrow = TRUE)
  expect_equal(got[["Case"]], sum((nc - Ec)^2 / Ec) / (N - 1), tolerance = 1e-8)
  # Pairs: the symmetric table of all within-person pairs, off-diagonal collapsed
  p <- hand_pairs(d, "b")
  n <- table(factor(c(p$a, p$b), 0:1), factor(c(p$b, p$a), 0:1)) / 2
  m <- rowSums(n) / sum(n); E <- outer(m, m) * sum(n)
  nn <- c(n[1, 1], 2 * n[1, 2], n[2, 2]); EE <- c(E[1, 1], 2 * E[1, 2], E[2, 2])
  expect_equal(got[["Pairs"]], sum((nn - EE)^2 / EE) / 1 / T, tolerance = 1e-6)
})

test_that("two-class residuals run for several outcomes and refuse what is not covered", {
  d <- long_data(5)
  d$o <- cut(d$y, c(-Inf, 1.5, 2.5, Inf), labels = FALSE)
  fit <- fit_mixture_regression(d, id = "id", n_classes = 2, n_init = 3, random_state = 1,
    outcomes = list(y = list(family = "gaussian"), b = list(family = "binomial"),
                    o = list(family = "ordinal")), n_cores = 1)
  b <- bivariate_residuals(fit)
  expect_equal(rownames(b), c("y", "b", "o"))
  expect_true(all(is.finite(unlist(b[c("y", "b"), ]))))
  expect_true(all(unlist(b[c("y", "b"), ]) >= 0))
  expect_true(all(is.na(unlist(b["o", ]))))
  expect_output(print(b), "Ordinal outcomes: not yet available")
  f1 <- fit_mixture_regression(d[d$id <= 20 & d$t == 1, ], n_classes = 1,
    outcomes = list(y = list(family = "gaussian")), n_cores = 1)
  expect_message(expect_null(bivariate_residuals(f1)), "id")
})
