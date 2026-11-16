# absolute_fit(bootstrap = TRUE): the reference distribution of the fit
# statistics simulated from the fitted model.

.afb_data <- function(n = 400, J = 4, seed = 1, p = c(.8, .2), w = c(.6, .4)) {
  set.seed(seed)
  k <- sample.int(2, n, TRUE, w)
  X <- vapply(seq_len(J), function(j) rbinom(n, 1, p[k]), numeric(n))
  colnames(X) <- paste0("y", seq_len(J))
  X
}
.afb_fit <- function(X, K = 2, ...)
  suppressWarnings(fit_mixture(X, n_classes = K, measurement = "binary",
                               n_init = 5, n_cores = 1, random_state = 1, ...))
.afb_ctl <- list(seed = 11, n_cores = 1, verbose = FALSE)

test_that("a replicate keeps the observed missing values and the sample size", {
  X <- .afb_data()
  X[sample(length(X), 150)] <- NA
  X <- X[rowSums(!is.na(X)) > 0, ]
  fit  <- .afb_fit(X)
  spec <- .af_sim_spec(fit)
  set.seed(2)
  Xr <- .af_draw(spec, seq_len(nrow(X)))
  expect_identical(dim(Xr), dim(X))
  expect_identical(is.na(Xr), is.na(X))
  expect_true(all(Xr[!is.na(Xr)] %in% c(0, 1)))
})

test_that("fitting the distinct patterns with frequency weights is the case-level fit", {
  X   <- .afb_data(n = 300, J = 5)
  fit <- .afb_fit(X)
  set.seed(3)
  Xr  <- .af_draw(.af_sim_spec(fit), seq_len(nrow(X)))
  cw  <- .af_compress(Xr)
  rf  <- .af_refitter(fit, 1L)
  a <- rf(cw$X, cw$w, 1L)
  b <- rf(Xr, NULL, 1L)
  expect_lt(nrow(cw$X), nrow(Xr))
  expect_equal(a$metrics$ll, b$metrics$ll, tolerance = 1e-8)
  expect_equal(.absolute_fit_stats(a)$g2, .absolute_fit_stats(b)$g2,
               tolerance = 1e-8)
})

test_that("the bootstrap is reproducible and does not depend on n_cores", {
  skip_on_cran()
  fit <- .afb_fit(.afb_data(n = 300))
  a <- absolute_fit(fit, bootstrap = TRUE, reps = 20, bootstrap_control = .afb_ctl)
  b <- absolute_fit(fit, bootstrap = TRUE, reps = 20, bootstrap_control = .afb_ctl)
  c2 <- absolute_fit(fit, bootstrap = TRUE, reps = 20,
                     bootstrap_control = utils::modifyList(.afb_ctl,
                                                           list(n_cores = 2)))
  expect_identical(a$boot$draws, b$boot$draws)
  expect_equal(a$boot$draws, c2$boot$draws)
  expect_identical(a$boot$n_draws, 20L)
  # The statistics themselves are what absolute_fit() gives without it.
  expect_identical(a$g2, absolute_fit(fit)$g2)
})

test_that("on a dense table the bootstrap and chi-square p-values agree", {
  # Four binary items and 1,000 cases: 16 cells, all well filled, so the
  # chi-square approximation holds and the two must tell the same story.
  fit <- .afb_fit(.afb_data(n = 1000, seed = 4))
  a   <- absolute_fit(fit, bootstrap = TRUE, reps = 99,
                      bootstrap_control = .afb_ctl)
  expect_lt(abs(a$boot$p_value - a$p_value), 0.15)
  expect_lt(abs(a$boot$p_value_x2 - a$p_value_x2), 0.15)
})

test_that("a model no draw reaches prints as < 1/B, never as zero", {
  # Two-class data fitted with one class: every draw from the one-class fit
  # sits far below the observed statistic.
  fit <- .afb_fit(.afb_data(n = 400, seed = 5), K = 1)
  a   <- absolute_fit(fit, bootstrap = TRUE, reps = 19,
                      bootstrap_control = .afb_ctl)
  expect_equal(a$boot$p_value, 1 / 20)
  out <- capture.output(print(a))
  expect_true(any(grepl("< 0.053", out, fixed = TRUE)))
  expect_true(any(grepl("Boot p: share of 19 draws", out, fixed = TRUE)))
})

test_that("missing data run through the bootstrap on the MAR statistic", {
  X <- .afb_data(n = 300, J = 5, seed = 6)
  X[sample(length(X), 120)] <- NA
  X <- X[rowSums(!is.na(X)) > 0, ]
  fit <- .afb_fit(X)
  a   <- absolute_fit(fit, bootstrap = TRUE, reps = 10,
                      bootstrap_control = .afb_ctl)
  expect_true(isTRUE(a$mar))
  expect_identical(a$boot$n_failed, 0L)
  expect_true(all(is.finite(a$boot$draws$g2)))
})

test_that("a sampling-weighted fit is refused with a reason and keeps its statistics", {
  X   <- .afb_data(n = 300, seed = 7)
  fit <- .afb_fit(X, weights = runif(300, .5, 2))
  expect_message(a <- absolute_fit(fit, bootstrap = TRUE, reps = 5,
                                   bootstrap_control = .afb_ctl),
                 "sampling weights")
  expect_null(a$boot)
  expect_true(is.finite(a$g2))
})

test_that("draws kept from an interrupted run give p-values from their count", {
  obs   <- list(g2 = 10, x2 = 10, cressie_read = 10, dissimilarity = .1)
  draws <- cbind(c(5, 12, NA, 9), c(11, 12, NA, 1), c(1, 2, NA, 3),
                 c(.2, .05, NA, .3))
  r <- suppressMessages(.af_attach(obs, draws, reps = 50, interrupted = TRUE))
  expect_identical(r$boot$n_draws, 3L)
  expect_identical(r$boot$n_failed, 1L)
  expect_identical(r$boot$n_requested, 50L)
  expect_true(r$boot$interrupted)
  expect_equal(r$boot$p_value, (1 + 1) / 4)
  expect_equal(r$boot$p_value_x2, (1 + 2) / 4)
  expect_equal(r$boot$p_value_cressie_read, 1 / 4)
  expect_equal(r$boot$p_value_dissimilarity, (1 + 2) / 4)
})

test_that("a comparison's BLRT draws are reused and topped up", {
  skip_on_cran()
  X   <- .afb_data(n = 300, J = 5, seed = 8)
  invisible(capture.output(cmp <- suppressWarnings(suppressMessages(
    compare_mixtures(X, k_range = 1:3, measurement = "binary", n_init = 5,
                     n_cores = 1, blrt = TRUE, blrt_reps = 19,
                     verbose = FALSE)))))
  fd <- cmp$blrt$K3$fit_draws
  expect_s3_class(fd, "data.frame")
  expect_gt(nrow(fd), 0L)
  a <- absolute_fit(cmp, k = 2, bootstrap = TRUE, reps = 30,
                    bootstrap_control = .afb_ctl)
  expect_identical(a$boot$n_reused, nrow(fd))
  expect_identical(a$boot$n_draws, 30L)
  expect_equal(unname(as.matrix(a$boot$draws[seq_len(nrow(fd)), ])),
               unname(as.matrix(fd)))
  # The statistics are the 2-class fit's own.
  expect_identical(a$g2, absolute_fit(cmp$models$K2)$g2)
  expect_true(any(grepl("reused from the BLRT", capture.output(print(a)))))
  expect_error(absolute_fit(cmp, k = 7), "one of 1, 2, 3")
})

test_that("a polytomous repeated-measures fit keeps its categories in every refit", {
  set.seed(1)
  n <- 200; k <- sample(1:2, n, TRUE)
  P <- rbind(c(.7, .25, .05), c(.1, .3, .6))
  X <- sapply(1:6, function(j)
    vapply(k, function(kk) sample(1:3, 1, prob = P[kk, ]), 1L))
  colnames(X) <- paste0("u", rep(1:2, 3), "_", rep(1:3, each = 2))
  f <- suppressWarnings(fit_rmlca(X, n_classes = 2, times = 3,
                                  measurement = "categorical", n_init = 3,
                                  n_cores = 1, random_state = 1))
  # The BLRT's replicate specification reads them off the occasions.
  expect_equal(.blrt_mixture_spec(f)$args$cats, c(3L, 3L))
  # A draw in which an item never takes its top category is still refitted
  # over three categories, from the fitted estimates.
  set.seed(2)
  Xr <- .af_draw(.af_sim_spec(f), seq_len(n))
  Xr[Xr[, 1] == 3, 1] <- 2
  cw <- .af_compress(Xr)
  r  <- .af_refitter(f, 1L)(cw$X, cw$w, 1L)
  expect_true(is.finite(r$metrics$ll))
  expect_true(is.finite(.absolute_fit_stats(r)$g2))
})
