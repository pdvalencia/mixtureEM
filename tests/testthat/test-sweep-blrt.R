# The BLRT column of a class-enumeration sweep (R/sweep_blrt.R): row K holds
# K - 1 against K on the sweep's own fits, reproducible pair by pair, the same
# whether asked for in the sweep or added afterwards with blrt(x).

sb_data <- function() {
  set.seed(11)
  z <- sample(2, 240, TRUE)
  X <- matrix(rbinom(240 * 5, 1, c(.85, .15)[z]), 240) * 1
  colnames(X) <- paste0("u", 1:5)
  X
}
sb_ml <- list(categorical = 0, latent = 0, variances = 0)

test_that("the column holds K - 1 against K on the sweep's own fits", {
  X <- sb_data()
  # blrt()'s own warnings name the pair's model (the p-value at 9 draws sits
  # one step from .05).
  expect_warning(invisible(capture.output(cmp <- suppressMessages(
    compare_mixtures(X, k_range = 1:3, measurement = "binary", n_init = 5,
                     n_cores = 1, bayes_constants = sb_ml, blrt = TRUE,
                     blrt_reps = 9, blrt_control = list(n_init_boot = 2))))),
    "^2-class model: The bootstrap p-value")
  tab <- cmp$fit_table
  expect_true(is.na(tab$BLRT_p[1]))
  expect_true(all(is.finite(tab$BLRT_p[2:3])))
  expect_equal(names(cmp$blrt), c("K1", "K2", "K3"))
  expect_null(cmp$blrt$K1)
  # No refit: the observed statistic is the LL column's difference.
  expect_equal(cmp$blrt$K3$obs_diff, 2 * (tab$LL[3] - tab$LL[2]))
  # The pair ending at K is drawn from seed random_state + K (default 1).
  set.seed(1 + 3)
  h <- suppressWarnings(blrt(X, 2, 3, measurement = "binary",
                             fits = list(cmp$models$K2, cmp$models$K3),
                             n_reps = 9, n_init_boot = 2, n_cores = 1,
                             verbose = FALSE, bayes_constants = sb_ml))
  expect_identical(h$null_dist, cmp$blrt$K3$null_dist)

  # Clear two-class data: no 1-class draw reaches the 1 vs 2 statistic, and
  # the printed p says so rather than showing 1/(B + 1).
  expect_equal(tab$BLRT_p[2], 1 / 10)
  out <- capture.output(print(cmp))
  expect_true(any(grepl("< 0.111", out[grepl("^ +2 ", out)], fixed = TRUE)))
  expect_true(any(grepl("BLRT p from 9 bootstrap draws per comparison", out,
                        fixed = TRUE)))

  # blrt(x) on the same sweep without the column gives the same column, and
  # `k` restricts it to some pairs.
  cmp0 <- cmp
  cmp0$fit_table$BLRT_p <- NULL
  cmp0$blrt <- NULL
  again <- suppressWarnings(suppressMessages(
    blrt(cmp0, n_reps = 9, n_init_boot = 2, n_cores = 1)))
  expect_s3_class(again, "mixture_comparison")
  expect_identical(again$fit_table$BLRT_p, tab$BLRT_p)
  one <- suppressWarnings(suppressMessages(
    blrt(cmp0, k = 3, n_reps = 9, n_init_boot = 2, n_cores = 1)))
  expect_true(is.na(one$fit_table$BLRT_p[2]))
  expect_identical(one$fit_table$BLRT_p[3], tab$BLRT_p[3])
  expect_error(blrt(cmp0, k = 1), "larger model")
})

test_that("a pair the bootstrap does not cover is NA with a reason, before any draw", {
  X <- sb_data()
  z <- data.frame(z = rnorm(nrow(X)))
  expect_warning(invisible(capture.output(cmp <- suppressMessages(
    compare_mixtures(X, k_range = 1:2, measurement = "binary", n_init = 3,
                     n_cores = 1, predictors = z, blrt = TRUE,
                     blrt_reps = 9)))),
    "BLRT not run for 1 vs 2: the fits carry class predictors")
  expect_true(all(is.na(cmp$fit_table$BLRT_p)))
  expect_match(cmp$blrt$K2$reason, "class predictors")

  expect_error(compare_mixtures(X, k_range = 1:2, measurement = "binary",
                                blrt = TRUE, blrt_reps = 0),
               "blrt_reps")
  expect_error(compare_mixtures(X, k_range = 1:2, measurement = "binary",
                                blrt = TRUE, blrt_control = list(seed = 1)),
               "blrt_control")
})

test_that("the BF column follows the same row rule", {
  tab <- .bf_cmp(data.frame(BIC = c(1030, 960, 980)))
  expect_true(is.na(tab$BF[1]))
  # Above 1 favours the row's own (larger) model.
  expect_gt(tab$BF[2], 1)
  expect_lt(tab$BF[3], 1)
})

test_that("a growth sweep bootstraps its own fits; an LTA sweep refuses", {
  set.seed(3)
  n <- 150
  g <- sample(0:1, n, TRUE)
  Y <- outer(2 * g, 0:3) + matrix(rnorm(n * 4), n)
  expect_no_error(suppressWarnings(cmp <- compare_longitudinal(
    Y, k_range = 1:2, model = "gmm", times = 4, n_init = 3, n_cores = 1,
    verbose = FALSE, blrt = TRUE, blrt_reps = 3, family = "gaussian")))
  expect_true(is.finite(cmp$fit_table$BLRT_p[2]))
  expect_equal(cmp$blrt$K2$obs_diff,
               2 * (cmp$fit_table$LL[2] - cmp$fit_table$LL[1]))

  X <- matrix(rbinom(200 * 6, 1, .5), 200) * 1
  colnames(X) <- paste0("t", rep(1:2, each = 3), "_i", rep(1:3, 2))
  expect_warning(cmp <- suppressMessages(compare_longitudinal(
    X, k_range = 2:3, model = "lta", times = 2, measurement = "binary",
    n_init = 2, n_cores = 1, verbose = FALSE, blrt = TRUE, blrt_reps = 3)),
    "BLRT not run for 2 vs 3: the bootstrap does not cover latent transition")
  expect_true(all(is.na(cmp$fit_table$BLRT_p)))
})
