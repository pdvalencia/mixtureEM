# ==============================================================================
# plot() for a model-selection sweep
# ==============================================================================
#
# The picture itself is not testable without comparing rasters, so these check
# the two things that are: that the sweep returns something plot() can dispatch
# on, and that drawing the two-panel version leaves the graphics state as it
# found it. The second matters because `entropy = TRUE` sets mfrow, and a plot
# method that leaks that setting silently splits every subsequent plot the user
# draws in the same session.

.cmp_sweep <- function() {
  set.seed(20260813)
  n   <- 200
  cls <- rbinom(n, 1, 0.5)
  X   <- matrix(rbinom(n * 6, 1, ifelse(rep(cls, 6) == 1L, 0.85, 0.15)), n, 6)
  capture.output(
    out <- suppressMessages(suppressWarnings(
      compare_mixtures(X, k_range = 1:3, measurement = "binary", n_init = 3))))
  out
}

test_that("a sweep returns something plot() can dispatch on", {
  out <- .cmp_sweep()
  expect_s3_class(out, "mixture_comparison")

  # Classing it must not change how it is used. Every documented element still
  # comes out of a plain `$`.
  expect_true(is.data.frame(out$fit_table))
  expect_equal(out$fit_table$Classes, 1:3)
  expect_length(out$models, 3L)
  expect_true(is.numeric(out$best_k))
})

test_that("entropy = TRUE leaves the graphics parameters unchanged", {
  out <- .cmp_sweep()

  pdf(NULL)
  on.exit(dev.off(), add = TRUE)
  before <- par(no.readonly = TRUE)

  expect_invisible(plot(out, indices = c("BIC", "AIC"), entropy = TRUE))
  expect_equal(par("mfrow"), before$mfrow)
  expect_equal(par("mar"), before$mar)

  # The single-panel path too, and a bad index is refused rather than silently
  # dropped onto an axis it does not belong on.
  plot(out)
  expect_equal(par("mfrow"), before$mfrow)
  expect_error(plot(out, indices = "LL"))
  expect_error(plot(out, indices = "Entropy"))
})

test_that("the enumeration table carries AWE, BF and cmP by their definitions", {
  set.seed(52)
  X <- rbind(matrix(rbinom(600, 1, 0.85), ncol = 5),
             matrix(rbinom(400, 1, 0.15), ncol = 5))
  capture.output(res <- compare_mixtures(X, k_range = 1:3,
                                         measurement = "binary", n_init = 3,
                                         n_cores = 1))
  tab <- res$fit_table
  n   <- nrow(X)
  expect_equal(tab$AWE, -2 * tab$LL + 2 * tab$Params * (log(n) + 1.5))
  sic <- -tab$BIC / 2
  # Row K holds K against K - 1, so above 1 favours the row's own model.
  expect_equal(tab$BF, c(NA, exp(sic[2] - sic[1]), exp(sic[3] - sic[2])))
  expect_equal(tab$cmP, exp(sic) / sum(exp(sic)))
  expect_equal(sum(tab$cmP), 1)

  # A spread of BIC wide enough to overflow exp() naively still normalises.
  big <- mixtureEM:::.bf_cmp(data.frame(BIC = c(20000, 18000, 18010)))
  expect_equal(big$cmP, c(0, 1 / (1 + exp(-5)), exp(-5) / (1 + exp(-5))))
})

test_that("collapsed and empty-class rows are crossed and never the minimum", {
  tab <- data.frame(Classes = 1:4, BIC = c(1000, 900, 850, 840),
                    Collapsed = c(FALSE, FALSE, FALSE, TRUE),
                    NoGain = c(FALSE, FALSE, NA, FALSE))
  out <- mixtureEM:::.cmp_plot_ineligible(tab)
  expect_equal(out, c(FALSE, FALSE, FALSE, TRUE))
  # The marker lands where the table's best model is, not on the spike.
  expect_equal(mixtureEM:::.cmp_plot_min(tab$BIC, out),
               mixtureEM:::.sweep_best_row(tab))
  expect_equal(mixtureEM:::.cmp_plot_min(tab$BIC, out), 3L)
  # Every row ineligible: the lowest is still marked.
  expect_equal(mixtureEM:::.cmp_plot_min(tab$BIC, rep(TRUE, 4)), 4L)
  # A table without the columns flags nothing.
  expect_equal(mixtureEM:::.cmp_plot_ineligible(tab[, 1:2]), rep(FALSE, 4))
  # And the drawing runs with a crossed row.
  sweep <- structure(list(fit_table = transform(tab, Entropy = .8,
                                                Unreplicated = FALSE)),
                     class = "mixture_comparison")
  pdf(NULL); on.exit(dev.off(), add = TRUE)
  expect_invisible(plot(sweep, entropy = TRUE))
})
