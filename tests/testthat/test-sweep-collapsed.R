# A sweep row whose fit collapsed (a class on one value of an item whose
# variance it owns) is marked, printed with `^`, and never named the best K:
# its BIC sits on a spike, not on a maximum.

# A third of the cases answer exactly 1 on `a`: any class that owns them and
# its own variance of `a` collapses onto that value.
floor_sim <- function() {
  set.seed(11)
  n <- 240
  z <- rep(1:2, c(80, 160))
  y <- cbind(a = ifelse(z == 1, 1, rnorm(n, 3.5, 0.8)),
             b = rnorm(n, ifelse(z == 1, 1.5, 3), 0.7),
             c = rnorm(n, ifelse(z == 1, 1.8, 3.2), 0.7))
  y[which(z == 1)[1:4], "a"] <- 1.25
  y
}

sweep_quiet <- function(...) {
  out <- NULL
  utils::capture.output(out <- suppressWarnings(compare_mixtures(...)))
  out
}

test_that("a collapsed row is marked, printed and passed over for the best K", {
  y <- floor_sim()
  cmp <- sweep_quiet(y, k_range = 1:3, measurement = "continuous",
                     variances_equal = FALSE, n_init = 3, random_state = 1,
                     n_cores = 1)
  tab <- cmp$fit_table
  expect_equal(tab$Collapsed, c(FALSE, TRUE, TRUE))
  for (k in 2:3) expect_false(is.null(cmp$models[[paste0("K", k)]]$degenerate))
  # The spike's BIC is the lowest, and it is still not the answer.
  expect_equal(which.min(tab$BIC), 2L)
  expect_equal(cmp$best_k, 1L)

  txt <- utils::capture.output(print(cmp))
  expect_true(any(grepl("-763\\.[0-9]+\\^", txt)))
  expect_true(any(grepl("^\\^ Collapsed at K = 2, 3:", txt)))
  expect_true(any(grepl("Best model according to BIC: 1 class$", txt)))

  text <- paste(report_methods(cmp), collapse = " ")
  expect_match(text, "Among the fits that did not collapse, BIC was lowest for K = 1")
  expect_match(text, "The K = 2, 3 fit had a class collapsed")
})

test_that("equal variances do not collapse and the sweep reads as before", {
  y <- floor_sim()
  cmp <- sweep_quiet(y, k_range = 1:3, measurement = "continuous",
                     variances_equal = TRUE, n_init = 3, random_state = 1,
                     n_cores = 1)
  expect_false(any(cmp$fit_table$Collapsed))
  expect_equal(cmp$best_k, cmp$fit_table$Classes[which.min(cmp$fit_table$BIC)])
  txt <- utils::capture.output(print(cmp))
  expect_false(any(grepl("Collapsed", txt)))
})

test_that("the type sweep's summary skips a structure that collapsed", {
  y <- floor_sim()
  r <- sweep_quiet(y, k_range = 1:3, measurement = "continuous",
                   covariance_types = 1:2, n_init = 3, random_state = 1,
                   n_cores = 1)
  # Type 2 collapses at every K > 1, so its own best is the one-class model,
  # and the best structure is Type 1's best.
  expect_equal(r$types[["Type 2"]]$best_k, 1L)
  expect_false(any(r$summary$Collapsed))
  expect_equal(r$best$type, 1L)
  expect_equal(r$best$k, r$types[["Type 1"]]$best_k)
})

test_that("a table saved before the column existed still prints", {
  y <- floor_sim()
  cmp <- sweep_quiet(y, k_range = 1:2, measurement = "continuous",
                     variances_equal = TRUE, n_init = 2, random_state = 1,
                     n_cores = 1)
  cmp$fit_table$Collapsed <- NULL
  cmp$fit_table$NoGain <- NULL
  expect_output(print(cmp), "Best model according to BIC")
  expect_equal(.sweep_best_row(cmp$fit_table), which.min(cmp$fit_table$BIC))
})
