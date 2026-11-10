# How many cases each step used (R/case_counts.R; ?missing_data): stored once
# on the fit, printed by print() and summary(), written by report_methods().

.cc_data <- function(n = 300, seed = 11) {
  set.seed(seed)
  cls <- rbinom(n, 1, 0.4) + 1
  p   <- rbind(c(.85, .8, .8, .2, .2), c(.15, .2, .25, .8, .85))
  X   <- t(sapply(cls, function(k) rbinom(5, 1, p[k, ])))
  x   <- rnorm(n, mean = cls - 1.5)
  z   <- rnorm(n, mean = 1.5 * (cls - 1))
  x[1:30]  <- NA                       # 30 miss the predictor
  z[21:60] <- NA                       # 40 miss the outcome, 10 of them also x
  list(X = X, x = x, z = z)
}

.cc_lines <- function(f, pattern = "^(Cases Removed|Observations|Step [0-9] n)")
  grep(pattern, capture.output(print(f)), value = TRUE)

.cc_quiet <- function(e) suppressWarnings(suppressMessages(e))

test_that("each stepwise route stores and prints its step-3 sample", {
  d   <- .cc_data()
  fit <- .cc_quiet(fit_mixture(d$X, n_classes = 2, measurement = "binary",
                               n_init = 5, random_state = 1))
  expect_identical(.cc_lines(fit), "Observations       : 300 (complete)")

  fc <- .cc_quiet(add_covariates(fit, data.frame(x = d$x)))
  expect_identical(fc$step3_counts$n, 270L)
  expect_identical(fc$step3_counts$listwise, 30L)
  expect_identical(.cc_lines(fc)[2], "Step 3 n           : 270 of 300 (30 listwise)")

  fm <- .cc_quiet(add_covariates(fit, data.frame(x = d$x),
                                 missing_predictors = "mean"))
  expect_identical(.cc_lines(fm)[2], "Step 3 n           : 300 (30 mean-filled)")

  # BCH leaves an outcome-missing case out; ML keeps it for the class sizes
  # and prints its own re-estimated sizes beside step 1's.
  fb <- .cc_quiet(add_outcome(fit, d$z, outcome_type = "continuous",
                              correction = "BCH"))
  expect_identical(.cc_lines(fb)[2], "Step 3 n           : 260 of 300 (40 no outcome)")
  fl <- .cc_quiet(add_outcome(fit, d$z, outcome_type = "continuous",
                              correction = "ML"))
  expect_identical(.cc_lines(fl)[2], "Step 3 n           : 300 (40 no outcome, kept)")
  sz <- attr(fl$step3_counts, "sizes")
  expect_equal(sz, colMeans(exp(fl$log_resp)), tolerance = 1e-12)
  expect_true(any(grepl("Step 1    Step 3", capture.output(print(fl)))))
  expect_true(any(grepl("^Class Sizes \\(Step 1\\):", capture.output(print(fb)))))

  f2 <- .cc_quiet(add_outcome(fit, d$z, outcome_type = "continuous", steps = 2))
  expect_identical(.cc_lines(f2)[2], "Step 2 n           : 260 of 300 (40 no outcome)")

  # A joint model: one line per block, the listwise deletion shared.
  fj <- .cc_quiet(add_outcome(fit, data.frame(z = d$z), outcome_type = "continuous",
                              predictors = data.frame(x = d$x), correction = "BCH"))
  expect_identical(.cc_lines(fj)[2:3], c(
    "Step 3 n, class    : 270 of 300 (30 listwise)",
    # "of 300" would cross the 57-character rule, so it is dropped.
    "Step 3 n, outcome  : 240 (30 listwise, 30 no outcome)"))
  expect_true(all(nchar(.cc_lines(fj)) <= 57L))
})

test_that("step 1 counts incomplete and removed cases; one-step counts its deletions", {
  d <- .cc_data()
  X <- d$X
  X[1:12, 2] <- NA                     # 12 incomplete cases
  X[299:300, ] <- NA                   # 2 with no observed indicator
  f <- .cc_quiet(fit_mixture(X, n_classes = 2, measurement = "binary",
                             n_init = 5, random_state = 1))
  expect_identical(.cc_lines(f), c(
    "Cases Removed      : 2 (no observed indicator)",
    "Observations       : 298 (12 incomplete, FIML)"))

  o <- .cc_quiet(fit_mixture(d$X, n_classes = 2, measurement = "binary",
                             predictors = data.frame(x = d$x), n_steps = 1,
                             n_init = 5, random_state = 1))
  expect_identical(.cc_lines(o), "Observations       : 270 of 300 (30 listwise)")
})

test_that("summary() repeats the counts and report_methods() writes them", {
  d   <- .cc_data()
  fit <- .cc_quiet(fit_mixture(d$X, n_classes = 2, measurement = "binary",
                               n_init = 5, random_state = 1))
  fc  <- .cc_quiet(add_covariates(fit, data.frame(x = d$x), correction = "BCH"))
  s   <- capture.output(res <- summary(fc))
  expect_true("Step 1 n           : 300 (complete)" %in% s)
  expect_true("Step 3 n           : 270 of 300 (30 listwise)" %in% s)
  expect_identical(res$n$step3$n, 270L)
  r <- paste(capture.output(report_methods(fc)), collapse = " ")
  expect_match(r, "used 270 of the 300 cases", fixed = TRUE)
  expect_match(r, "30 cases had a missing predictor or covariate and were left out",
               fixed = TRUE)
})

test_that("fit_lta(n_steps = 2 or 3) prints its structural sample", {
  s <- .lta_cov_refine_sim()
  z <- s$Z$z
  z[c(3, 17, 40, 41, 99)] <- NA
  fit <- function(...) .cc_quiet(fit_lta(s$X, n_statuses = 2, times = 3,
    measurement = "binary", predictors_transition = data.frame(z = z),
    n_init = 3, random_state = 2, max_iter = 200, n_cores = 1,
    standard_errors = FALSE, ...))
  f2 <- fit(n_steps = 2)
  expect_identical(.cc_lines(f2), c("Observations       : 300 (complete)",
                                    "Step 2 n           : 295 of 300 (5 listwise)"))
  f3 <- fit(n_steps = 3, assignment = "modal")
  expect_identical(.cc_lines(f3)[2], "Step 3 n           : 295 of 300 (5 listwise)")
  expect_true(any(grepl("Step 3 n           : 295 of 300",
                        capture.output(summary(f3)), fixed = TRUE)))
  f1 <- fit(n_steps = 1)
  expect_identical(.cc_lines(f1), "Observations       : 295 of 300 (5 listwise)")
})
