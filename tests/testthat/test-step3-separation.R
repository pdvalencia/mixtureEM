# Separation in the class-membership regression (R/separation.R): a covariate
# value that occurs in one class only has no finite coefficient, so its
# standard error is NA and one warning names it; a large coefficient with a
# finite maximum is left alone.

.sep_data <- function(n = 400, complete = TRUE, seed = 11) {
  set.seed(seed)
  x1 <- rnorm(n); x2 <- rbinom(n, 1, .3)
  cl <- if (complete) 1L + x2 else ifelse(runif(n) < plogis(.2 + .5 * x1 + x2), 2L, 1L)
  p  <- c(.85, .15)[cl]
  items <- sapply(1:5, function(j) rbinom(n, 1, p))
  colnames(items) <- paste0("Y", 1:5)
  list(items = items, X = data.frame(x1 = x1, x2 = x2))
}
.p0 <- list(latent = 0, categorical = 0, poisson = 0, variances = 0)
.sep_warned <- function(expr) {
  w <- character()
  r <- withCallingHandlers(expr,
    warning = function(x) { w <<- c(w, conditionMessage(x)); invokeRestart("muffleWarning") },
    message = function(m) invokeRestart("muffleMessage"))
  list(fit = r, warned = any(grepl("no finite estimate along `x2`", w)))
}
.x2_se <- function(f) {
  b <- f$sm$parameters$beta; D <- ncol(b)
  k <- which(!apply(b, 1, function(r) all(r == 0)))[1]
  sqrt(f$sm$parameters$V_robust[(k - 1) * D + D, (k - 1) * D + D])
}

test_that("complete separation: NA standard error and a warning on the corrected routes", {
  d <- .sep_data()
  f0 <- suppressMessages(fit_mixture(d$items, n_classes = 2, measurement = "binary",
                                     n_init = 3, random_state = 1, n_cores = 1,
                                     bayes_constants = .p0))
  for (corr in c("ML", "BCH")) {
    o <- .sep_warned(add_covariates(f0, d$X, correction = corr))
    expect_true(o$warned, info = corr)
    expect_true(is.na(.x2_se(o$fit)), info = corr)
    expect_identical(o$fit$sm$parameters$separated, "x2")
    expect_match(paste(utils::capture.output(summary(o$fit)), collapse = "\n"), "NA")
  }
  o <- .sep_warned(add_covariates(f0, d$X, n_steps = 2))
  expect_true(o$warned)
})

test_that("no separation: no warning and finite standard errors", {
  d <- .sep_data(complete = FALSE)
  f0 <- suppressMessages(fit_mixture(d$items, n_classes = 2, measurement = "binary",
                                     n_init = 3, random_state = 1, n_cores = 1))
  for (corr in c("ML", "BCH")) {
    o <- .sep_warned(add_covariates(f0, d$X, correction = corr))
    expect_false(o$warned, info = corr)
    expect_true(is.finite(.x2_se(o$fit)), info = corr)
    expect_null(o$fit$sm$parameters$separated)
  }
})
