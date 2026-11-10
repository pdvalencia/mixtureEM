# summary() names an outcome's covariates after the data, pooled or
# class-specific slopes, continuous or categorical outcome, alone or in a
# joint model; Z1, Z2, ... only when the data carry no names.

test_that("outcome covariate slopes are labelled with the covariates' names", {
  set.seed(11); n <- 400
  cls <- rbinom(n, 1, 0.4) + 1
  p <- rbind(c(.85, .8, .8, .2, .2), c(.15, .2, .25, .8, .85))
  X <- t(sapply(cls, function(k) rbinom(5, 1, p[k, ])))
  cv <- data.frame(age = rnorm(n), sex = rbinom(n, 1, .5))
  y  <- rnorm(n, cls + 0.3 * cv$age)
  yc <- rbinom(n, 1, plogis(cls - 1.5 + 0.4 * cv$age))
  q  <- function(e) suppressWarnings(suppressMessages(e))
  fit <- q(fit_mixture(X, n_classes = 2, measurement = "binary", n_init = 3,
                       random_state = 1))

  labels <- function(f) {
    s <- capture.output(summary(f))
    c(any(grepl("^\\s+age\\b", s)), any(grepl("^\\s+sex\\b", s)),
      any(grepl("^\\s+Z[0-9]", s)))
  }
  for (f in list(
    q(add_outcome(fit, y, covariates = cv, outcome_type = "continuous")),
    q(add_outcome(fit, yc, covariates = cv, outcome_type = "categorical")),
    q(add_outcome(fit, yc, covariates = cv, outcome_type = "categorical",
                  slopes = "class_specific")),
    q(add_outcome(fit, y, covariates = cv, outcome_type = "continuous",
                  predictors = data.frame(z = rnorm(n))))))
    expect_identical(labels(f), c(TRUE, TRUE, FALSE))

  # The returned table carries the same names.
  f <- q(add_outcome(fit, y, covariates = cv, outcome_type = "continuous"))
  invisible(capture.output(s <- summary(f)))
  expect_identical(s$outcome$covariate_effects$term, c("age", "sex"))
})
