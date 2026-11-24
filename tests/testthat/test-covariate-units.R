# A covariate's units must not change any estimate or standard error other
# than its own slopes' (which scale by 1/c). Age in years, uncentred, against
# the same age times 100 (and 10,000 for the one-step fit): every path that
# fits a class regression or an outcome on covariates.

units_fixture <- function() {
  set.seed(9)
  n <- 1500
  age <- round(rnorm(n, 30, 6)); x2 <- rbinom(n, 1, .4)
  eta <- cbind(0, -1 + .08 * (age - 30) + .5 * x2, -2.5 + .05 * (age - 30))
  cl <- apply(exp(eta), 1, function(p) sample(1:3, 1, prob = p))
  P <- rbind(rep(.85, 6), c(.85, .85, .85, .2, .2, .2), rep(.15, 6))
  U <- sapply(1:6, function(j) rbinom(n, 1, P[cl, j]))
  y <- c(0, .5, 1.2)[cl] + .04 * age + rnorm(n)
  f <- suppressWarnings(fit_mixture(U, n_classes = 3, measurement = "binary",
                                    n_init = 5, random_state = 1))
  list(U = U, age = age, x2 = x2, y = y,
       yc = cut(y, c(-Inf, 1.3, 2, Inf), labels = FALSE), fit = f)
}

# Every SE unchanged, or (a slope of the rescaled covariate) divided by `sc`.
expect_unit_free <- function(s1, s2, sc, tol = 1e-3) {
  expect_equal(length(s1), length(s2))
  expect_true(all(s1 > 0 & is.finite(s1)))
  rel <- pmin(abs(s2 - s1), abs(s2 * sc - s1)) / s1
  expect_lt(max(rel), tol)
}

test_that("one-step class-regression SEs do not depend on a covariate's units", {
  d <- units_fixture()
  se_at <- function(sc, se) {
    m <- suppressWarnings(fit_mixture(d$U, n_classes = 3, measurement = "binary",
           predictors = data.frame(age = d$age * sc, x2 = d$x2), n_steps = 1,
           n_init = 5, random_state = 1, se = se))
    sqrt(diag(vcov(m)))
  }
  for (se in c("corrected", "robust")) {
    s1 <- se_at(1, se)
    expect_unit_free(s1, se_at(100, se), 100)
    expect_unit_free(s1, se_at(1e4, se), 1e4)
  }
})

test_that("two- and three-step class-regression SEs do not depend on units", {
  d <- units_fixture()
  p <- function(sc) data.frame(age = d$age * sc, x2 = d$x2)
  two <- function(sc) sqrt(diag(vcov(suppressWarnings(fit_mixture(d$U,
           n_classes = 3, measurement = "binary", predictors = p(sc),
           n_steps = 2, n_init = 5, random_state = 1)))))
  expect_unit_free(two(1), two(100), 100)
  for (corr in c("ML", "BCH")) {
    three <- function(sc) sqrt(diag(vcov(suppressWarnings(suppressMessages(
               add_covariates(d$fit, p(sc), correction = corr))))))
    expect_unit_free(three(1), three(100), 100)
  }
})

test_that("a distal outcome's contrasts do not depend on its covariate's units", {
  d <- units_fixture()
  con <- function(sc, y, ...) outcome_contrasts(suppressWarnings(suppressMessages(
    add_outcome(d$fit, y, covariates = data.frame(age = d$age * sc), ...))))$se
  args <- list(
    list(d$y, correction = "BCH", se = "robust"),
    list(d$y, correction = "BCH", se = "robust", slopes = "class_specific"),
    list(d$y, correction = "ML"),
    list(factor(d$yc), correction = "BCH", se = "robust"))
  for (a in args) {
    s1 <- do.call(con, c(list(1), a))
    expect_unit_free(s1, do.call(con, c(list(100), a)), 100)
  }
})

test_that("a categorical distal's estimates do not depend on its covariate's units", {
  # The Newton fit's safeguards were fixed sizes in the slope's units: at x100
  # it ran to the +/-15 bound and stopped there.
  d <- units_fixture()
  b <- lapply(c(1, 100), function(sc) {
    o <- suppressWarnings(suppressMessages(add_outcome(d$fit, factor(d$yc),
           covariates = data.frame(age = d$age * sc), correction = "BCH")))
    mixtureEM:::.distal_submodel(o$sm, "distal_pooled")$parameters$beta_pooled
  })
  b[[2]][, 4] <- b[[2]][, 4] * 100
  expect_lt(max(abs(b[[1]] - b[[2]])), 1e-5)
})

test_that("the joint step 3's SEs do not depend on a predictor's units", {
  d <- units_fixture()
  se_at <- function(sc) {
    o <- suppressMessages(add_outcome(d$fit, d$y,
           predictors = data.frame(age = d$age * sc, x2 = d$x2),
           correction = "BCH", se = "robust"))
    sqrt(diag(o$sm$parameters$vcov_joint))
  }
  expect_unit_free(se_at(1), se_at(100), 100)
})
