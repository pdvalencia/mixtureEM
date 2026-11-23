# mediation_effects(exposure = ): the class as the mediator, x -> C -> Y.

cm_fixture <- function(n = 500, seed = 31) {
  set.seed(seed)
  x  <- rbinom(n, 1, .5)
  w  <- rnorm(n)
  cl <- 1 + rbinom(n, 1, plogis(-.4 + 1.2 * x + .5 * w))
  U  <- sapply(1:6, function(j) rbinom(n, 1, c(.85, .15)[cl]))
  y  <- c(0, 1)[cl] + c(.3, -.2)[cl] * x + .4 * w + rnorm(n)
  d  <- rbinom(n, 1, plogis(c(-.5, .6)[cl] + c(.8, -.3)[cl] * x))
  f <- suppressWarnings(fit_mixture(U, n_classes = 2, measurement = "binary",
                                    n_init = 5, random_state = 1))
  list(fit = f, x = x, w = w, y = y, d = d)
}

softmax_rows <- function(eta) { e <- exp(eta - apply(eta, 1, max)); e / rowSums(e) }

test_that("the class-as-mediator effects are the counterfactual contrasts", {
  d <- cm_fixture()
  o <- suppressMessages(add_outcome(d$fit, d$y, predictors = data.frame(x = d$x),
         covariates = data.frame(x = d$x, w = d$w), slopes = "x", correction = "ML"))
  e <- mediation_effects(o, exposure = "x")
  expect_equal(attr(e, "values"), c(0, 1))
  # by hand from the fitted coefficients, w at its mean
  B  <- o$sm$models$predictor$parameters$beta            # K x (Int, x)
  th <- as.vector(o$sm$models$distal$parameters$beta_pooled)  # c_k (2), w, x slope per class (2)
  wb <- mean(d$w)
  P  <- function(x) softmax_rows(cbind(1, x) %*% t(B))
  Ey <- function(x) th[1:2] + th[3] * wb + th[4:5] * x
  Q  <- function(a, b) sum(P(b) * Ey(a))
  hand <- c(TE = Q(1, 1) - Q(0, 0), PNDE = Q(1, 0) - Q(0, 0), TNIE = Q(1, 1) - Q(1, 0),
            TNDE = Q(1, 1) - Q(0, 1), PNIE = Q(0, 1) - Q(0, 0))
  expect_equal(setNames(e$estimate, e$effect), hand, tolerance = 1e-10)
  expect_true(all(is.finite(e$se) & e$se > 0))
  expect_output(print(e), "Effects of x through class membership")
})

test_that("averaged over the sample, a binary outcome's effects match by hand", {
  d <- cm_fixture()
  o <- suppressMessages(add_outcome(d$fit, factor(d$d),
         predictors = data.frame(x = d$x, w = d$w), covariates = data.frame(x = d$x),
         slopes = "class_specific", outcome_type = "categorical", correction = "ML"))
  e <- mediation_effects(o, exposure = "x", covariates_at = "average")
  B  <- o$sm$models$predictor$parameters$beta            # K x (Int, x, w)
  bd <- o$sm$models$distal$parameters$betas              # K x 1 x (Int, x)
  P  <- function(x) softmax_rows(cbind(1, x, d$w) %*% t(B))
  Pd <- function(x) sapply(1:2, function(k) plogis(bd[k, 1, 1] + bd[k, 1, 2] * x))
  Q  <- function(a, b) mean(rowSums(P(b) * matrix(Pd(a), length(d$w), 2, byrow = TRUE)))
  hand <- c(TE = Q(1, 1) - Q(0, 0), PNDE = Q(1, 0) - Q(0, 0), TNIE = Q(1, 1) - Q(1, 0),
            TNDE = Q(1, 1) - Q(0, 1), PNIE = Q(0, 1) - Q(0, 0))
  expect_equal(setNames(e$estimate, e$effect), hand, tolerance = 1e-10)
  expect_equal(unique(e$outcome), "outcome = 2")
  r <- mediation_effects(o, exposure = "x", scale = "ratio")
  expect_equal(r$estimate[r$effect == "TE"],
               r$estimate[r$effect == "PNDE"] * r$estimate[r$effect == "TNIE"])
})

test_that("exposure refuses what it cannot decompose", {
  d <- cm_fixture(n = 300)
  o <- suppressMessages(add_outcome(d$fit, d$y, covariates = data.frame(x = d$x),
                                    correction = "ML"))
  expect_error(mediation_effects(o, exposure = "x"), "not a predictor of class membership")
  o2 <- suppressMessages(add_outcome(d$fit, d$y, predictors = data.frame(x = d$x),
          covariates = data.frame(x = d$x), slopes = "class_specific", correction = "ML"))
  expect_error(mediation_effects(o2, exposure = "x", values = 1), "two numbers")
  m <- suppressMessages(add_outcome(d$fit, d$y, mediators = d$w))
  expect_error(mediation_effects(m, exposure = "x"), "mediator of its own")
})
