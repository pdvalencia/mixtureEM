# fit_mixture(residual_associations =): categorical items that stay associated
# within a class (R/categorical_associations.R).

plain <- list(categorical = 0, latent = 0)

ra_binary <- function(n = 600, seed = 1) {
  set.seed(seed)
  cl <- sample(2, n, TRUE, c(.6, .4))
  p  <- c(.2, .8)[cl]
  u1 <- rbinom(n, 1, p)
  # u2 leans on u1 inside each class
  u2 <- rbinom(n, 1, plogis(qlogis(p) + 1.2 * u1 - .6))
  X  <- cbind(u1, u2, sapply(1:4, function(j) rbinom(n, 1, p)))
  colnames(X) <- paste0("u", 1:6)
  X
}

test_that("one class: a binary pair's association is the table's log odds ratio", {
  X <- ra_binary()
  f <- fit_mixture(X, n_classes = 1, measurement = "binary",
                   residual_associations = c("u1", "u2"), n_init = 1,
                   n_cores = 1, bayes_constants = plain)
  tb <- table(X[, 1], X[, 2])
  lor <- log(tb[1, 1] * tb[2, 2] / (tb[1, 2] * tb[2, 1]))
  expect_equal(f$residual_associations$table$estimate, lor, tolerance = 1e-6)
  # The saturated pair plus four independent items, in closed form.
  ll <- sum(tb * log(tb / sum(tb))) +
    sum(vapply(3:6, function(j) { m <- mean(X[, j]); sum(dbinom(X[, j], 1, m, log = TRUE)) }, 0))
  expect_equal(f$metrics$ll, ll, tolerance = 1e-6)
  expect_equal(f$metrics$n_params, 7)
})

test_that("one class: an ordinal pair's uniform association is the Poisson loglinear fit", {
  set.seed(2)
  n <- 800
  z <- rnorm(n)
  a <- cut(z + rnorm(n, sd = .8), c(-Inf, -.5, .5, Inf), labels = FALSE)
  b <- cut(z + rnorm(n, sd = .8), c(-Inf, -.3, .7, Inf), labels = FALSE)
  X <- cbind(a = a, b = b, c = sample(3, n, TRUE))
  f <- fit_mixture(X, n_classes = 1, measurement = "ordinal",
                   residual_associations = c("a", "b"), n_init = 1,
                   n_cores = 1, bayes_constants = plain)
  d <- as.data.frame(table(a = factor(a, 1:3), b = factor(b, 1:3)))
  d$sa <- as.numeric(d$a); d$sb <- as.numeric(d$b)
  g <- glm(Freq ~ a + b + I(sa * sb), family = poisson, data = d)
  expect_equal(f$residual_associations$table$estimate,
               unname(coef(g)["I(sa * sb)"]), tolerance = 1e-6)
})

test_that("one class: a nominal pair carries the full table of log odds ratios", {
  set.seed(3)
  n <- 900
  a <- sample(3, n, TRUE)
  b <- ifelse(runif(n) < .4, a, sample(3, n, TRUE))
  X <- cbind(a = a, b = b, c = sample(3, n, TRUE))
  f <- fit_mixture(X, n_classes = 1, measurement = "categorical",
                   residual_associations = "a with b", n_init = 1,
                   n_cores = 1, bayes_constants = plain)
  tb <- table(a, b)
  lor <- c(`2:2` = log(tb[2, 2] * tb[1, 1] / (tb[2, 1] * tb[1, 2])),
           `2:3` = log(tb[2, 3] * tb[1, 1] / (tb[2, 1] * tb[1, 3])),
           `3:2` = log(tb[3, 2] * tb[1, 1] / (tb[3, 1] * tb[1, 2])),
           `3:3` = log(tb[3, 3] * tb[1, 1] / (tb[3, 1] * tb[1, 3])))
  at <- f$residual_associations$table
  expect_equal(at$estimate[match(names(lor), at$cell)], unname(lor), tolerance = 1e-6)
  expect_equal(f$metrics$n_params, 2 + 2 + 2 + 4)
})

test_that("missing items: the reported log-likelihood is the observed-data one", {
  X <- ra_binary(seed = 4)
  X[sample(length(X), 300)] <- NA
  X[rowSums(!is.na(X)) == 0, 3] <- 1
  f <- fit_mixture(X, n_classes = 2, measurement = "binary",
                   residual_associations = list(c("u1", "u2"), c("u2", "u3")),
                   n_init = 3, n_cores = 1, random_state = 1)
  ms <- f$mm
  ns <- asNamespace("mixtureEM")
  ip <- ns$.ca_item_probs(ms)
  P  <- exp(ms$parameters$logp[[ms$item_comp[1]]])
  cm <- ms$comps[[ms$item_comp[1]]]
  case <- vapply(seq_len(nrow(X)), function(i) {
    x <- X[i, ]
    sum(f$weights * vapply(1:2, function(k) {
      ok <- rep(TRUE, cm$ncell)
      for (m in 1:3) if (!is.na(x[m])) ok <- ok & cm$grid[, m] == x[m] + 1
      pr <- sum(P[k, ok])
      for (j in 4:6) if (!is.na(x[j])) pr <- pr * ip[[j]][k, x[j] + 1]
      pr
    }, 0))
  }, 0)
  expect_equal(f$metrics$ll, sum(log(case)), tolerance = 1e-8)
})

test_that("class-specific associations: one per class, reported by class", {
  X <- ra_binary(seed = 5)
  f <- fit_mixture(X, n_classes = 2, measurement = "binary",
                   residual_associations = c("u1", "u2"),
                   associations_equal = FALSE, n_init = 3, n_cores = 1,
                   random_state = 1)
  expect_equal(f$metrics$n_params, 2 * 6 + 1 + 2)
  expect_equal(nrow(f$residual_associations$table), 2)
  expect_output(print(f), "by class")
})

test_that("standard errors, printout, residuals and simulation", {
  X <- ra_binary(seed = 6)
  f <- fit_mixture(X, n_classes = 2, measurement = "binary",
                   residual_associations = c("u1", "u2"), n_init = 3,
                   n_cores = 1, random_state = 1)
  me <- suppressMessages(measurement_estimates(f, se = "hessian"))
  a  <- me[me$parameter == "association", ]
  expect_equal(nrow(a), 2)
  expect_true(all(is.finite(a$se) & a$se > 0))
  expect_output(print(f), "Residual associations")
  b <- bivariate_residuals(f)
  expect_output(print(b), "Modelled pairs: u1-u2")
  s <- simulate(f, nsim = 1, seed = 1)
  expect_equal(dim(as.matrix(s[[1]] %||% s)), dim(X))
})

test_that("the categorical residuals name the pair to free", {
  X <- ra_binary(seed = 7)
  f <- fit_mixture(X, n_classes = 2, measurement = "binary", n_init = 3,
                   n_cores = 1, random_state = 1)
  expect_output(print(bivariate_residuals(f)),
                'residual_associations = c\\("u1", "u2"\\)')
})

test_that("stepwise routes carry step one's uncertainty", {
  X <- ra_binary(800, seed = 4)
  X[sample(length(X), 300)] <- NA
  f <- fit_mixture(X, n_classes = 2, measurement = "binary",
                   residual_associations = c("u1", "u2"), n_init = 5,
                   n_cores = 1, random_state = 1, bayes_constants = plain)
  # The packed step-one vector is the model's free parameters and unpacks to
  # the same likelihood.
  th <- mixtureEM:::.step1_pack(f)
  expect_length(th, f$metrics$n_params)
  expect_equal(sum(mixtureEM:::.step1_ll_case(f, as.matrix(f$data), th)),
               f$metrics$ll, tolerance = 1e-8)
  set.seed(5)
  x <- data.frame(x = rnorm(nrow(X)))
  rob <- suppressMessages(add_covariates(f, predictors = x, se = "robust"))
  expect_no_warning(cor <- suppressMessages(
    add_covariates(f, predictors = x, se = "corrected")))
  expect_match(cor$sm$parameters$V_method, "Bakk-Oberski-Vermunt corrected")
  # The step-one term is a covariance added to the step-3 sandwich.
  expect_true(all(diag(cor$sm$parameters$V_robust) >=
                    diag(rob$sm$parameters$V_robust) - 1e-12))
  expect_no_warning(j <- suppressMessages(
    add_outcome(f, outcome = rnorm(nrow(X)), predictors = x, correction = "ML",
                se = "corrected")))
  expect_match(j$sm$parameters$V_method, "Bakk-Oberski-Vermunt corrected")
})

test_that("what is not available is refused by name", {
  X <- ra_binary()
  expect_error(fit_mixture(X, n_classes = 2, measurement = "binary",
                           associations_equal = FALSE),
               "name them with `residual_associations`")
  expect_error(fit_mixture(X * 1.5, n_classes = 2, measurement = "continuous",
                           residual_associations = c("u1", "u2")),
               "links categorical items")
  expect_error(fit_mixture(X, n_classes = 2, measurement = "binary",
                           group = rep(1:2, length.out = nrow(X)),
                           residual_associations = c("u1", "u2")),
               "not available yet together with `group`")
})
