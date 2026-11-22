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
  g <- rep(1:2, length.out = nrow(X))
  expect_error(fit_mixture(X, n_classes = 2, measurement = "binary", group = g,
                           group_effects = "both", n_steps = 1,
                           residual_associations = c("u1", "u2"),
                           group_invariant_params = "means"),
               "takes \"probabilities\"")
  # Constraint rows: a linked item's marginal is not a parameter of the model.
  expect_error(fit_mixture(X, n_classes = 2, measurement = "binary",
                           residual_associations = c("u1", "u2"),
                           constraints = data.frame(parameter = "probability",
                                                    item = "u1", class = 1,
                                                    value = .5)),
               "binary item in no pair")
  expect_error(fit_mixture(X, n_classes = 2, measurement = "binary",
                           residual_associations = c("u1", "u2"),
                           constraints = data.frame(parameter = "association",
                                                    item = "u3 with u4", class = 1,
                                                    value = 0)),
               "not among the freed pairs")
  # A mixed model: the pairs stay inside one categorical block.
  Y <- cbind(X, y1 = rnorm(nrow(X)))
  expect_error(fit_mixture(Y, n_classes = 2,
                           measurement = list(binary = paste0("u", 1:6),
                                              continuous = "y1"),
                           residual_associations = c("u1", "y1")),
               "inside one categorical block")
  expect_error(fit_mixture(Y, n_classes = 2,
                           measurement = list(binary = paste0("u", 1:6),
                                              continuous = "y1"),
                           residual_associations = c("u1", "u2"), group = g),
               "`group` with a mixed `measurement`")
})

test_that("constraint rows: Hagenaars's (1988) local dependence model", {
  # Hagenaars (1988, Table 4, model b): two dichotomous latent variables Y and
  # Z as four classes (1,1), (1,2), (2,1), (2,2); A and C depend on Y only, B
  # and D on Z only, and A and B share one association. His Table 4 data.
  cnt <- c(193, 44, 26, 34, 103, 77, 15, 58, 58, 16, 32, 48, 84, 54, 60, 283)
  g16 <- as.matrix(expand.grid(D = 0:1, C = 0:1, B = 0:1, A = 0:1))[, 4:1]
  X <- g16[rep(seq_len(16), cnt), ]
  colnames(X) <- paste0("u", 1:4)
  tie <- function(item, sets) do.call(rbind, lapply(seq_along(sets), function(s)
    data.frame(parameter = "probability", item = item, class = sets[[s]],
               label = paste0(item, ".", s))))
  y <- list(c(1, 2), c(3, 4)); z <- list(c(1, 3), c(2, 4))
  cn <- rbind(tie("u1", y), tie("u3", y), tie("u2", z), tie("u4", z))
  f <- fit_mixture(X, n_classes = 4, measurement = "binary",
                   residual_associations = "u1 with u2", constraints = cn,
                   n_init = 5, n_cores = 1, random_state = 1,
                   bayes_constants = plain)
  expect_equal(f$metrics$ll, -2905.50968, tolerance = 1e-3, scale = 1)
  expect_equal(f$metrics$n_params, 12)
  expect_equal(f$residual_associations$table$estimate[1], 1.0096,
               tolerance = 1e-3, scale = 1)
  expect_equal(sort(f$weights), sort(c(.4065, .1467, .0809, .3660)),
               tolerance = 1e-3, scale = 1)
  me <- suppressMessages(measurement_estimates(f))
  # A tied lone item has one probability over its tied classes.
  p3 <- me$estimate[me$item == "u3"]
  expect_equal(p3[1], p3[2]); expect_equal(p3[3], p3[4])
  expect_identical(me$constrained[me$item == "u4"], c("u4.1", "u4.2", "u4.1", "u4.2"))
})

test_that("constraint rows: fixed and tied associations, a fixed lone item", {
  X <- ra_binary(800, seed = 6)
  cn <- data.frame(parameter = c("association", "probability"),
                   item = c("u4 with u3", "u6"), class = c(2, 1),
                   value = c(0, .3))
  f <- fit_mixture(X, n_classes = 2, measurement = "binary",
                   residual_associations = list(c("u1", "u2"), c("u3", "u4")),
                   associations_equal = FALSE, constraints = cn, n_init = 3,
                   n_cores = 1, random_state = 1, bayes_constants = plain)
  at <- f$residual_associations$table
  expect_equal(at$estimate[at$pair == "u3 with u4" & at$class == 2], 0)
  me <- suppressMessages(measurement_estimates(f))
  expect_equal(me$estimate[me$item == "u6" & me$class == 1], .3, tolerance = 1e-10)
  expect_equal(f$metrics$n_params, 1 + 12 + 4 - 2)
  # Two pairs held to one association.
  t2 <- data.frame(parameter = "association", item = c("u1 with u2", "u3 with u4"),
                   class = 1, label = "a")
  f2 <- fit_mixture(X, n_classes = 2, measurement = "binary",
                    residual_associations = list(c("u1", "u2"), c("u3", "u4")),
                    constraints = t2, n_init = 3, n_cores = 1, random_state = 1,
                    bayes_constants = plain)
  a2 <- f2$residual_associations$table$estimate
  expect_equal(a2[1], a2[length(a2)])
  expect_equal(f2$metrics$n_params, 1 + 12 + 1)
})

test_that("groups: configural = each group alone, invariant = groups on the sizes only", {
  X <- rbind(ra_binary(500, seed = 7), ra_binary(500, seed = 8))
  g <- rep(1:2, each = 500)
  conf <- fit_mixture(X, n_classes = 2, measurement = "binary",
                      residual_associations = c("u1", "u2"), group = g,
                      group_effects = "both", n_steps = 1, n_init = 5,
                      n_cores = 1, random_state = 1, bayes_constants = plain)
  alone <- vapply(1:2, function(k) fit_mixture(
    X[g == k, ], n_classes = 2, measurement = "binary",
    residual_associations = c("u1", "u2"), n_init = 5, n_cores = 1,
    random_state = 1, bayes_constants = plain)$metrics$ll, 0)
  expect_equal(conf$metrics$ll, sum(alone), tolerance = 1e-5, scale = 1)
  expect_equal(conf$metrics$n_params, 2 * 14)
  inv <- fit_mixture(X, n_classes = 2, measurement = "binary",
                     residual_associations = c("u1", "u2"), group = g,
                     group_effects = "both", n_steps = 1,
                     group_invariant_params = c("probabilities", "associations"),
                     n_init = 5, n_cores = 1, random_state = 1,
                     bayes_constants = plain)
  prev <- fit_mixture(X, n_classes = 2, measurement = "binary",
                      residual_associations = c("u1", "u2"), group = g,
                      group_effects = "prevalence", n_steps = 1, n_init = 5,
                      n_cores = 1, random_state = 1, bayes_constants = plain)
  expect_equal(inv$metrics$ll, prev$metrics$ll, tolerance = 1e-5, scale = 1)
  expect_equal(inv$metrics$n_params, prev$metrics$n_params)
})

test_that("mixed measurement: a linked categorical block beside continuous items", {
  X <- ra_binary(600, seed = 9)
  set.seed(9)
  Y <- cbind(X, y1 = rnorm(600, 2 * X[, 3]), y2 = rnorm(600))
  meas <- list(binary = paste0("u", 1:6), continuous = c("y1", "y2"))
  f <- fit_mixture(Y, n_classes = 2, measurement = meas,
                   residual_associations = c("u1", "u2"), n_init = 3,
                   n_cores = 1, random_state = 1, bayes_constants = plain)
  # 1 class logit, 12 + 1 categorical, 2 x 2 means and 2 variances shared
  # by the classes (the default); freed by class, 2 x 2 variances.
  expect_equal(f$metrics$n_params, 1 + 13 + 6)
  free <- fit_mixture(Y, n_classes = 2, measurement = meas,
                      residual_associations = c("u1", "u2"),
                      variances_equal = FALSE, n_init = 3, n_cores = 1,
                      random_state = 1, bayes_constants = plain)
  expect_equal(free$metrics$n_params, 1 + 13 + 8)
  expect_equal(nrow(f$residual_associations$table), 2)
  # The categorical block's likelihood is the emission's own.
  cat_mm <- Filter(mixtureEM:::.is_cat_assoc, f$mm$models)[[1]]
  expect_s3_class(cat_mm, "cat_assoc")
})

test_that("bootstrap residuals and the BLRT refit the pairs", {
  X <- ra_binary(300, seed = 11)[, 1:4]
  f <- fit_mixture(X, n_classes = 2, measurement = "binary",
                   residual_associations = c("u1", "u2"), n_init = 2,
                   n_cores = 1, random_state = 1, bayes_constants = plain)
  # Each replicate is refitted with the pair and scored from its joint table,
  # so the modelled pair's residual stays near zero in every one of them.
  set.seed(1)
  b <- bivariate_residuals(f, n_reps = 3, n_init_boot = 2, n_cores = 1)
  p <- attr(b, "p")
  expect_true(all(p[lower.tri(p)] >= 0 & p[lower.tri(p)] <= 1))
  expect_lt(unclass(b)["u2", "u1"], 1e-3)
  # blrt() from the fit is the specification form, draw for draw.
  set.seed(2)
  r1 <- suppressWarnings(blrt(from_fit = f, k_small = 1, k_large = 2,
                              n_reps = 2, n_init_base = 2, n_init_boot = 2,
                              n_cores = 1, verbose = FALSE, sequential = FALSE))
  set.seed(2)
  r2 <- suppressWarnings(blrt(X, k_small = 1, k_large = 2, measurement = "binary",
                              residual_associations = c("u1", "u2"),
                              bayes_constants = plain, n_reps = 2,
                              n_init_base = 2, n_init_boot = 2, n_cores = 1,
                              verbose = FALSE, sequential = FALSE))
  expect_equal(r1$obs_diff, r2$obs_diff)
  expect_equal(r1$null_dist, r2$null_dist)
  # A constraint row names a class: refused, as for every family.
  fc <- fit_mixture(X, n_classes = 2, measurement = "binary",
                    residual_associations = c("u1", "u2"), n_init = 2,
                    constraints = data.frame(parameter = "association",
                                             item = "u1 with u2", class = 1,
                                             value = 0),
                    n_cores = 1, random_state = 1)
  expect_error(blrt(from_fit = fc, k_small = 1, k_large = 2, n_reps = 2,
                    verbose = FALSE), "constraint table")
})
