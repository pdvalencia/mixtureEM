# Post-fit methods across the model families: class_sizes(), vcov() and
# confint() for latent transition and joint models, wald_test() and
# derived_estimates() on item parameters, blrt(from_fit = ) for a latent class
# model, and vlmr_test() given one fit.

.pf_lta_data <- function() {
  set.seed(11)
  n  <- 400; x <- rnorm(n)
  s1 <- rbinom(n, 1, 0.5) + 1
  s2 <- ifelse(runif(n) < plogis(-1 + x), 3 - s1, s1)
  pr <- c(0.15, 0.85)
  y  <- cbind(sapply(1:4, function(j) rbinom(n, 1, pr[s1])),
              sapply(1:4, function(j) rbinom(n, 1, pr[s2])))
  colnames(y) <- paste0("y", rep(1:4, 2), "t", rep(1:2, each = 4))
  list(y = y, x = data.frame(x = x))
}

test_that("class_sizes() reports an LTA's statuses occasion by occasion", {
  d <- .pf_lta_data()
  f <- suppressWarnings(fit_lta(d$y, measurement = "binary", n_statuses = 2, times = 2, n_init = 3,
                                random_state = 1))
  cs <- class_sizes(f)
  expect_equal(names(cs), c("occasion", "status", "proportion", "n_expected",
                            "n_modal"))
  P <- status_prevalences(f)
  expect_equal(matrix(cs$proportion, 2, byrow = TRUE), unname(P),
               ignore_attr = TRUE)
  expect_equal(tapply(cs$n_modal, cs$occasion, sum), c(T1 = 400, T2 = 400),
               ignore_attr = TRUE)
  expect_equal(sum(cs$n_expected), 800)
})

test_that("vcov(), confint() and wald_test() read an LTA's covariate coefficients", {
  d <- .pf_lta_data()
  f <- suppressWarnings(fit_lta(d$y, measurement = "binary", n_statuses = 2, times = 2,
                                predictors_initial = d$x,
                                predictors_transition = d$x, n_init = 3,
                                random_state = 1))
  V  <- vcov(f)
  ci <- confint(f)
  expect_equal(rownames(V), ci$parameter)
  expect_true("Transition to Status 1:x" %in% ci$parameter)
  expect_equal(sqrt(diag(V)), stats::setNames(ci$se, ci$parameter))
  expect_equal(ci$OR, exp(ci$estimate))
  i <- match("Transition to Status 1:x", ci$parameter)
  w <- wald_test(f, list(c("Transition to Status 1:x" = 1)))
  expect_equal(w$Wald_Chi2, (ci$estimate[i] / ci$se[i])^2, tolerance = 1e-10)
  expect_identical(nrow(confint(f, parm = "Initial Status 1:x")), 1L)

  f0 <- suppressWarnings(fit_lta(d$y, measurement = "binary", n_statuses = 2, times = 2, n_init = 3,
                                 random_state = 1))
  expect_error(vcov(f0), "no class predictors.*measurement_estimates")
})

test_that("a joint model's class sizes, vcov() and confint() come from its own tables", {
  d <- .pf_lta_data()
  j <- suppressWarnings(fit_joint_classes(d$y[, 1:4], d$y[, 5:8], n_init = 3,
                                          random_state = 1))
  cs <- class_sizes(j)
  expect_equal(cs$proportion[cs$variable == "x"], unname(rowSums(j$joint)))
  expect_equal(cs$proportion[cs$variable == "y"], unname(colSums(j$joint)))
  a <- joint_coefficients(j)
  expect_equal(unname(sqrt(diag(vcov(j)))), a$se, tolerance = 1e-10)
  expect_equal(confint(j)$estimate, a$estimate)
})

test_that("wald_test() and derived_estimates() test item parameters", {
  set.seed(2)
  X <- rbind(matrix(rnorm(600, 0), 150), matrix(rnorm(600, 2), 150))
  X[, 4] <- rnorm(300)
  colnames(X) <- paste0("y", 1:4)
  m  <- fit_mixture(X, n_classes = 2, measurement = "continuous", n_init = 3,
                    random_state = 1)
  me <- measurement_estimates(m)
  V  <- attr(me, "vcov")
  i  <- which(me$parameter == "mean" & me$item == "y4")
  d  <- me$estimate[i[1]] - me$estimate[i[2]]
  vd <- V[i[1], i[1]] + V[i[2], i[2]] - 2 * V[i[1], i[2]]
  w  <- wald_test(m, list(c("mean[y4, 1]", "mean[y4, 2]")))
  expect_equal(w$Wald_Chi2, d^2 / vd, tolerance = 1e-10)
  expect_identical(w$Method, "Sandwich (robust)")
  de <- derived_estimates(m, diff = c("mean[y4, 1]" = 1, "mean[y4, 2]" = -1))
  expect_equal(de$estimate, d)
  expect_equal(de$se, sqrt(vd), tolerance = 1e-10)

  # A binary item: the same equality on the logit scale, by the delta method.
  set.seed(3)
  B <- rbind(matrix(rbinom(800, 1, 0.8), 200), matrix(rbinom(800, 1, 0.25), 200))
  b  <- fit_mixture(B, n_classes = 2, measurement = "binary", n_init = 3,
                    random_state = 1)
  me <- measurement_estimates(b, se = "hessian")
  V  <- attr(me, "vcov")
  i  <- which(me$parameter == "probability" & me$item == me$item[1])
  p  <- me$estimate[i]
  g  <- c(1, -1) / (p * (1 - p))
  hand <- diff(rev(stats::qlogis(p)))^2 / drop(t(g) %*% V[i, i] %*% g)
  lab  <- sprintf("logit[%s, %d]", me$item[1], 1:2)
  expect_equal(wald_test(b, list(lab), se = "hessian")$Wald_Chi2, hand,
               tolerance = 1e-10)
  expect_error(wald_test(b, list(c("logit[nope, 1]", lab[1]))),
               "Unknown parameter label")
})

test_that("vlmr_test() given one fit says it needs two", {
  set.seed(4)
  X <- matrix(rnorm(200), 100)
  m <- fit_mixture(X, n_classes = 2, measurement = "continuous", n_init = 2,
                   random_state = 1)
  expect_error(vlmr_test(m), "compares two fits")
})

test_that("blrt(from_fit = ) on a latent class model equals the spelled-out call", {
  set.seed(5)
  B  <- rbind(matrix(rbinom(600, 1, 0.8), 150), matrix(rbinom(600, 1, 0.2), 150))
  f2 <- fit_mixture(B, n_classes = 2, measurement = "binary", n_init = 3,
                    random_state = 1)
  set.seed(9)
  r1 <- suppressWarnings(blrt(from_fit = f2, k_small = 1, k_large = 2,
                              n_reps = 4, n_init_base = 3, n_init_boot = 2,
                              n_cores = 1, verbose = FALSE, sequential = FALSE))
  set.seed(9)
  r2 <- suppressWarnings(blrt(B, 1, 2, "binary", n_reps = 4, n_init_base = 3,
                              n_init_boot = 2, n_cores = 1, verbose = FALSE,
                              sequential = FALSE))
  expect_equal(r1$obs_diff, r2$obs_diff)
  expect_equal(r1$null_dist, r2$null_dist)
  expect_equal(r1$p_value, r2$p_value)
})

test_that("blrt(from_fit = ) rebuilds a mixed model's column blocks", {
  set.seed(6)
  z  <- sample.int(2, 200, TRUE)
  XB <- cbind(sapply(1:3, function(j) rbinom(200, 1, c(0.2, 0.8)[z])),
              sapply(1:3, function(j) rpois(200, c(1, 3)[z])))
  colnames(XB) <- c(paste0("b", 1:3), paste0("c", 1:3))
  spec <- list(binary = 1:3, count = 4:6)
  fm <- fit_mixture(XB, n_classes = 2, measurement = spec, n_init = 3,
                    random_state = 1)
  set.seed(9)
  r1 <- suppressWarnings(blrt(from_fit = fm, k_small = 1, k_large = 2,
                              n_reps = 3, n_init_base = 3, n_init_boot = 2,
                              n_cores = 1, verbose = FALSE, sequential = FALSE))
  set.seed(9)
  r2 <- suppressWarnings(blrt(XB, 1, 2, spec, n_reps = 3, n_init_base = 3,
                              n_init_boot = 2, n_cores = 1, verbose = FALSE,
                              sequential = FALSE))
  expect_equal(r1$null_dist, r2$null_dist)
})

test_that("a zero-inflated count model's item parameters keep the item names", {
  set.seed(8)
  z <- sample.int(2, 300, TRUE)
  X <- sapply(1:3, function(j) ifelse(runif(300) < 0.3, 0L,
                                      rpois(300, c(1, 4)[z])))
  colnames(X) <- c("visits", "calls", "texts")
  f  <- fit_mixture(X, n_classes = 2, measurement = "zip", n_init = 3,
                    random_state = 1)
  me <- measurement_estimates(f)
  expect_setequal(unique(me$item[me$parameter == "rate"]), colnames(X))
  expect_true(is.finite(wald_test(f, list(c("log_rate[visits, 1]",
                                            "log_rate[visits, 2]")))$Wald_Chi2))
})
