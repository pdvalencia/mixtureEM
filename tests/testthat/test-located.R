# fit_mixture(located = TRUE): located (ordered) latent classes, and
# types_or_continuum() (R/located.R).

plain <- list(categorical = 0, latent = 0, variances = 0)

loc_bin <- function(n = 300, seed = 1, miss = 0) {
  set.seed(seed)
  g <- c(-1, 0, 1)[sample(3, n, TRUE, c(.3, .4, .3))]
  a <- c(-1, -.5, 0, .5, 1); b <- c(2, 1.5, 2.5, 1.8, 2.2)
  X <- sapply(1:5, function(j) rbinom(n, 1, plogis(a[j] + b[j] * g)))
  if (miss > 0) X[cbind(sample(n, n * miss, TRUE), sample(2:5, n * miss, TRUE))] <- NA
  colnames(X) <- paste0("y", 1:5)
  as.data.frame(X)
}

# Observed-data log-likelihood straight from the reported coefficients.
loc_brute_ll <- function(f, X) {
  g  <- f$mm$parameters$class_scores[, 1]
  ct <- .loc_coef_table(f$mm)
  a  <- ct$estimate[ct$parameter == "intercept"]
  b  <- ct$estimate[ct$parameter == "slope"]
  X  <- as.matrix(X)
  L  <- sapply(seq_along(g), function(k) {
    p <- plogis(outer(rep(1, nrow(X)), a + b * g[k]))
    log(f$weights[k]) + rowSums(ifelse(is.na(X), 0, X * log(p) + (1 - X) * log(1 - p)))
  })
  sum(log(rowSums(exp(L))))
}

test_that("a binary located fit is the model it says it is", {
  X <- loc_bin(miss = 0.1)
  f <- fit_mixture(X, n_classes = 3, measurement = "binary", located = TRUE,
                   bayes_constants = plain, n_init = 4, random_state = 1, n_cores = 1)
  expect_s3_class(f$mm, "located")
  expect_equal(f$metrics$n_params, 2 * 5 + 2)
  expect_equal(f$metrics$ll, loc_brute_ll(f, X), tolerance = 1e-8)
  expect_equal(f$mm$parameters$class_scores[, 1], c(-1, 0, 1))
  # Classes keep their score order, and the derived P(1) follow the slopes.
  P <- f$mm$parameters$pis
  expect_true(all(apply(P, 2, function(p) all(diff(p) > 0))))
})

test_that("the located fit is nested in the unrestricted one, and two classes are the same model", {
  X <- loc_bin(seed = 2)
  u <- fit_mixture(X, n_classes = 3, measurement = "binary", n_init = 6,
                   random_state = 1, n_cores = 1, bayes_constants = plain)
  toc <- types_or_continuum(u, n_init = 6)
  expect_s3_class(toc, "types_or_continuum")
  expect_equal(toc$df, 15 + 2 - 12)
  expect_gte(toc$lr, -1e-6)
  expect_output(print(toc), "TYPES OR A CONTINUUM")
  u2 <- fit_mixture(X, n_classes = 2, measurement = "binary", n_init = 6,
                    random_state = 1, n_cores = 1, bayes_constants = plain)
  t2 <- types_or_continuum(u2, n_init = 6)
  expect_equal(t2$df, 0)
  expect_equal(t2$table$LL[1], t2$table$LL[2], tolerance = 1e-6)
  expect_match(t2$verdict, "same model")
})

test_that("constraint rows tie slopes and fix intercepts", {
  X <- loc_bin(seed = 3)
  cons <- rbind(data.frame(parameter = "slope", item = paste0("y", 1:5), label = "s", value = NA),
                data.frame(parameter = "intercept", item = "y3", label = NA, value = 0))
  f <- fit_mixture(X, n_classes = 3, measurement = "binary", located = TRUE,
                   constraints = cons, bayes_constants = plain, n_init = 4,
                   random_state = 1, n_cores = 1)
  ct <- .loc_coef_table(f$mm)
  sl <- ct$estimate[ct$parameter == "slope"]
  expect_equal(max(sl) - min(sl), 0)
  expect_equal(ct$estimate[ct$item == "y3" & ct$parameter == "intercept"], 0)
  expect_equal(f$metrics$n_params, 4 + 1 + 2)
  expect_error(fit_mixture(X, n_classes = 3, measurement = "binary", located = TRUE,
                           constraints = data.frame(parameter = "probability", item = "y1",
                                                    value = 0.5), n_init = 1, n_cores = 1),
               "\"intercept\" and \"slope\"")
})

test_that("ordinal, nominal, continuous and mixed items fit, with exact scores", {
  set.seed(4)
  n <- 300
  g <- c(-1, 0, 1)[sample(3, n, TRUE)]
  ord <- sapply(1:2, function(j) {
    e <- cbind(0, .3 + 1.5 * g, .3 + 1.5 * g + (-.2 + 1.5 * g))
    1L + rowSums(runif(n) > t(apply(exp(e) / rowSums(exp(e)), 1, cumsum))[, 1:2])
  })
  X <- data.frame(b1 = rbinom(n, 1, plogis(2 * g)), b2 = rbinom(n, 1, plogis(.5 + 2 * g)),
                  o1 = ord[, 1], o2 = ord[, 2], c1 = rnorm(n, g, .7))
  X$c1[1:20] <- NA
  f <- fit_mixture(X, n_classes = 3, located = TRUE, n_init = 3, random_state = 1,
                   n_cores = 1, measurement = list(binary = c("b1", "b2"),
                   ordinal = c("o1", "o2"), continuous = "c1"))
  expect_equal(f$metrics$n_params, 2 * 2 + 2 * 3 + 3 + 2)
  mm <- f$mm
  Xm <- as.matrix(f$data %||% X)[1:40, ]
  par <- .qn_pack_located(mm)$par
  L <- log_likelihood(mm, Xm) + rep(log(f$weights), each = nrow(Xm))
  R <- exp(L - apply(L, 1, max)); R <- R / rowSums(R)
  S <- .loc_scores(mm, Xm, R)
  cll <- function(p) {
    L <- log_likelihood(.qn_unpack_located(mm, p), Xm) + rep(log(f$weights), each = nrow(Xm))
    apply(L, 1, function(r) max(r) + log(sum(exp(r - max(r)))))
  }
  Sf <- sapply(seq_along(par), function(i) {
    e <- replace(0 * par, i, 1e-5); (cll(par + e) - cll(par - e)) / 2e-5
  })
  expect_lt(max(abs(S - Sf)), 1e-6)
  expect_output(measurement_summary(f), "LOCATED CLASSES")
  expect_null(suppressMessages(absolute_fit(f)))
  # A nominal item: one slope per category.
  Xn <- data.frame(n1 = sample(1:3, n, TRUE), n2 = sample(1:3, n, TRUE), b1 = X$b1)
  fn <- fit_mixture(Xn, n_classes = 3, located = TRUE, n_init = 2, random_state = 1,
                    n_cores = 1, measurement = list(categorical = c("n1", "n2"), binary = "b1"))
  expect_equal(fn$metrics$n_params, 2 * 4 + 2 + 2)
})

test_that("arguments are checked", {
  X <- loc_bin(n = 60)
  expect_error(fit_mixture(X, n_classes = 3, measurement = "binary", class_scores = c(0, 1, 2)),
               "located = TRUE")
  expect_error(fit_mixture(X, n_classes = 3, measurement = "binary", located = TRUE,
                           class_scores = c(0, 1)), "3 numbers")
  expect_error(fit_mixture(X, n_classes = 3, measurement = "binary", located = TRUE,
                           class_scores = c(0, 1, 1)), "differ")
  expect_error(types_or_continuum(fit_mixture(X, n_classes = 2, measurement = "binary",
                                              located = TRUE, n_init = 1, n_cores = 1)),
               "already located")
})

test_that("classes are numbered by score, and estimated scores stay inside the ends", {
  X <- loc_bin(seed = 5)
  a <- fit_mixture(X, n_classes = 3, measurement = "binary", located = TRUE,
                   class_scores = c(1, -1, 0), bayes_constants = plain, n_init = 4,
                   random_state = 1, n_cores = 1)
  b <- fit_mixture(X, n_classes = 3, measurement = "binary", located = TRUE,
                   bayes_constants = plain, n_init = 4, random_state = 1, n_cores = 1)
  expect_equal(a$mm$parameters$class_scores[, 1], c(-1, 0, 1))
  expect_equal(a$metrics$ll, b$metrics$ll, tolerance = 1e-6)
  e <- fit_mixture(X, n_classes = 3, measurement = "binary", located = TRUE,
                   class_scores = "estimated", bayes_constants = plain, n_init = 4,
                   random_state = 1, n_cores = 1)
  g <- e$mm$parameters$class_scores[, 1]
  expect_equal(g[c(1, 3)], c(-1, 1))
  expect_true(g[2] > -1 && g[2] < 1)
  expect_output(measurement_summary(e), "ends fixed, middle estimated")
  expect_output(measurement_summary(b), "Class scores \\(fixed\\)")
  expect_equal(e$metrics$n_params, b$metrics$n_params + 1)
  expect_gte(e$metrics$ll, b$metrics$ll - 1e-6)
  expect_error(fit_mixture(X, n_classes = 2, measurement = "binary", located = TRUE,
                           class_scores = "estimated"), "nothing to estimate")
})

test_that("types_or_continuum() refits a model fitted inside a function", {
  X <- loc_bin(seed = 7)
  by_k <- function(k, dat) fit_mixture(dat, n_classes = k, measurement = "binary",
                                       bayes_constants = plain, n_init = 3,
                                       random_state = 1, n_cores = 1, verbose = FALSE)
  # n_classes = k and dat are gone once by_k() returns; the class count is
  # written in, and the data, still out of reach, get a message that says
  # what to do.
  expect_error(types_or_continuum(by_k(3, X)), "pass it as `located`")
  dat <- X
  tc <- types_or_continuum(by_k(3, dat))
  expect_equal(tc$located$n_components, 3)
})
