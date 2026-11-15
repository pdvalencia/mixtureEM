# holdout_fit() and cross_validate(): scoring cases at fixed estimates.
#
# Three contracts. Scored on its own estimation sample, a model returns its
# own log-likelihood (the same E-step). On complete categorical data the
# pattern statistics equal absolute_fit()'s. cross_validate() equals fitting
# each training set by hand and scoring its fold.

.h_bin <- function(n = 400, seed = 41) {
  set.seed(seed)
  P <- rbind(c(.9, .85, .8, .85, .9), c(.15, .2, .3, .2, .1))
  z <- sample(2, n, TRUE, c(.6, .4))
  X <- t(sapply(z, function(k) rbinom(5, 1, P[k, ])))
  colnames(X) <- paste0("u", 1:5)
  X
}

test_that("scoring the estimation sample returns the fit's own log-likelihood", {
  X <- .h_bin()
  Xm <- X; Xm[sample(length(Xm), 150)] <- NA
  set.seed(5)
  Y <- matrix(rnorm(300 * 3), 300, 3, dimnames = list(NULL, paste0("y", 1:3)))
  Y[1:150, ] <- Y[1:150, ] + 2
  x <- rnorm(400)
  fits <- suppressWarnings(list(
    lca  = fit_mixture(X, n_classes = 2, measurement = "binary", n_init = 5,
                       random_state = 1),
    miss = fit_mixture(Xm, n_classes = 2, measurement = "binary", n_init = 5,
                       random_state = 1),
    lpa  = fit_mixture(Y, n_classes = 2, measurement = "continuous", n_init = 5,
                       random_state = 1),
    pred = fit_mixture(X, n_classes = 2, measurement = "binary",
                       predictors = data.frame(x = x), n_steps = 1, n_init = 5,
                       random_state = 1)))
  nd <- list(lca = X, miss = Xm, lpa = Y, pred = data.frame(X, x = x))
  for (nm in names(fits))
    expect_equal(holdout_fit(fits[[nm]], nd[[nm]])$loglik,
                 as.numeric(logLik(fits[[nm]])), tolerance = 1e-8, label = nm)

  set.seed(23)
  n <- 300; z <- sample(2, n, TRUE)
  y <- outer(c(1, 3)[z] + rnorm(n, 0, .5), rep(1, 4)) + outer(c(.1, .7)[z], 0:3) +
    matrix(rnorm(n * 4, 0, .5), n, 4)
  g <- suppressWarnings(fit_gmm(y, times = 4, n_classes = 2, n_init = 3,
                                random_state = 1, family = "gaussian"))
  expect_equal(holdout_fit(g, y)$loglik, as.numeric(logLik(g)), tolerance = 1e-8)

  set.seed(22)
  L <- matrix(rbinom(200 * 6, 1, 0.5), ncol = 6)
  lta <- suppressWarnings(fit_lta(L, n_statuses = 2, times = 3,
                                  measurement = "binary", n_init = 2,
                                  random_state = 2, standard_errors = FALSE))
  expect_equal(holdout_fit(lta, L)$loglik, as.numeric(logLik(lta)),
               tolerance = 1e-8)
})

test_that("complete-data pattern statistics equal absolute_fit()'s", {
  X <- .h_bin()
  f <- suppressWarnings(fit_mixture(X, n_classes = 2, measurement = "binary",
                                    n_init = 5, random_state = 1))
  h <- holdout_fit(f, X)
  a <- absolute_fit(f)
  expect_equal(h$g2, a$g2, tolerance = 1e-10)
  expect_equal(h$x2, a$x2, tolerance = 1e-10)
  expect_equal(h$cressie_read, a$cressie_read, tolerance = 1e-10)
  expect_equal(h$dissimilarity, a$dissimilarity, tolerance = 1e-10)
})

test_that("held-out cases with missing answers are grouped by what they answered", {
  X <- .h_bin(600)
  half <- rep(1:2, 300)
  f <- suppressWarnings(fit_mixture(X[half == 1, ], n_classes = 2,
                                    measurement = "binary", n_init = 5,
                                    random_state = 1))
  B <- X[half == 2, ]
  B[1:40, 1] <- NA
  B[41, ] <- NA
  h <- holdout_fit(f, B)
  expect_equal(h$n, 299L)
  expect_equal(h$n_dropped, 1L)
  expect_true(is.na(h$ll_case[41]))
  # By hand: the 40 cases missing item 1 against the model's distribution of
  # items 2-5, the rest against all five.
  e <- function(rows) {
    S <- B[rows, , drop = FALSE]
    key <- apply(S, 1, paste, collapse = "")
    o <- as.numeric(table(key)); first <- match(names(table(key)), key)
    list(o = o, e = length(rows) * exp(h$ll_case[rows][first]))
  }
  a <- e(1:40); b <- e(42:300)
  g2 <- 2 * sum(a$o * log(a$o / a$e)) + 2 * sum(b$o * log(b$o / b$e))
  x2 <- sum((a$o - a$e)^2 / a$e) + (40 - sum(a$e)) +
        sum((b$o - b$e)^2 / b$e) + (259 - sum(b$e))
  expect_equal(h$g2, g2, tolerance = 1e-10)
  expect_equal(h$x2, x2, tolerance = 1e-10)
  expect_output(print(h), "Cases scored   : 299 \\(1 not scored\\)")
})

test_that("pattern statistics are withheld where no pattern table exists", {
  set.seed(5)
  Y <- matrix(rnorm(200 * 3), 200, 3, dimnames = list(NULL, paste0("y", 1:3)))
  f <- suppressWarnings(fit_mixture(Y, n_classes = 2, measurement = "continuous",
                                    n_init = 3, random_state = 1))
  h <- holdout_fit(f, Y)
  expect_true(is.na(h$g2))
  expect_match(h$why_no_patterns, "continuous")
  expect_output(print(h), "No pattern table")
  expect_error(holdout_fit(f), "newdata")
})

test_that("cross_validate() equals fitting each training set by hand", {
  X <- .h_bin(300)
  f <- suppressWarnings(fit_mixture(X, n_classes = 2, measurement = "binary",
                                    n_init = 5, random_state = 1))
  fold <- rep(1:3, 100)
  cv <- suppressWarnings(cross_validate(f, folds = fold, n_init = 5))
  by_hand <- vapply(1:3, function(k) {
    fk <- suppressWarnings(fit_mixture(X[fold != k, ], n_classes = 2,
                                       measurement = "binary", n_init = 5,
                                       random_state = 1))
    holdout_fit(fk, X[fold == k, ])$loglik
  }, numeric(1))
  expect_equal(cv$folds$loglik, by_hand, tolerance = 1e-6)
  expect_equal(cv$loglik, sum(by_hand), tolerance = 1e-6)
  expect_equal(cv$folds$n_test, rep(100L, 3))
  expect_output(print(cv), "summed")

  # A number of folds draws a reproducible split.
  a <- suppressWarnings(cross_validate(f, folds = 2, n_init = 2, random_state = 9))
  b <- suppressWarnings(cross_validate(f, folds = 2, n_init = 2, random_state = 9))
  expect_identical(a$fold_id, b$fold_id)
  expect_equal(sort(unique(a$fold_id)), 1:2)
  expect_error(cross_validate(f, folds = rep(1, 300)), "two different labels")
  expect_error(cross_validate(f, folds = 1:10), "10 labels")
})

test_that("cross_validate() refuses what it cannot refit", {
  set.seed(22)
  L <- matrix(rbinom(150 * 3, 1, 0.5), ncol = 3)
  lta <- suppressWarnings(fit_lta(L, n_statuses = 2, times = 3,
                                  measurement = "binary", n_init = 2,
                                  random_state = 2, standard_errors = FALSE))
  expect_error(cross_validate(lta), "latent transition")
  X <- .h_bin(300)
  w <- runif(300, .5, 1.5)
  fw <- suppressWarnings(fit_mixture(X, n_classes = 2, measurement = "binary",
                                     weights = w, n_init = 2, random_state = 1))
  expect_error(cross_validate(fw), "sampling weights")
})
