# fit_lta(residual_associations =): categorical items linked within an
# occasion or with themselves across occasions (R/lta_associations.R).

plain <- list(categorical = 0)

lta_ra_data <- function(n = 400, Tn = 2, seed = 11, miss = 0) {
  set.seed(seed)
  s <- matrix(0L, n, Tn)
  s[, 1] <- sample(2, n, TRUE, c(.6, .4))
  for (t in seq_len(Tn)[-1]) {
    stay <- runif(n) < .8
    s[, t] <- ifelse(stay, s[, t - 1], 3L - s[, t - 1])
  }
  X <- NULL
  for (t in seq_len(Tn)) {
    p  <- c(.2, .8)[s[, t]]
    u1 <- rbinom(n, 1, p)
    u2 <- rbinom(n, 1, plogis(qlogis(p) + 1.2 * u1 - .6))
    B  <- cbind(u1, u2, sapply(3:4, function(j) rbinom(n, 1, p)))
    colnames(B) <- sprintf("u%d_%d", 1:4, t)
    X <- cbind(X, B)
  }
  if (miss > 0) {
    m <- matrix(runif(length(X)) < miss, n)
    m[, 1] <- FALSE
    X[m] <- NA
  }
  as.data.frame(X)
}

# The exact log-likelihood by brute force from the reported coefficients:
# sum over the status paths; each linked set is one table given the path,
# missing items summed out. Binary items held equal across occasions.
lta_ra_brute <- function(f, X, pairs, rmlca = FALSE) {
  K <- f$n_statuses; Tn <- f$n_times; J <- f$n_items
  cf <- coef(f)
  tau <- sapply(seq_len(K), function(k)
    vapply(seq_len(J), function(j)
      cf[[sprintf("item[u%d][%s%d][cat 2]", j, if (rmlca) "C" else "S", k)]],
      0))      # J x K
  X <- as.matrix(X)
  comp <- seq_len(ncol(X))
  for (r in seq_len(nrow(pairs))) comp[comp == comp[pairs[r, 2]]] <- comp[pairs[r, 1]]
  paths <- if (rmlca) matrix(rep(seq_len(K), Tn), K) else
    as.matrix(expand.grid(rep(list(seq_len(K)), Tn)))
  lpi <- if (rmlca) log(f$initial) else apply(paths, 1, function(s) {
    v <- log(f$initial[s[1]])
    for (t in seq_len(Tn - 1)) v <- v + log(f$transitions[[t]][s[t], s[t + 1]])
    v
  })
  L <- sapply(seq_len(nrow(paths)), function(q) {
    s <- paths[q, ]
    out <- rep(lpi[q], nrow(X))
    for (g in unique(comp)) {
      ix <- which(comp == g)
      grid <- as.matrix(expand.grid(rep(list(0:1), length(ix))))
      eta <- apply(grid, 1, function(a) {
        v <- sum(a * tau[cbind((ix - 1) %% J + 1, s[(ix - 1) %/% J + 1])])
        for (r in which(pairs[, 1] %in% ix))
          v <- v + pairs[r, 3] * a[match(pairs[r, 1], ix)] * a[match(pairs[r, 2], ix)]
        v
      })
      p <- exp(eta) / sum(exp(eta))
      ok <- sapply(seq_len(nrow(grid)), function(c) {
        A <- X[, ix, drop = FALSE]
        apply((A == rep(grid[c, ], each = nrow(A))) | is.na(A), 1, all)
      })
      out <- out + log(as.vector(matrix(ok, nrow(X)) %*% p))
    }
    out
  })
  m <- apply(L, 1, max)
  sum(m + log(rowSums(exp(L - m))))
}

test_that("the fit's log-likelihood is the path sum, within and across occasions", {
  X <- lta_ra_data(Tn = 3, miss = .1)
  f <- fit_lta(X, n_statuses = 2, times = 3, measurement = "binary",
               residual_associations = list("u1 with u2", "u3 with u3"),
               smoothing = 0, bayes_constants = plain, n_init = 4,
               random_state = 1, standard_errors = FALSE)
  expect_s3_class(f, "lta_assoc")
  a <- f$associations
  b_w <- a$estimate[a$pair == "u1 with u2"]
  b_a <- a$estimate[a$pair == "u3 across occasions"]
  # Wide columns are time-major: (t - 1) * 4 + j.
  pairs <- rbind(c(1, 2, b_w), c(5, 6, b_w), c(9, 10, b_w),
                 c(3, 7, b_a), c(7, 11, b_a))
  expect_equal(f$log_likelihood, lta_ra_brute(f, X, pairs), tolerance = 1e-8)
  # 1 initial + 2 x 2 transitions + 4 items x 2 statuses + 2 associations.
  expect_equal(f$n_params, 1 + 4 + 8 + 2)
  # The posterior is a distribution over the statuses at every occasion.
  for (p in predict(f)) expect_equal(rowSums(p), rep(1, nrow(X)))
})

test_that("fit_rmlca(): the class sum, with one class for the whole sequence", {
  X <- lta_ra_data(Tn = 3, miss = .1, seed = 3)
  f <- fit_rmlca(X, n_classes = 2, times = 3, measurement = "binary",
                 measurement_invariance = "full",
                 residual_associations = list("u1 with u2", "u3 with u3"),
                 bayes_constants = list(categorical = 0, latent = 0),
                 n_init = 4, random_state = 1)
  expect_s3_class(f, "lta_assoc")
  a <- f$associations
  b_w <- a$estimate[a$pair == "u1 with u2"]
  b_a <- a$estimate[a$pair == "u3 across occasions"]
  pairs <- rbind(c(1, 2, b_w), c(5, 6, b_w), c(9, 10, b_w),
                 c(3, 7, b_a), c(7, 11, b_a))
  expect_equal(f$log_likelihood, lta_ra_brute(f, X, pairs, rmlca = TRUE),
               tolerance = 1e-8)
  # 1 class logit + 4 items x 2 classes + 2 associations.
  expect_equal(f$n_params, 1 + 8 + 2)
  expect_output(print(f), "REPEATED-MEASURES")
  expect_error(fit_rmlca(X, measurement = "binary", n_classes = 2, times = 3,
                         residual_associations = "u1 with u2",
                         weights = rep(1, nrow(X))), "weights")
})

test_that("a within pair is tied over occasions only when its items are", {
  X <- lta_ra_data(Tn = 2)
  base <- list(X, n_statuses = 2, times = 2, measurement = "binary",
               n_init = 2, random_state = 1, standard_errors = FALSE)
  tied <- do.call(fit_lta, c(base, list(residual_associations = "u1 with u2")))
  free <- do.call(fit_lta, c(base, list(residual_associations = "u1 with u2",
                                        measurement_invariance = "none")))
  across <- do.call(fit_lta, c(base, list(residual_associations = "across_time")))
  expect_equal(nrow(tied$associations), 1L)
  expect_equal(nrow(free$associations), 2L)
  expect_equal(nrow(across$associations), 4L)
  expect_equal(free$n_params, 1 + 2 + 2 * 4 * 2 + 2)
})

test_that("the association recovers the generating log odds ratio", {
  X <- lta_ra_data(n = 3000, Tn = 2, seed = 5)
  f <- fit_lta(X, n_statuses = 2, times = 2, measurement = "binary",
               residual_associations = "u1 with u2", n_init = 4,
               random_state = 1)
  a <- f$associations
  expect_lt(abs(a$estimate - 1.2), 3 * a$se)
  expect_equal(dim(vcov(f)), c(f$n_params, f$n_params))
  expect_equal(attr(logLik(f), "df"), f$n_params)
  expect_true(is.finite(BIC(f)))
  expect_output(print(f), "Residual associations")
  expect_output(summary(f), "Transitions")
  st <- predict(f, type = "status")
  expect_equal(dim(st), c(nrow(X), 2L))
})

test_that("what the path route does not carry is refused", {
  X <- lta_ra_data(Tn = 2)
  expect_error(fit_lta(X, measurement = "binary", n_statuses = 2, times = 2, n_classes = 2,
                       residual_associations = "u1 with u2"),
               "n_classes > 1")
  expect_error(fit_lta(X, measurement = "binary", n_statuses = 2, times = 2,
                       residual_associations = "u1 with u2",
                       associations_equal = FALSE),
               "associations_equal")
  expect_error(fit_lta(X, measurement = "binary", n_statuses = 2, times = 2,
                       residual_associations = "u1 with u9"),
               "u9")
  expect_error(fit_lta(X, measurement = "binary", n_statuses = 2, times = 2,
                       residual_associations = "u1 with u2",
                       predictors_initial = rnorm(nrow(X))),
               "predictors")
  Y <- lta_ra_data(n = 50, Tn = 2)
  Y <- cbind(Y, Y, Y, Y, Y)      # ten occasions of four items
  names(Y) <- sprintf("u%d_%d", 1:4, rep(1:10, each = 4))
  expect_error(fit_lta(Y, measurement = "binary", n_statuses = 3, times = 10,
                       residual_associations = "u1 with u2"),
               "59,049 paths")
})
