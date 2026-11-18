# fit_lta(residual_covariances =) and fit_rmlca(residual_covariances =):
# continuous items correlated within a status at each occasion
# (R/lta_covariances.R).

plain_cov <- list(categorical = 0, variances = 0)

lta_rc_data <- function(n = 300, Tn = 2, seed = 21, miss = 0, rmlca = FALSE) {
  set.seed(seed)
  s <- matrix(0L, n, Tn)
  s[, 1] <- sample(2, n, TRUE, c(.55, .45))
  for (t in seq_len(Tn)[-1])
    s[, t] <- if (rmlca) s[, 1] else
      ifelse(runif(n) < .8, s[, t - 1], 3L - s[, t - 1])
  M <- rbind(c(0, 0, 0), c(1.6, 1.4, 1.8))
  cv <- c(.5, -.3)
  X <- NULL
  for (t in seq_len(Tn)) {
    B <- matrix(0, n, 3)
    for (k in 1:2) {
      S <- diag(3); S[1, 2] <- S[2, 1] <- cv[k]
      i <- which(s[, t] == k)
      B[i, ] <- sweep(matrix(rnorm(3 * length(i)), ncol = 3) %*% chol(S), 2, M[k, ], "+")
    }
    colnames(B) <- sprintf("y%d_%d", 1:3, t)
    X <- cbind(X, B)
  }
  if (miss > 0) {
    m <- matrix(runif(length(X)) < miss, n)
    m[, 1] <- FALSE
    X[m] <- NA
  }
  as.data.frame(X)
}

# An occasion model's status covariance from its reported parameters.
lta_rc_sigma <- function(sub, k, pairs) {
  S <- diag(sub$parameters$theta[k, ], ncol(sub$parameters$theta))
  cv <- sub$parameters$theta_cov
  r  <- if (nrow(cv) == 1L) 1L else k
  for (p in seq_len(nrow(pairs)))
    S[pairs[p, 1], pairs[p, 2]] <- S[pairs[p, 2], pairs[p, 1]] <- cv[r, p]
  S
}
lta_rc_ldens <- function(x, mu, S) {
  o <- !is.na(x)
  if (!any(o)) return(0)
  S <- S[o, o, drop = FALSE]; d <- x[o] - mu[o]
  -0.5 * (sum(o) * log(2 * pi) + as.numeric(determinant(S)$modulus) +
            sum(d * solve(S, d)))
}

# The exact log-likelihood by brute force over the status paths.
lta_rc_brute <- function(mm, X, init, trans, pairs, rmlca = FALSE) {
  K <- length(init); Tn <- length(mm$models); J <- mm$n_items
  X <- as.matrix(X)
  paths <- if (rmlca) matrix(rep(seq_len(K), Tn), K) else
    as.matrix(expand.grid(rep(list(seq_len(K)), Tn)))
  sum(apply(X, 1, function(x) {
    v <- apply(paths, 1, function(s) {
      lp <- log(init[s[1]])
      if (!rmlca) for (t in seq_len(Tn - 1)) lp <- lp + log(trans[[t]][s[t], s[t + 1]])
      for (t in seq_len(Tn)) {
        sub <- mm$models[[t]]
        lp <- lp + lta_rc_ldens(x[(t - 1) * J + 1:J], sub$parameters$alpha[s[t], ],
                                lta_rc_sigma(sub, s[t], pairs))
      }
      lp
    })
    m <- max(v); m + log(sum(exp(v - m)))
  }))
}

test_that("an LTA with residual covariances reports the exact likelihood", {
  X <- lta_rc_data(miss = .1)
  for (ce in c(TRUE, FALSE)) {
    f <- fit_lta(X, 2, times = 2, measurement = "continuous",
                 item_names = c("y1", "y2", "y3"),
                 residual_covariances = "y1 with y2", covariances_equal = ce,
                 smoothing = 0, bayes_constants = plain_cov,
                 n_init = 4, random_state = 1, n_cores = 1)
    expect_true(f$converged)
    pr <- matrix(c(1L, 2L), 1)
    expect_equal(as.numeric(logLik(f)),
                 lta_rc_brute(f$mm, X, f$delta, f$tau, pr),
                 tolerance = 1e-8)
    # Means, 2 x 3 variances, 1 or 2 covariances, 1 + 2 structural.
    expect_equal(f$n_params, 6 + 6 + (if (ce) 1 else 2) + 3)
    me <- measurement_estimates(f)
    cv <- me[me$parameter == "covariance", ]
    expect_equal(nrow(cv), 2L)
    expect_true(all(is.finite(cv$se) & cv$se > 0))
    if (ce) expect_equal(cv$estimate[1], cv$estimate[2])
  }
})

test_that("the statuses' covariances are recovered with the right sign", {
  X <- lta_rc_data(n = 600, seed = 22)
  f <- fit_lta(X, 2, times = 2, measurement = "continuous",
               item_names = c("y1", "y2", "y3"),
               residual_covariances = c("y1", "y2"),
               n_init = 4, random_state = 1, n_cores = 1)
  hi <- which.max(f$mm$models[[1]]$parameters$alpha[, 1])
  cv <- f$mm$models[[1]]$parameters$theta_cov[, 1]
  expect_gt(cv[-hi], 0.3)
  expect_lt(cv[hi], -0.1)
  expect_output(print(f), "1 residual covariance, status-varying \\(y1 with y2\\)")
  expect_output(measurement_summary(f), "RESIDUAL COVARIANCES")
})

test_that("free occasions carry their own covariances", {
  X <- lta_rc_data(seed = 23)
  f <- fit_lta(X, 2, times = 2, measurement = "continuous",
               measurement_invariance = "none", item_names = c("y1", "y2", "y3"),
               residual_covariances = "y1 with y2", covariances_equal = TRUE,
               smoothing = 0, bayes_constants = plain_cov,
               n_init = 4, random_state = 1, n_cores = 1)
  expect_equal(as.numeric(logLik(f)),
               lta_rc_brute(f$mm, X, f$delta, f$tau, matrix(1:2, 1)),
               tolerance = 1e-8)
  expect_equal(f$n_params, 2 * (6 + 6 + 1) + 3)
  expect_false(isTRUE(all.equal(f$mm$models[[1]]$parameters$theta_cov,
                                f$mm$models[[2]]$parameters$theta_cov)))
})

test_that("a repeated-measures model with residual covariances is exact", {
  X <- lta_rc_data(n = 300, Tn = 3, seed = 24, rmlca = TRUE)
  f <- fit_rmlca(X, 2, times = 3, measurement = "continuous",
                 measurement_invariance = "full", item_names = c("y1", "y2", "y3"),
                 residual_covariances = "y1 with y2",
                 bayes_constants = list(categorical = 0, latent = 0, variances = 0),
                 n_init = 4, random_state = 1, n_cores = 1)
  expect_equal(as.numeric(logLik(f)),
               lta_rc_brute(f$mm, X, as.numeric(f$weights), NULL, matrix(1:2, 1),
                            rmlca = TRUE),
               tolerance = 1e-8)
  expect_equal(f$metrics$n_params, 1 + 6 + 6 + 2)
  me <- measurement_estimates(f)
  expect_true(all(is.finite(me$se[me$parameter == "covariance"])))
  expect_output(print(f), "Within-class       : 1 residual covariance, class-varying")
})

test_that("covariates on the statuses ride beside residual covariances", {
  X <- lta_rc_data(seed = 25)
  set.seed(5); x <- data.frame(x = rnorm(nrow(X)) + (X$y1_1 > 1))
  args <- list(X, 2, times = 2, measurement = "continuous",
               item_names = c("y1", "y2", "y3"),
               residual_covariances = "y1 with y2", covariances_equal = TRUE,
               smoothing = 0, bayes_constants = plain_cov,
               n_init = 4, random_state = 1, n_cores = 1)
  f0 <- do.call(fit_lta, args)
  f1 <- do.call(fit_lta, c(args, list(predictors_initial = x,
                                      predictors_transition = x)))
  expect_equal(f1$n_params, f0$n_params + 2)
  expect_gte(as.numeric(logLik(f1)), as.numeric(logLik(f0)) - 1e-6)
  expect_equal(dim(f1$se$vcov), c(f1$n_params, f1$n_params))
  expect_true(all(is.finite(sqrt(diag(f1$se$vcov)))))
})

test_that("residual covariances refuse what they do not carry", {
  X <- lta_rc_data()
  args <- list(X, 2, times = 2, item_names = c("y1", "y2", "y3"),
               n_init = 2, n_cores = 1)
  expect_error(fit_lta((X > 0) * 1, 2, times = 2, item_names = c("y1", "y2", "y3"),
                       measurement = "binary", residual_covariances = "y1 with y2",
                       n_init = 2, n_cores = 1), "measurement = \"continuous\"")
  expect_error(do.call(fit_lta, c(args, list(measurement = "continuous",
    covariances_equal = TRUE))), "name them with `residual_covariances` first")
  expect_error(do.call(fit_lta, c(args, list(measurement = "continuous",
    residual_covariances = "y1 with y2", invariant_items = "y1",
    measurement_invariance = "partial"))), "every item equal across occasions or none")
  expect_error(do.call(fit_lta, c(args, list(measurement = "continuous",
    residual_covariances = "y1 with y2", random_intercept = "continuous"))),
    "not available yet .* random_intercept")
  expect_error(do.call(fit_lta, c(args, list(measurement = "continuous",
    residual_covariances = "y1 with y9"))), "names 'y9'")
})
