# compare_mixtures(covariance_types =): the class count enumerated under the
# four within-class covariance structures of a latent profile model, and
# residual covariances reaching the sweep and the bootstrap test at all.

cov_types_sim <- function(n = 250, seed = 3) {
  set.seed(seed)
  cl <- sample(2, n, TRUE, c(.6, .4))
  M  <- rbind(c(0, 0, 0), c(1.8, 1.5, 2))
  S  <- matrix(c(1, .5, .3, .5, 1, .4, .3, .4, 1), 3)
  X  <- t(vapply(cl, function(k) M[k, ] + as.vector(rnorm(3) %*% chol(S)),
                 numeric(3)))
  colnames(X) <- paste0("y", 1:3)
  X
}

off <- list(categorical = 0, latent = 0, variances = 0)

sweep_quiet <- function(...) {
  out <- NULL
  utils::capture.output(out <- suppressWarnings(compare_mixtures(...)))
  out
}

test_that("each type's table is the sweep its arguments would give", {
  X <- cov_types_sim()
  r <- sweep_quiet(X, 1:2, measurement = "continuous", covariance_types = 1:4,
                   n_init = 5, random_state = 1, bayes_constants = off,
                   n_cores = 1)
  expect_s3_class(r, "mixture_type_comparison")
  expect_named(r$types, paste("Type", 1:4))
  for (t in 1:4) {
    args <- list(X, 1:2, measurement = "continuous", n_init = 5,
                 random_state = 1, bayes_constants = off, n_cores = 1)
    one <- do.call(sweep_quiet, c(args, .covariance_type_args(t)))
    expect_equal(r$types[[t]]$fit_table$LL, one$fit_table$LL)
    expect_equal(r$types[[t]]$fit_table$Params, one$fit_table$Params)
  }
  # Npar: 3 means per class, plus variances and covariances as each type has.
  expect_equal(sapply(r$types, function(s) s$fit_table$Params[2]),
               c(`Type 1` = 10, `Type 2` = 13, `Type 3` = 13, `Type 4` = 19))
  # With one class the variances have nothing to vary over, so 1 = 2, 3 = 4.
  ll1 <- sapply(r$types, function(s) s$fit_table$LL[1])
  expect_equal(ll1[[1]], ll1[[2]])
  expect_equal(ll1[[3]], ll1[[4]])
})

test_that("residual covariances reach the sweep instead of being dropped", {
  X <- cov_types_sim()
  s <- sweep_quiet(X, 2, measurement = "continuous",
                   residual_covariances = "all", n_init = 5, random_state = 1,
                   bayes_constants = off, n_cores = 1)
  f <- suppressWarnings(fit_mixture(X, n_classes = 2, measurement = "continuous",
                                    residual_covariances = "all", n_init = 5,
                                    random_state = 1, bayes_constants = off))
  expect_s3_class(s$models$K2$mm, "structured_normal")
  expect_equal(s$fit_table$LL, f$metrics$ll, tolerance = 1e-6)
  expect_equal(s$models$K2$residual_covariances$type, 3L)
  expect_error(sweep_quiet(X, 2, measurement = "continuous",
                           covariances_equal = FALSE, n_init = 2),
               "residual_covariances")
})

test_that("the summary holds each type's BIC winner and the best of them", {
  X <- cov_types_sim()
  r <- sweep_quiet(X, 1:3, measurement = "continuous",
                   covariance_types = c(1, 3), n_init = 5, random_state = 1,
                   n_cores = 1)
  expect_equal(r$summary$Type, c(1L, 3L))
  for (i in 1:2) {
    tb <- r$types[[i]]$fit_table
    expect_equal(r$summary$Classes[i], tb$Classes[which.min(tb$BIC)])
    expect_equal(r$summary$BIC[i], min(tb$BIC))
  }
  b <- which.min(r$summary$BIC)
  expect_equal(r$best, list(type = r$summary$Type[b], k = r$summary$Classes[b],
                            structure = r$summary$Structure[b]))
  txt <- utils::capture.output(print(r))
  expect_true(any(grepl("Phase 2", txt)))
  expect_true(any(grepl("under Type 3", txt)))
  grDevices::pdf(NULL); on.exit(grDevices::dev.off())
  expect_invisible(plot(r))
})

test_that("covariance_types refuses what it cannot combine with", {
  X <- cov_types_sim()
  expect_error(compare_mixtures(X, 1:2, measurement = "continuous",
                                covariance_types = 5), "1 to 4")
  expect_error(compare_mixtures(X, 1:2, measurement = "continuous",
                                covariance_types = 1:2, variances_equal = TRUE),
               "variances_equal")
  expect_error(compare_mixtures(X > 0, 1:2, measurement = "binary",
                                covariance_types = 1:2), "continuous")
})

test_that("blrt() bootstraps the covariance model it is given", {
  X <- cov_types_sim(n = 150)
  b <- suppressWarnings(blrt(X, 1, 2, measurement = "continuous",
                             residual_covariances = "all", bayes_constants = off,
                             n_reps = 2, n_init_base = 3, n_init_boot = 2,
                             n_cores = 1, verbose = FALSE))
  f1 <- fit_mixture(X, n_classes = 1, measurement = "continuous",
                    residual_covariances = "all", bayes_constants = off,
                    n_init = 3, random_state = 1)
  expect_equal(b$ll_small, f1$metrics$ll, tolerance = 1e-6)
  # Without covariances, the variances are held equal as fit_mixture()
  # holds them by default, both for the observed fits and the replicates.
  b0 <- suppressWarnings(blrt(X, 1, 2, measurement = "continuous",
                              bayes_constants = off, n_reps = 2, n_init_base = 5,
                              n_init_boot = 2, n_cores = 1, verbose = FALSE))
  f2 <- fit_mixture(X, n_classes = 2, measurement = "continuous",
                    bayes_constants = off, n_init = 5, random_state = 1)
  expect_equal(b0$ll_large, f2$metrics$ll, tolerance = 1e-6)
  # The refit arguments rebuild the same model from the fitted object.
  a <- .refit_cat_args(f1$mm)
  expect_true(isTRUE(a$theta_prior))
  expect_equal(a$theta_pairs, f1$mm$theta_pairs)
})
