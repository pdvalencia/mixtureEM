# fit_higher_order(): a profile above the types of several dimensions.

.ho_sim <- function(n = 600, seed = 11, J = c(4, 4, 4), K = c(2, 2, 2),
                    miss = 0) {
  set.seed(seed)
  prof <- sample(1:2, n, TRUE, c(.6, .4))
  blk <- lapply(seq_along(J), function(d) {
    type <- vapply(prof, function(p) {
      pr <- rep(.1 / (K[d] - 1), K[d]); pr[if (p == 1) 1 else K[d]] <- .9
      sample(K[d], 1, prob = pr)
    }, 1L)
    hi <- seq(.85, .15, length.out = K[d])
    M <- sapply(seq_len(J[d]), function(j) rbinom(n, 1, hi[type]))
    if (miss > 0 && d == 2) M[runif(n) < miss, ] <- NA
    M
  })
  names(blk) <- c("a", "b", "c")[seq_along(J)]
  blk
}

# The log-likelihood summed by hand over the tree: profiles, then each
# dimension's types, then its items, missing items skipped.
.ho_tree_ll <- function(fit, blocks) {
  C <- fit$n_profiles
  w <- unname(fit$profile_sizes)
  ll <- 0
  for (i in seq_len(nrow(blocks[[1]]))) {
    tot <- 0
    for (c in seq_len(C)) {
      p <- w[c]
      for (d in seq_along(blocks)) {
        pis <- fit$mm$models[[fit$higher_order$occasion[d]]]$parameters$pis
        y <- blocks[[d]][i, ]
        s <- 0
        for (k in seq_len(fit$n_types[d])) {
          pk <- pis[k, seq_along(y)]
          o <- !is.na(y)
          s <- s + fit$profiles[[d]][c, k] *
            prod(ifelse(y[o] == 1, pk[o], 1 - pk[o]))
        }
        p <- p * s
      }
      tot <- tot + p
    }
    ll <- ll + log(tot)
  }
  ll
}

test_that("the fit's log-likelihood is the tree sum at its own parameters", {
  blk <- .ho_sim(miss = 0.3)
  fit <- fit_higher_order(blk, n_types = 2, n_profiles = 2, n_init = 5,
                          random_state = 1, n_cores = 1, se = FALSE)
  expect_s3_class(fit, "higher_order")
  expect_equal(fit$loglik, .ho_tree_ll(fit, blk), tolerance = 1e-8)
  # 1 profile share + 2 x 3 type shares + 3 x 2 x 4 item probabilities.
  expect_equal(fit$n_params, 1 + 6 + 24)
  expect_equal(unname(rowSums(fit$profiles$b)), c(1, 1), tolerance = 1e-10)
  expect_equal(unname(fit$missing_dimensions[["b"]]),
               sum(rowSums(!is.na(blk$b)) == 0))
  tab <- profile_table(fit)
  expect_equal(nrow(tab), 2 * 2 * 3)
  expect_output(print(fit), "P\\(type \\| profile\\)")
})

test_that("one profile is the separate latent class analyses", {
  blk <- .ho_sim(seed = 12)
  fit <- fit_higher_order(blk, n_types = 2, n_profiles = 1, n_init = 5,
                          random_state = 1, n_cores = 1, se = FALSE,
                          smoothing = 0, bayes_constants = list(categorical = 0))
  sep <- sum(vapply(blk, function(M)
    fit_mixture(M, n_classes = 2, measurement = "binary", n_init = 5,
                random_state = 1, n_cores = 1,
                bayes_constants = list(categorical = 0, latent = 0))$metrics$ll, 1))
  expect_equal(fit$loglik, sep, tolerance = 1e-5)
})

test_that("a smaller dimension's padding is out of the count", {
  blk <- .ho_sim(seed = 13, J = c(4, 5, 4), K = c(2, 3, 2))
  fit <- fit_higher_order(blk, n_types = c(2, 3, 2), n_profiles = 2,
                          n_init = 5, random_state = 1, n_cores = 1, se = FALSE)
  # 1 + 2 x (1 + 2 + 1) type shares + (2 x 4 + 3 x 5 + 2 x 4) items.
  expect_equal(fit$n_params, 1 + 8 + 31)
  expect_equal(fit$loglik, .ho_tree_ll(fit, blk), tolerance = 1e-8)
  expect_equal(dim(fit$profiles$b), c(2L, 3L))
})

test_that("the two-step holds each dimension's own analysis fixed", {
  blk <- .ho_sim(seed = 15, miss = 0.2)
  args <- list(blk, n_types = 2, n_profiles = 2, n_init = 5, random_state = 1,
               n_cores = 1, smoothing = 0, bayes_constants = list(categorical = 0))
  two <- do.call(fit_higher_order, c(args, n_steps = 2))
  one <- do.call(fit_higher_order, c(args, se = FALSE))
  sep <- do.call(fit_higher_order, c(args[-3], n_profiles = 1, se = FALSE))
  expect_equal(two$step1$loglik, sep$loglik, tolerance = 1e-8)
  for (d in 1:3)
    expect_equal(two$mm$models[[d]]$parameters$pis,
                 two$step1$mm$models[[d]]$parameters$pis)
  expect_lte(two$loglik, one$loglik + 1e-6)
  expect_gt(two$loglik, sep$loglik)
  expect_equal(two$loglik, .ho_tree_ll(two, blk), tolerance = 1e-8)
  expect_false(is.null(two$se))
  expect_output(print(two), "Two-step")
})

test_that("step 1 searched by dimension: one-step never below its two-step", {
  blk <- .ho_sim(seed = 21, J = c(5, 5, 5), K = c(3, 3, 3), miss = 0.2)
  args <- list(blk, n_types = 3, n_profiles = 2, n_init = 1, random_state = 3,
               n_cores = 1, se = FALSE, smoothing = 0,
               bayes_constants = list(categorical = 0))
  one <- do.call(fit_higher_order, args)
  two <- do.call(fit_higher_order, c(args, n_steps = 2))
  # The two-step built on the separate analyses is one of the one-step's
  # starts, so a single random start cannot leave the one-step below it.
  expect_gte(one$loglik, two$loglik - 1e-6)
  expect_equal(one$loglik, .ho_tree_ll(one, blk), tolerance = 1e-8)
  # The joint search alone is still there, and still a valid fit.
  old <- withr::with_options(list(mixtureEM.ho_step1_lcas = FALSE),
                             do.call(fit_higher_order, args))
  expect_equal(old$loglik, .ho_tree_ll(old, blk), tolerance = 1e-8)
})

test_that("add_outcome() relates an outcome to the profiles", {
  blk <- .ho_sim(seed = 16, n = 800)
  fit <- fit_higher_order(blk, n_types = 2, n_profiles = 2, n_init = 5,
                          random_state = 1, n_cores = 1)
  # The outcome follows the modal profile, 2 units apart; BCH corrects for
  # the misclassification, so the profiles come out about 2 apart.
  modal <- max.col(fit$class_posterior)
  set.seed(3); y <- rnorm(length(modal), c(0, 2)[modal])
  o <- suppressMessages(add_outcome(fit, y, correction = "BCH"))
  expect_output(print(o), "Profile 1")
  tab <- .lta_outcome_table(o)
  expect_lt(abs(diff(tab$estimate) - 2), 0.3)
  expect_true(all(is.finite(tab$se) & tab$se > 0))
})

test_that("standard errors exist for the profile model", {
  blk <- .ho_sim(seed = 14)
  fit <- fit_higher_order(blk, n_types = 2, n_profiles = 2, n_init = 5,
                          random_state = 1, n_cores = 1)
  expect_false(is.null(fit$se))
  expect_true(all(is.finite(sqrt(diag(fit$se$vcov)))))
})

test_that("a padded fit's standard errors are not wiped out by its padding", {
  # Unequal types per dimension pad the smaller ones with types no case
  # reaches; their parameters' curvature (~1e-300) once swamped the inverse
  # and every standard error came out near 1e-72.
  blk <- .ho_sim(seed = 13, J = c(4, 5, 4), K = c(2, 3, 2))
  fit <- fit_higher_order(blk, n_types = c(2, 3, 2), n_profiles = 2,
                          n_init = 5, random_state = 1, n_cores = 1)
  se_size <- sqrt(fit$se$vcov[1, 1])
  expect_gt(se_size, 0.01)
  expect_lt(se_size, 1)
  expect_gt(min(fit$se$prob_se$class), 0.005)
  # Profiles are numbered largest first, each dimension's types most
  # common first.
  expect_false(is.unsorted(-fit$profile_sizes))
  for (d in 1:3)
    expect_false(is.unsorted(-colSums(fit$profile_sizes * fit$profiles[[d]])))
  expect_equal(fit$loglik, .ho_tree_ll(fit, blk), tolerance = 1e-8)
  # profile_table() carries the standard errors, the padded types left out.
  pt <- profile_table(fit)
  expect_equal(nrow(pt), 2 * (2 + 3 + 2))
  expect_true(all(is.finite(pt$se) & pt$se > 0 & pt$se < 0.5))
  expect_equal(unname(fit$profile_sizes_se),
               unname(fit$se$prob_se$class), tolerance = 1e-12)
  expect_output(summary(fit), "Profile sizes with standard errors")
  expect_error(vcov(fit), "profile_table")
  # measurement_estimates() in this model's words, padding left out: each
  # dimension's own items and types, with standard errors.
  me <- suppressMessages(measurement_estimates(fit, se = "hessian"))
  expect_equal(nrow(me), 2 * 4 + 3 * 5 + 2 * 4)
  expect_equal(unique(me$dimension), c("a", "b", "c"))
  expect_equal(max(me$type[me$dimension == "b"]), 3)
  expect_true(all(is.finite(me$se) & me$se > 0))
  # The stacked-bar picture draws without complaint.
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off(), add = TRUE)
  expect_identical(plot(fit, type_labels = list(c("lo", "hi"), NULL, NULL)), fit)
})

test_that("add_covariates() predicts the profiles", {
  blk <- .ho_sim(seed = 16, n = 800)
  fit <- fit_higher_order(blk, n_types = 2, n_profiles = 2, n_init = 5,
                          random_state = 1, n_cores = 1)
  modal <- max.col(fit$class_posterior)
  set.seed(4); x <- rnorm(length(modal), c(0, 1)[modal])
  three <- suppressMessages(add_covariates(fit, cbind(x = x)))
  expect_output(print(three), "Predictors of profile membership")
  expect_output(summary(three), "Profile 2 ON")
  expect_equal(rownames(coef(three))[1], "Profile 1 (Ref)")
  b3 <- coef(three, exponentiate = FALSE)[2, "x"]
  expect_gt(b3, 0.6)
  two_c <- suppressMessages(add_covariates(fit, cbind(x = x), n_steps = 2))
  two_h <- suppressMessages(add_covariates(fit, cbind(x = x), n_steps = 2,
                                           se = "hessian"))
  expect_equal(coef(two_c), coef(two_h))
  expect_match(two_c$sm$parameters$V_method, "Two-step pseudo-ML")
  # Step 1's uncertainty only ever widens the step-2 variance.
  expect_true(all(diag(vcov(two_c)) >= diag(vcov(two_h)) - 1e-10))
  one <- fit_higher_order(blk, n_types = 2, n_profiles = 1, n_init = 2,
                          random_state = 1, n_cores = 1, se = FALSE)
  expect_error(add_covariates(one, cbind(x = x)), "needs a mixture")
})

test_that("unidentified and malformed requests are refused", {
  blk <- .ho_sim()
  expect_error(fit_higher_order(blk[1:2], n_types = 2), "at least three")
  expect_error(fit_higher_order(blk, n_types = 2, n_profiles = 3),
               "not identified")
  expect_error(fit_higher_order(blk, n_types = c(2, 3, 2), n_profiles = 2,
                                equal_measurement = TRUE), "same number")
  expect_error(fit_higher_order(blk, n_types = 2, group = 1), "does not take")
})

# Continuous blocks: a binary block beside continuous ones of different
# lengths and numbers of types (the stacked mixed layout), one dimension
# partly missing whole.
.ho_sim_mixed <- function(n = 500, seed = 21) {
  set.seed(seed)
  prof <- sample(1:2, n, TRUE, c(.6, .4))
  type_of <- function(K) vapply(prof, function(p) {
    pr <- rep(.1 / (K - 1), K); pr[if (p == 1) 1 else K] <- .9
    sample(K, 1, prob = pr)
  }, 1L)
  t1 <- type_of(2); t2 <- type_of(3); t3 <- type_of(2)
  a <- sapply(1:4, function(j) rbinom(n, 1, c(.85, .15)[t1]))
  b <- sapply(1:3, function(j) rnorm(n, c(2, 0, -2)[t2], c(1, .8, 1.2)[t2]))
  c <- sapply(1:5, function(j) rnorm(n, c(1.5, -1.5)[t3], 1))
  b[runif(n) < .3, ] <- NA
  list(a = a, b = b, c = c)
}

# The log-likelihood summed by hand from the reported parameters: binary
# probabilities and normal densities, missing items skipped.
.ho_tree_ll_mixed <- function(fit, blocks) {
  me <- measurement_estimates(fit)
  w <- unname(fit$profile_sizes)
  item_dens <- function(d, k, y) {
    nm <- names(blocks)[d]; r <- me[me$dimension == nm & me$type == k, ]
    its <- unique(r$item); out <- 1
    for (j in seq_along(its)) {
      if (is.na(y[j])) next
      rr <- r[r$item == its[j], ]
      out <- out * if (any(rr$parameter == "mean"))
        stats::dnorm(y[j], rr$estimate[rr$parameter == "mean"],
                     sqrt(rr$estimate[rr$parameter == "variance"]))
      else if (y[j] == 1) rr$estimate else 1 - rr$estimate
    }
    out
  }
  ll <- 0
  for (i in seq_len(nrow(blocks[[1]]))) {
    tot <- 0
    for (cc in seq_along(w)) {
      p <- w[cc]
      for (d in seq_along(blocks)) {
        y <- blocks[[d]][i, ]
        p <- p * sum(vapply(seq_len(fit$n_types[d]), function(k)
          fit$profiles[[d]][cc, k] * item_dens(d, k, y), 0))
      }
      tot <- tot + p
    }
    ll <- ll + log(tot)
  }
  ll
}

test_that("continuous blocks beside a binary one: likelihood and count", {
  blk <- .ho_sim_mixed()
  fit <- fit_higher_order(blk, n_types = c(2, 3, 2), n_profiles = 2,
                          measurement = c("binary", "continuous", "continuous"),
                          n_init = 4, random_state = 1, n_cores = 1, se = FALSE)
  expect_true(fit$higher_order$stacked)
  # 1 profile share + 2 x (1 + 2 + 1) type shares + 2 x 4 probabilities
  # + 3 x 3 x 2 and 2 x 5 x 2 means and variances.
  expect_equal(fit$n_params, 1 + 8 + 8 + 18 + 20)
  me <- measurement_estimates(fit)
  expect_equal(nrow(me[me$dimension == "b", ]), 3 * 3 * 2)
  # A binary item: one row per type, P(1).
  expect_equal(nrow(me[me$dimension == "a", ]), 2 * 4)
  expect_false("block" %in% names(me))
  expect_equal(fit$loglik, .ho_tree_ll_mixed(fit, blk), tolerance = 1e-8)
  # Types by prevalence in the stacked layout too.
  prev <- lapply(fit$profiles, function(P) colSums(P * fit$profile_sizes))
  expect_true(all(vapply(prev, function(v) !is.unsorted(rev(v)), TRUE)))
  expect_equal(unname(fit$missing_dimensions[["b"]]),
               sum(rowSums(!is.na(blk$b)) == 0))
})

test_that("all-continuous blocks: paired layout, types sorted, waves form", {
  blk <- .ho_sim_mixed()[c("b", "c")]
  set.seed(5)
  blk$d <- blk$c + matrix(rnorm(length(blk$c), 0, .3), nrow(blk$c))
  blk$c <- blk$c[, 1:3]; blk$d <- blk$d[, 1:3]
  fit <- fit_higher_order(blk, n_types = c(3, 2, 2), n_profiles = 2,
                          measurement = "continuous", n_init = 4,
                          random_state = 1, n_cores = 1, se = FALSE)
  expect_false(fit$higher_order$stacked)
  # The padding (a third type on c and d) is out of the count.
  expect_equal(fit$n_params, 1 + 2 * (2 + 1 + 1) + 3 * 3 * 2 + 2 * 2 * 3 * 2)
  # Types by prevalence: the most common first in every dimension.
  prev <- lapply(fit$profiles, function(P) colSums(P * fit$profile_sizes))
  expect_true(all(vapply(prev, function(v) !is.unsorted(rev(v)), TRUE)))
  waves <- fit_higher_order(blk[c("c", "d", "c")], n_types = 2, n_profiles = 2,
                            measurement = "continuous", equal_measurement = TRUE,
                            n_init = 3, random_state = 1, n_cores = 1, se = FALSE)
  expect_equal(waves$n_params, 1 + 2 * 3 + 2 * 3 * 2)
  expect_error(fit_higher_order(blk, n_types = 2, measurement = "count"),
               "\"continuous\"")
})

# The three-step's step-3 log-likelihood by hand: each case's modal type per
# dimension from step 1 (none where the dimension is missing whole), the
# reported classification-error tables, profiles and profile sizes.
.ho_threestep_ll <- function(fit, blocks) {
  occ <- fit$higher_order$occasion
  n <- nrow(blocks[[1]]); C <- fit$n_profiles
  lik <- matrix(unname(fit$profile_sizes), n, C, byrow = TRUE)
  for (d in seq_along(blocks)) {
    Kd <- fit$n_types[d]
    P <- fit$step1$gamma[[occ[d]]][, seq_len(Kd), drop = FALSE]
    m <- max.col(P / rowSums(P), ties.method = "first")
    m[rowSums(!is.na(blocks[[d]])) == 0] <- NA
    E <- fit$classification_error[[d]]
    for (cc in seq_len(C)) {
      pr <- as.vector(fit$profiles[[d]][cc, ] %*% E)
      lik[, cc] <- lik[, cc] * ifelse(is.na(m), 1, pr[pmax(m, 1L)])
    }
  }
  sum(log(rowSums(lik)))
}

test_that("the three-step fits the profiles to the assigned types", {
  blk <- .ho_sim(seed = 17, J = c(4, 5, 4), K = c(2, 3, 2), miss = 0.25)
  args <- list(blk, n_types = c(2, 3, 2), n_init = 5, random_state = 1,
               n_cores = 1)
  three <- do.call(fit_higher_order, c(args, n_profiles = 2, n_steps = 3))
  sep <- do.call(fit_higher_order, c(args, n_profiles = 1, se = FALSE))
  expect_identical(three$n_steps, 3L)
  # Step 1 is each dimension's own analysis.
  expect_equal(three$step1$loglik, sep$loglik, tolerance = 1e-8)
  # Each error table: rows the true type, a distribution over assigned ones.
  expect_equal(vapply(three$classification_error, nrow, 1L), c(a = 2L, b = 3L, c = 2L))
  for (E in three$classification_error)
    expect_equal(unname(rowSums(E)), rep(1, nrow(E)), tolerance = 1e-10)
  expect_equal(three$loglik, .ho_threestep_ll(three, blk), tolerance = 1e-8)
  # Profile shares and type shares only; no item parameter is estimated.
  expect_equal(three$n_params, 1 + 2 * (1 + 2 + 1))
  expect_false(is.unsorted(rev(three$profile_sizes)))
  expect_true(all(is.finite(profile_table(three)$se)))
  # The standard errors carry step 1's uncertainty: the tables were computed
  # from its posteriors, so the variance is the fixed-table one plus a
  # positive semi-definite term, never below it.
  expect_match(three$se$method, "Bakk, Oberski and Vermunt")
  V2 <- three$se$threestep_V2
  expect_identical(dim(V2), dim(three$se$vcov))
  gap <- diag(three$se$vcov) - diag(V2)
  expect_true(all(gap >= -1e-10))
  expect_gt(max(gap), 0)
  expect_gt(min(eigen(three$se$vcov - V2, symmetric = TRUE)$values), -1e-8)
  expect_output(print(three), "Three-step")
  # The items are step 1's.
  me <- suppressMessages(measurement_estimates(three))
  expect_setequal(unique(me$dimension), c("a", "b", "c"))
  expect_equal(nrow(me), 2 * 4 + 3 * 5 + 2 * 4)
  # One profile is step 3 with independent dimensions: the baseline other
  # three-step fits are tested against, on their scale.
  one <- do.call(fit_higher_order, c(args, n_profiles = 1, n_steps = 3,
                                     se = FALSE))
  expect_identical(one$n_steps, 3L)
  expect_lt(one$loglik, three$loglik)
  expect_equal(one$loglik, .ho_threestep_ll(one, blk), tolerance = 1e-8)
  expect_s3_class(lr_test(one, three), "lr_test")
  expect_error(add_outcome(three, rnorm(nrow(blk$a))), "n_steps = 1")
  expect_error(fit_higher_order(blk, n_types = c(2, 3, 2), n_steps = 3,
                                strata = rep(1, nrow(blk$a))),
               "strata")
})

test_that("the three-step carries continuous blocks and missing dimensions", {
  blk <- .ho_sim_mixed(seed = 22)
  fit <- fit_higher_order(blk, n_types = c(2, 3, 2), n_profiles = 2,
                          measurement = c("binary", "continuous", "continuous"),
                          n_steps = 3, n_init = 5, random_state = 1,
                          n_cores = 1, se = FALSE)
  expect_equal(fit$loglik, .ho_threestep_ll(fit, blk), tolerance = 1e-8)
  expect_equal(unname(fit$missing_dimensions[["b"]]),
               sum(rowSums(!is.na(blk$b)) == 0))
})
