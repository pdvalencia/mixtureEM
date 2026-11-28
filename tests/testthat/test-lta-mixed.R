# fit_lta() with a mixed item block (`measurement` as a named list): each
# occasion's model is continuous items in one sub-model and binary items in
# another.

sim_lta_mixed <- function(n = 600, seed = 5) {
  set.seed(seed)
  s1 <- sample(1:2, n, TRUE, prob = c(0.8, 0.2))
  s2 <- ifelse(runif(n) < 0.8, s1, 3 - s1)
  mk <- function(s) cbind(sapply(1:3, function(j) rnorm(n, c(0, 3)[s], 1)),
                          sapply(1:3, function(j) rbinom(n, 1, c(0.2, 0.8)[s])))
  cbind(mk(s1), mk(s2))
}
mixed_meas <- list(continuous = list(model = "continuous", n_columns = 3),
                   binary = list(model = "binary", n_columns = 3))

test_that("sorting the statuses by size carries the mixed block's items with them", {
  X <- sim_lta_mixed()
  # Status 1 is the larger, whose cases sit near 0 on the continuous items.
  # Before the fix, a start that found it second had its sizes and transitions
  # reordered and its item parameters left where they were.
  for (rs in 1:3) {
    f <- fit_lta(X, n_statuses = 2, times = 2, measurement = mixed_meas,
                 n_init = 3, random_state = rs, n_cores = 1,
                 standard_errors = FALSE)
    expect_gt(f$delta[1], f$delta[2])
    mu <- f$mm$models[[1]]$models$continuous$parameters$means[, 1]
    expect_lt(mu[1], 1)
    expect_gt(mu[2], 2)
    expect_gt(f$mm$models[[1]]$models$binary$parameters$pis[2, 1],
              f$mm$models[[1]]$models$binary$parameters$pis[1, 1])
  }
})

test_that("a mixed block is packed and scored item by item", {
  X <- sim_lta_mixed(400, seed = 6)
  f <- fit_lta(X, n_statuses = 2, times = 2, measurement = mixed_meas,
               n_init = 2, random_state = 1, n_cores = 1)
  expect_true(.lta_par_packable(f))
  expect_false(grepl("outer product", tolower(f$se$method)))
  layout <- .lta_par_layout(f)
  expect_setequal(unique(vapply(layout, `[[`, "", "kind")),
                  c("delta", "tau", "mu", "log_sd", "rho"))
  par <- .lta_par_pack(f, layout)
  expect_equal(.lta_par_pack(.lta_par_unpack(par, f, layout), layout), par,
               tolerance = 1e-10)
  sc <- .lta_score_matrix(f, X)
  expect_equal(ncol(sc$S), length(par))
  w  <- f$weights_vec
  analytic <- colSums(sweep(sc$S, 1, w, "*"))
  at <- function(v) sum(w * .lta_ll_case(f, X, v, layout))
  eps <- 1e-5
  for (i in seq_along(par)) {
    up <- dn <- par; up[i] <- up[i] + eps; dn[i] <- dn[i] - eps
    fd <- (at(up) - at(dn)) / (2 * eps)
    expect_lt(abs(analytic[i] - fd) / max(1, abs(fd)), 1e-4)
  }
  # The prior EM climbs is the one the finish prices.
  expect_equal(.lta_penalty(f, X, layout, 1)$value, .lta_log_prior(f, X, 1),
               tolerance = 1e-8)
})

test_that("a continuous item missing at a later occasion keeps its missing-data family", {
  X <- sim_lta_mixed(300, seed = 7)
  X[1:60, 7] <- NA   # occasion 2's first continuous item
  f <- fit_lta(X, n_statuses = 2, times = 2, measurement = mixed_meas,
               n_init = 2, random_state = 1, n_cores = 1,
               standard_errors = FALSE)
  expect_true(is.finite(f$metrics$ll))
  expect_s3_class(f$mm$models[[1]]$models$continuous, "gaussian_diag_nan")
})

test_that("a mixed block can name one occasion's items by type", {
  X <- sim_lta_mixed(300, seed = 7)
  colnames(X) <- paste0(rep(c("c1", "c2", "c3", "b1", "b2", "b3"), 2), "_",
                        rep(1:2, each = 6))
  a <- fit_lta(X, n_statuses = 2, times = 2, measurement = mixed_meas,
               n_init = 2, random_state = 1, n_cores = 1)
  b <- fit_lta(X, n_statuses = 2, times = 2,
               measurement = list(continuous = 1:3, binary = 4:6),
               n_init = 2, random_state = 1, n_cores = 1)
  expect_equal(b$mm, a$mm, tolerance = 0)
  expect_equal(b$tau, a$tau, tolerance = 0)
  r1 <- fit_rmlca(X, n_classes = 2, times = 2, measurement = mixed_meas,
                  n_init = 2, random_state = 1, n_cores = 1)
  r2 <- fit_rmlca(X, n_classes = 2, times = 2,
                  item_names = c("c1", "c2", "c3", "b1", "b2", "b3"),
                  measurement = list(continuous = c("c1", "c2", "c3"),
                                     binary = c("b1", "b2", "b3")),
                  n_init = 2, random_state = 1, n_cores = 1)
  expect_equal(r2$metrics$ll, r1$metrics$ll, tolerance = 0)
  expect_error(fit_lta(X, n_statuses = 2, times = 2,
                       measurement = list(binary = 4:6, continuous = 1:3)),
               "order their items come")
  expect_error(fit_lta(X, n_statuses = 2, times = 2,
                       measurement = list(continuous = 1:3, binary = 4:5)),
               "unassigned")
})
