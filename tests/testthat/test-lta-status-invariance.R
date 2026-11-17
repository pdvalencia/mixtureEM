# Partial invariance by status in fit_lta(): `invariant_statuses` holds the
# named statuses' item parameters equal across occasions and leaves the other
# statuses free. The two extremes reduce to the existing models exactly; the
# packed vector, the scores and the prior agree with each other; and the
# printout says which statuses are tied.

.status_sim <- function(meas = "binary", n = 400, seed = 11) {
  set.seed(seed)
  K <- 3; J <- 5; Tn <- 2
  z1 <- sample.int(K, n, TRUE, c(.4, .3, .3))
  tau <- matrix(.1, K, K); diag(tau) <- .8
  z2 <- vapply(z1, function(k) sample.int(K, 1, prob = tau[k, ]), 1L)
  P1 <- rbind(rep(.85, J), rep(.15, J), c(.8, .8, .2, .2, .2))
  P2 <- P1; P2[2:3, 1:2] <- c(.35, .45, .5, .6)       # status 1 the same
  draw <- function(z, P) switch(meas,
    binary = t(vapply(z, function(k) rbinom(J, 1, P[k, ]), numeric(J))),
    continuous = t(vapply(z, function(k) rnorm(J, 2 * P[k, ], 1), numeric(J))),
    ordinal = t(vapply(z, function(k) 1 + rbinom(J, 2, P[k, ]), numeric(J))))
  X <- cbind(draw(z1, P1), draw(z2, P2))
  colnames(X) <- sprintf("y%d_%d", rep(1:J, Tn), rep(1:Tn, each = J))
  X
}

.fit_s <- function(X, meas = "binary", ...)
  suppressMessages(suppressWarnings(fit_lta(X, n_statuses = 3, times = 2,
    measurement = meas, n_init = 4, random_state = 3, n_cores = 1, ...)))

test_that("every status tied is the invariant model; none tied is the free one", {
  X <- .status_sim()
  full <- .fit_s(X, measurement_invariance = "full", standard_errors = FALSE)
  all3 <- .fit_s(X, measurement_invariance = "partial", invariant_statuses = 1:3,
                 standard_errors = FALSE)
  expect_identical(all3$metrics$ll, full$metrics$ll)
  expect_identical(all3$mm$models[[2]]$parameters$pis,
                   full$mm$models[[2]]$parameters$pis)
  expect_identical(all3$n_params, full$n_params)

  none <- .fit_s(X, measurement_invariance = "none", standard_errors = FALSE)
  zero <- .fit_s(X, measurement_invariance = "partial",
                 invariant_statuses = integer(0), standard_errors = FALSE)
  expect_identical(zero$metrics$ll, none$metrics$ll)

  items <- .fit_s(X, measurement_invariance = "partial", invariant_items = 1:2,
                  standard_errors = FALSE)
  both  <- .fit_s(X, measurement_invariance = "partial", invariant_items = 1:2,
                  invariant_statuses = 1:3, standard_errors = FALSE)
  expect_identical(both$metrics$ll, items$metrics$ll)
})

test_that("a tied status is equal across occasions and the free ones are not", {
  X <- .status_sim()
  f <- .fit_s(X, measurement_invariance = "partial", invariant_statuses = 1)
  p1 <- f$mm$models[[1]]$parameters$pis; p2 <- f$mm$models[[2]]$parameters$pis
  expect_equal(unname(p1[1, ]), unname(p2[1, ]))
  expect_gt(max(abs(p1[2:3, ] - p2[2:3, ])), 1e-3)
  # 5 tied cells + 2 free statuses x 5 items x 2 occasions, + 2 + 6.
  expect_equal(as.integer(f$n_params), 5L + 20L + 2L + 6L)
  expect_true(all(is.finite(f$se$vcov)))
  expect_equal(nrow(f$se$vcov), length(.lta_par_pack(f, .lta_par_layout(f))))

  full <- .fit_s(X, measurement_invariance = "full", standard_errors = FALSE)
  none <- .fit_s(X, measurement_invariance = "none", standard_errors = FALSE)
  expect_lte(full$metrics$ll, f$metrics$ll + 1e-6)
  expect_lte(f$metrics$ll, none$metrics$ll + 1e-6)
})

test_that("the scores and the prior gradient match finite differences", {
  for (meas in c("binary", "continuous", "ordinal")) {
    X <- .status_sim(meas)
    args <- list(X, meas, measurement_invariance = "partial",
                 invariant_statuses = 1, standard_errors = FALSE, refine = FALSE)
    if (meas == "continuous") args$invariant_params <- "means"
    fit <- do.call(.fit_s, args)
    layout <- .lta_par_layout(fit)
    par0   <- .lta_par_pack(fit, layout)
    expect_equal(length(par0), ncol(.lta_score_matrix(fit, X)$S))
    w <- fit$weights_vec
    obj <- function(p) {
      st <- .lta_par_unpack(p, fit, layout)
      sum(w * .lta_score_matrix(st, X)$ll) + .lta_penalty(st, X, layout, 1)$value
    }
    ana <- colSums(sweep(.lta_score_matrix(fit, X)$S, 1, w, "*")) +
      .lta_penalty(fit, X, layout, 1)$gradient
    eps <- 1e-5
    fd <- vapply(seq_along(par0), function(i) {
      e <- numeric(length(par0)); e[i] <- eps
      (obj(par0 + e) - obj(par0 - e)) / (2 * eps)
    }, numeric(1))
    expect_lt(max(abs(ana - fd)), 1e-4, label = meas)
    # The penalty is the log-prior EM adds (one formula, two readers).
    expect_equal(.lta_penalty(fit, X, layout, 1)$value,
                 .lta_log_prior(fit, X, 1, NULL), tolerance = 1e-8, label = meas)
  }
})

test_that("a nominal fit keeps the tie through the finish", {
  # The finish after EM used to pack a partly tied item as free and undo the
  # tie, buying log-likelihood the model does not have.
  X <- .status_sim("ordinal")
  f <- .fit_s(X, "categorical", measurement_invariance = "partial",
              invariant_statuses = 1, standard_errors = FALSE)
  expect_equal(unname(f$mm$models[[1]]$parameters$pis[1, ]),
               unname(f$mm$models[[2]]$parameters$pis[1, ]))
  # The finish climbs on the tied cells' own coordinates (a nominal item is
  # packed as cumulative-logit increments, one block per tied group), so it
  # ends no lower than EM and with the same parameter count.
  em <- .fit_s(X, "categorical", measurement_invariance = "partial",
               invariant_statuses = 1, standard_errors = FALSE, refine = FALSE)
  expect_gte(f$metrics$ll, em$metrics$ll - 1e-8)
  expect_identical(f$n_params, em$n_params)
})

test_that("a means-only tie keeps a variance per occasion", {
  X <- .status_sim("continuous")
  f <- .fit_s(X, "continuous", measurement_invariance = "partial",
              invariant_statuses = 1, invariant_params = "means",
              standard_errors = FALSE)
  m1 <- f$mm$models[[1]]$parameters; m2 <- f$mm$models[[2]]$parameters
  expect_equal(unname(m1$means[1, ]), unname(m2$means[1, ]))
  expect_gt(max(abs(m1$covariances[1, ] - m2$covariances[1, ])), 1e-4)
  # Means: 5 tied + 20 free; variances: 30 free; + 2 + 6.
  expect_equal(as.integer(f$n_params), 25L + 30L + 8L)
})

test_that("the printout names the tied statuses", {
  X <- .status_sim()
  f <- .fit_s(X, measurement_invariance = "partial", invariant_statuses = 1,
              standard_errors = FALSE)
  expect_output(print(f), "status 1 items equal over time")
  expect_output(summary(f), "only for status 1, held equal across occasions")
  expect_output(measurement_summary(f), "Status 1: the same values")
})

test_that("a constraint table ties a status at some occasions only", {
  X <- .status_sim()
  cn <- data.frame(block = rep(1:2, 5), item = rep(1:5, each = 2), class = 1,
                   label = paste0("a", rep(1:5, each = 2)))
  tab <- .fit_s(X, measurement_invariance = "partial", constraints = cn,
                standard_errors = FALSE)
  sho <- .fit_s(X, measurement_invariance = "partial", invariant_statuses = 1,
                standard_errors = FALSE)
  # With two occasions the table and the shortcut are the same model.
  expect_equal(tab$metrics$ll, sho$metrics$ll, tolerance = 1e-8)
  expect_identical(tab$n_params, sho$n_params)
  expect_output(print(tab), "5 status-item cells tied by `constraints`")

  bad <- function(cn, ...) expect_error(.fit_s(X,
    measurement_invariance = "partial", constraints = cn, ...))
  bad(transform(cn, label = "a"))                       # one label, many items
  bad(cn[1, ])                                          # a single occasion
  bad(transform(cn, value = 0.5))                       # fixed values
  bad(cn, invariant_statuses = 1)                       # two specifications
})

test_that("invalid requests are refused", {
  X <- .status_sim()
  expect_error(.fit_s(X, invariant_statuses = 1), "partial")
  expect_error(.fit_s(X, measurement_invariance = "partial",
                      invariant_statuses = 4), "between 1 and 3")
  expect_error(.fit_s(X, measurement_invariance = "partial",
                      invariant_statuses = 1, invariant_params = "means"),
               "continuous items only")
  expect_error(.fit_s(X, measurement_invariance = "partial",
                      invariant_params = "means"), "invariant_statuses")
})
