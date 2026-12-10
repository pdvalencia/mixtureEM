# The Dirichlet prior on a categorical outcome with covariates
# (R/distal_cat_prior.R): its derivatives, its reduction to the outcome
# without covariates, and agreement between the M-step that maximises it and
# the objective the finish and the standard errors price.

.dcp_data <- function(seed = 3, n = 300) {
  set.seed(seed)
  cl <- sample(2, n, TRUE, c(.6, .4))
  X  <- matrix(rbinom(n * 5, 1, c(.8, .2)[rep(cl, 5)]), n)
  v  <- round(rnorm(n), 1)                  # repeated values: fewer patterns
  u  <- vapply(seq_len(n), function(i) sample(3, 1, prob = if (cl[i] == 1)
    c(.6, .3, .1) else c(.2, .3, .5)), 1L)
  u[sample(n, 30)] <- NA
  list(X = X, v = data.frame(v = v), u = u)
}

test_that("the prior's gradient and Hessian are its value's derivatives", {
  d <- .dcp_data()
  for (sl in c("pooled", "class_specific")) {
    f <- suppressMessages(fit_mixture(d$X, n_classes = 2, measurement = "binary",
                                      outcome = d$u, outcome_type = "categorical",
                                      outcome_covariates = d$v, slopes = sl,
                                      n_steps = 1, n_init = 2, random_state = 1))
    sm <- f$sm
    s  <- .distal_cat_prior_setup(sm, f$Y)
    expect_false(is.null(s))
    # Patterns over the cases that observe the outcome only.
    expect_equal(nrow(s$Zp), length(unique(d$v$v[!is.na(d$u)])))
    th <- .qn_pack_sm(sm)$par
    val <- function(x) .distal_cat_prior_value(.qn_unpack_sm(sm, x), s)
    h  <- 1e-5
    fd <- vapply(seq_along(th), function(j) {
      e <- numeric(length(th)); e[j] <- h
      (val(th + e) - val(th - e)) / (2 * h)
    }, 1)
    dv <- .distal_cat_prior_derivs(sm, s)
    expect_equal(dv$g, fd, tolerance = 1e-6)
    Hfd <- vapply(seq_along(th), function(j) {
      e <- numeric(length(th)); e[j] <- h
      (.distal_cat_prior_derivs(.qn_unpack_sm(sm, th + e), s)$g -
         .distal_cat_prior_derivs(.qn_unpack_sm(sm, th - e), s)$g) / (2 * h)
    }, numeric(length(th)))
    expect_equal(dv$H, Hfd, tolerance = 1e-6)
    expect_equal(dv$h, diag(dv$H), tolerance = 1e-12)
  }
})

test_that("with a constant covariate the prior is the outcome's without covariates", {
  d <- .dcp_data()
  f0 <- suppressMessages(fit_mixture(d$X, n_classes = 2, measurement = "binary",
                                     outcome = d$u, outcome_type = "categorical",
                                     n_steps = 1, n_init = 2, random_state = 1))
  sm <- f0$sm
  s0 <- .distal_cat_prior_setup(sm, f0$Y)
  # The same intercepts, a slope of 0.7 on a covariate fixed at 0.
  smc <- sm
  smc$parameters$beta_pooled <- cbind(sm$parameters$beta_pooled, 0.7)
  class(smc) <- setdiff(class(sm), "distal_categorical")
  sc <- .distal_cat_prior_setup(smc, cbind(f0$Y, 0))
  expect_equal(nrow(sc$Zp), 1L)
  expect_equal(.distal_cat_prior_value(smc, sc), .distal_cat_prior_value(sm, s0),
               tolerance = 1e-12)
})

test_that("a one-step fit stands at the maximum of the penalised objective it reports", {
  d <- .dcp_data(seed = 8)
  for (sl in c("pooled", "class_specific")) {
    f <- suppressMessages(fit_mixture(d$X, n_classes = 2, measurement = "binary",
                                      outcome = d$u, outcome_type = "categorical",
                                      outcome_covariates = d$v, slopes = sl,
                                      n_steps = 1, n_init = 3, random_state = 2))
    pr <- .qn_mixture_problem(f, f$data, f$Y)
    th <- pr$par
    js <- pr$lay$idx$sm
    g  <- vapply(js, function(j) {
      h <- 1e-5 * max(1, abs(th[j])); e <- numeric(length(th)); e[j] <- h
      (pr$value(th + e) - pr$value(th - e)) / (2 * h)
    }, 1)
    expect_lt(max(abs(g)), 1e-3)
    # and the prior is part of it: without it the gradient is not zero.
    nop <- function(x) sum(pr$w %||% 1 * pr$case_ll(x)) + pr$prior_em(x)
    g0 <- vapply(js, function(j) {
      h <- 1e-5 * max(1, abs(th[j])); e <- numeric(length(th)); e[j] <- h
      (nop(th + e) - nop(th - e)) / (2 * h)
    }, 1)
    expect_gt(max(abs(g0)), 1e-2)
  }
})
