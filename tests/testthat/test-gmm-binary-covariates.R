# fit_gmm(family = "binomial") with `growth_predictors` and `fix`: growth
# factors regressed on case-level covariates, and growth-factor variances held
# at a value in a given class (R/gmm_binary.R).

.bgc_q <- function(e) suppressMessages(suppressWarnings(e))

# Two classes, intercept and slope regressed on x1 (class-specific) and x2.
.bgc_sim <- function(n = 300, seed = 1, ts = 0:3) {
  set.seed(seed)
  x  <- cbind(x1 = rnorm(n), x2 = rbinom(n, 1, .4))
  cl <- sample(1:2, n, TRUE, c(.45, .55))
  mu <- rbind(c(-1.5, .6), c(1, -.4))
  G  <- list(rbind(c(.8, .3), c(.2, 0)), rbind(c(-.5, .3), c(-.1, 0)))
  b  <- cbind(rnorm(n, 0, 1.1), rnorm(n, 0, .3))
  a  <- mu[cl, ] + t(vapply(seq_len(n), function(i)
    as.vector(G[[cl[i]]] %*% x[i, ]), numeric(2))) + b
  eta <- outer(a[, 1], rep(1, length(ts))) + outer(a[, 2], ts)
  list(y = matrix(rbinom(length(eta), 1, plogis(eta)), n), x = x)
}

.bgc_state <- function(d, eq = TRUE, psi = "equal", fixed = NULL, Q = 9,
                       re = "intercept_slope") {
  ms <- binary_growth_model(2, .lcga_design(0:3, 1), random_effects = re,
                            psi = psi, n_quadrature = Q,
                            growth_covariates = d$x,
                            growth_covariates_equal = eq, psi_fixed = fixed)
  ms$bayes_constants <- list(categorical = 0, latent = 0, variances = 0)
  ms <- init_params(ms, d$y, NULL, random_state = 2)
  set.seed(2)
  .bg_set_gamma(ms, stats::rnorm(length(.bg_gamma_par(ms)), 0, .4))
}

test_that("each case's likelihood is the integral at its own covariates", {
  d <- .bgc_sim(n = 40)
  d$y[3, 2] <- NA
  ms <- .bgc_state(d, eq = FALSE, Q = 40, re = "intercept")
  ll <- log_likelihood(ms, d$y)
  gh <- .gauss_hermite(60)
  for (i in c(1, 3, 17)) for (k in 1:2) {
    a <- ms$parameters$coefs[k, ] +
      as.vector(ms$parameters$gamma[[k]] %*% d$x[i, ])
    s <- ms$parameters$chol[[k]][1, 1]
    o <- !is.na(d$y[i, ])
    v <- vapply(gh$z, function(z) {
      eta <- a[1] + s * z + a[2] * (0:3)
      prod(stats::dbinom(d$y[i, o], 1, stats::plogis(eta[o])))
    }, 0)
    expect_equal(ll[i, k], log(sum(gh$w * v)), tolerance = 1e-8)
  }
  # With every regression at zero the covariates change nothing.
  m0 <- .bg_set_gamma(ms, 0 * .bg_gamma_par(ms))
  plain <- binary_growth_model(2, .lcga_design(0:3, 1), "intercept",
                               n_quadrature = 40)
  plain$parameters <- m0$parameters[c("coefs", "psi_par", "chol", "psi")]
  expect_equal(log_likelihood(m0, d$y), log_likelihood(plain, d$y),
               tolerance = 1e-12)
})

test_that("the M-step's derivatives are those of its objective", {
  d <- .bgc_sim(n = 120, seed = 3)
  fx <- list(matrix(NA_real_, 2, 2), matrix(c(NA, 0, 0, 0), 2))
  for (cs in list(list(TRUE, "equal", NULL), list(FALSE, "free", fx),
                  list(FALSE, "equal", fx))) {
    ms  <- .bgc_state(d, cs[[1]], cs[[2]], cs[[3]])
    pat <- .bg_units(ms, d$y)
    lj  <- sweep(log_likelihood(ms, d$y), 2, log(c(.4, .6)), "+")
    R   <- rowsum(exp(lj - logsumexp(lj, MARGIN = 1)), pat$idx, reorder = TRUE)
    cls <- .bg_class_lps(ms, pat)
    cells <- lapply(1:2, function(k) {
      G <- cls[[k]]$H * R[, k]
      list(Z = cls[[k]]$Z, G = G, unit = TRUE,
           v0 = sum(G * sweep(cls[[k]]$lp, 2L, cls[[k]]$lw)))
    })
    pr  <- .lcga_prior_rows(ms, .lcga_marginal(d$y, NULL))
    ng  <- length(.bg_gamma_par(ms))
    th  <- c(as.vector(ms$parameters$coefs), .bg_gamma_par(ms),
             ms$parameters$psi_par)
    put <- function(t) {
      s <- ms
      s$parameters$coefs[] <- matrix(t[1:4], 2)
      s <- .bg_set_gamma(s, t[4 + seq_len(ng)])
      .bg_set_psi(s, t[-seq_len(4 + ng)])
    }
    cur <- .bg_q(ms, cells, pr, deriv = TRUE, pat = pat, at_cells = TRUE)
    expect_equal(cur$value, .bg_q(ms, cells, pr, pat = pat), tolerance = 1e-10)
    fd <- vapply(seq_along(th), function(j) {
      a <- th; a[j] <- a[j] + 1e-5; b <- th; b[j] <- b[j] - 1e-5
      (.bg_q(put(a), cells, pr, pat = pat) - .bg_q(put(b), cells, pr, pat = pat)) / 2e-5
    }, 0)
    expect_equal(cur$g, fd, tolerance = 1e-6)
    Hd <- vapply(seq_along(th), function(j) {
      a <- th; a[j] <- a[j] + 1e-5; b <- th; b[j] <- b[j] - 1e-5
      (.bg_q(put(a), cells, pr, TRUE, pat)$g - .bg_q(put(b), cells, pr, TRUE, pat)$g) / 2e-5
    }, th)
    expect_equal(cur$H, -(Hd + t(Hd)) / 2, tolerance = 1e-6)
  }
})

test_that("EM climbs and the finish's scores are exact with covariates", {
  d <- .bgc_sim(n = 150, seed = 4)
  d$y[sample(length(d$y), 30)] <- NA
  ms <- .bgc_state(d, eq = FALSE, Q = 7)
  w <- c(.5, .5); prev <- -Inf
  for (it in 1:10) {
    lj  <- sweep(log_likelihood(ms, d$y), 2, log(w), "+")
    tot <- sum(logsumexp(lj, MARGIN = 1))
    expect_gte(tot, prev - 1e-8)
    prev <- tot
    resp <- exp(lj - logsumexp(lj, MARGIN = 1))
    w  <- colMeans(resp)
    ms <- m_step(ms, d$y, resp)
  }
  for (eq in c(TRUE, FALSE)) {
    f <- .bgc_q(fit_gmm(d$y, times = 4, family = "binomial", n_quadrature = 5,
                        growth_predictors = d$x, growth_predictors_equal = eq,
                        n_init = 1, random_state = 1, n_cores = 1))
    pr <- .qn_mixture_problem(f, f$data, NULL)
    an <- .qn_mixture_scores(pr$unpack(pr$par), pr$lay, f$data, NULL)$S
    fd <- .qn_fd_scores(pr$case_ll, pr$par, seq_along(pr$par))
    expect_equal(an, fd, tolerance = 1e-6)
  }
})

test_that("a fit with growth predictors reports, counts and predicts them", {
  d <- .bgc_sim(n = 300, seed = 5)
  f <- .bgc_q(fit_gmm(d$y, times = 4, n_classes = 2, family = "binomial",
                      growth_predictors = d$x, growth_predictors_equal = FALSE,
                      n_quadrature = 9, n_init = 2, random_state = 1,
                      n_cores = 1))
  # 4 means, 2 x 2 x 2 regressions, 3 covariance elements, 1 class logit.
  expect_equal(attr(logLik(f), "df"), 16)
  expect_length(f$growth$coefficients, 2)
  expect_equal(dimnames(f$growth$coefficients[[1]]),
               list(c("intercept", "linear"), c("x1", "x2")))
  ge <- .bgc_q(growth_estimates(f, se = "hessian"))
  rg <- ge[ge$parameter == "growth_regression", ]
  expect_equal(nrow(rg), 8)
  expect_true(all(is.finite(rg$se) & rg$se > 0))
  # The reported log-likelihood is the likelihood of the reported parameters
  # (the classes were re-sorted, and their regressions went with them).
  ll <- sum(logsumexp(sweep(log_likelihood(f$mm, f$data), 2, log(f$weights),
                            "+"), MARGIN = 1))
  expect_equal(ll, f$metrics$ll, tolerance = 1e-6)
  p <- predict(f, newdata = cbind(as.data.frame(f$data), d$x), type = "posterior")
  expect_equal(unname(as.matrix(p)), unname(exp(f$log_resp)), tolerance = 1e-8)
  # The fitted curves are at the covariates' means.
  xb <- colMeans(d$x)
  at <- t(vapply(1:2, function(k) {
    a <- f$mm$parameters$coefs[k, ] + as.vector(f$mm$parameters$gamma[[k]] %*% xb)
    stats::plogis(as.vector(.lcga_design(0:3, 1) %*% a))
  }, numeric(4)))
  expect_equal(f$growth$fitted_at_mean, at, tolerance = 1e-10)
  expect_output(print(f), "GROWTH FACTORS ON COVARIATES")
})

test_that("fixed variances stay fixed, are not counted, and follow their class", {
  d <- .bgc_sim(n = 300, seed = 6)
  fix <- data.frame(parameter = c("growth_variance", "growth_covariance"),
                    item = c("linear", "intercept with linear"),
                    class = 2, value = 0)
  f <- .bgc_q(fit_gmm(d$y, times = 4, n_classes = 2, family = "binomial",
                      psi = "free", fix = fix, growth_predictors = d$x,
                      n_quadrature = 9, n_init = 2, random_state = 1,
                      n_cores = 1))
  # 4 means, 4 shared regressions, 3 + 1 covariance elements, 1 class logit.
  expect_equal(attr(logLik(f), "df"), 13)
  k <- f$growth$fix$class[1]
  expect_equal(f$mm$parameters$psi[[k]][2, 2], 0)
  expect_equal(f$mm$parameters$psi[[k]][1, 2], 0)
  expect_gt(f$mm$parameters$psi[[3 - k]][2, 2], 0)
  ge <- .bgc_q(growth_estimates(f, se = "hessian"))
  fixed <- ge$parameter == "growth_variance" & ge$item == "linear" & ge$class == k
  expect_equal(ge$estimate[fixed], 0)
})

test_that("replicates are drawn at each case's own covariates", {
  x  <- cbind(x1 = rep(c(-2, 2), each = 2000))
  ms <- binary_growth_model(1, .lcga_design(0:3, 1), random_effects = "intercept",
                            n_quadrature = 5, growth_covariates = x)
  ms$parameters$coefs <- matrix(c(0, 0), 1)
  ms$parameters$gamma <- list(matrix(c(1, 0), 2, 1))
  ms <- .bg_set_psi(ms, .5)
  set.seed(1)
  Y <- generate_synthetic_data(ms, rep(1L, 4000), 4000)
  # Log-odds about -2 and +2 on average: well apart.
  expect_lt(mean(Y[x[, 1] < 0, ]), 0.2)
  expect_gt(mean(Y[x[, 1] > 0, ]), 0.8)
  expect_error(generate_synthetic_data(ms, rep(1L, 10), 10), "one case per")
})

test_that("the binary forms of growth_predictors and fix are checked", {
  d <- .bgc_sim(n = 60)
  expect_error(fit_gmm(d$y, times = 4, family = "binomial",
                       random_effects = "none", growth_predictors = d$x),
               "need random effects")
  expect_error(fit_gmm(d$y, times = 4, family = "binomial", n_classes = 2,
                       fix = data.frame(parameter = "growth_variance",
                                        item = "linear", class = 1, value = .5)),
               "zero, the variance of intercept")
  expect_error(fit_gmm(d$y, times = 4, family = "binomial", n_classes = 2,
                       psi = "variances",
                       fix = data.frame(parameter = "growth_variance",
                                        item = "intercept", class = 1, value = 1)),
               "psi = \"equal\" or \"free\"")
})

test_that("growth predictors are integrated on nodes centred on each case", {
  d <- .bgc_sim(n = 300, seed = 7)
  f <- .bgc_q(fit_gmm(d$y, times = 4, n_classes = 2, family = "binomial",
                      growth_predictors = d$x, n_init = 2, random_state = 1,
                      n_cores = 1))
  expect_true(f$mm$adaptive)
  expect_equal(f$mm$n_quadrature, 10L)
  expect_equal(f$growth$n_quadrature, 30)
  # Rescored on the shared principal-axis rule at 40, the integral holds.
  expect_lt(abs(f$growth$quadrature_check$difference), 0.01)
  expect_equal(f$growth$quadrature_check$nodes, 40L)
})

test_that("growth factors at the edge of their range are noted, not warned", {
  d  <- .bgc_sim(n = 60, seed = 5)
  ms <- .bgc_state(d, eq = FALSE, psi = "free")
  L  <- list(t(chol(matrix(c(1.2, -.1, -.1, .15), 2))),
             matrix(c(1.5, -.2, 0, 0), 2))              # class 2: rank 1
  ms <- .bg_set_psi(ms, .bg_psi_unmap(ms, L))
  edge <- .bg_psi_edge(ms)
  expect_length(edge, 1L)
  expect_match(edge, "class 2's growth factors")
  expect_match(edge, "correlation is -1.000", fixed = TRUE)
  # A variance the user fixed at zero is a choice, not an edge.
  fx <- list(matrix(NA_real_, 2, 2), matrix(c(NA, 0, 0, 0), 2))
  mf <- .bgc_state(d, eq = FALSE, psi = "free", fixed = fx)
  expect_length(.bg_psi_edge(mf), 0L)
  out <- capture.output(.print_gmm_boundary_note(list(growth = list(psi_edge = edge))))
  expect_true(any(grepl("NOTE - growth factors at the edge", out, fixed = TRUE)))
})
