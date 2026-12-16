# fit_mixture_regression() (R/mixture_regression.R): mixture regression on
# long data. Oracles: stats::glm() at one class, flexmix's mixture of linear
# regressions, the package's own self-consistency (missing outcome rows and
# dropped rows give one fit; the finish's scores are derivatives of the
# objective it climbs).

.mr_q <- function(e) suppressMessages(suppressWarnings(e))
.mr_off <- list(latent = 0, categorical = 0, poisson = 0, variances = 0)

.mr_long <- function(n = 200, T = 4, seed = 1) {
  set.seed(seed)
  d <- data.frame(id = rep(seq_len(n), each = T), age = rep(seq_len(T) - 1, n),
                  w = rnorm(n * T))
  z <- rnorm(n)
  cl <- ifelse(runif(n) < plogis(0.3 + 0.8 * z), 1L, 2L)
  d$z <- z[d$id]
  k <- cl[d$id]
  d$y <- c(0, 2)[k] + c(0.4, -0.3)[k] * d$age + 0.5 * d$w + rnorm(n * T, 0, c(1, 0.6)[k])
  d$b <- rbinom(n * T, 1, plogis(c(-1, 1)[k] + c(0.3, -0.4)[k] * d$age))
  d$u <- rpois(n * T, exp(c(0.2, 1.1)[k] + 0.1 * d$age))
  d
}

test_that("one class is the generalised linear model", {
  d <- .mr_long()
  for (f in list(list("y", "gaussian"), list("b", "binomial"), list("u", "poisson"))) {
    out <- stats::setNames(list(list(family = f[[2]], by_class = ~ age + w)), f[[1]])
    fit <- .mr_q(fit_mixture_regression(d, out, n_classes = 1, id = "id", n_init = 1,
                                        bayes_constants = .mr_off, n_cores = 1))
    g <- stats::glm(stats::reformulate(c("age", "w"), f[[1]]), data = d,
                    family = f[[2]])
    b <- fit$mm$parameters$out[[f[[1]]]]$beta[1, ]
    expect_equal(unname(b), unname(stats::coef(g)), tolerance = 1e-6, label = f[[2]])
    # glm's gaussian log-likelihood uses the ML variance, as the mixture does
    expect_equal(fit$metrics$ll, as.numeric(stats::logLik(g)), tolerance = 1e-6,
                 label = f[[2]])
    se <- measurement_estimates(fit, se = "hessian")
    se <- se$se[se$parameter == "coefficient"]
    expect_equal(se, unname(sqrt(diag(stats::vcov(g)))),
                 tolerance = if (f[[2]] == "gaussian") 2e-2 else 1e-4, label = f[[2]])
  }
})

test_that("a two-class mixture of linear regressions matches flexmix", {
  skip_if_not_installed("flexmix")
  set.seed(3)
  n <- 400
  x <- rnorm(n)
  cl <- sample(1:2, n, TRUE)
  d <- data.frame(x = x, y = c(1, -1)[cl] + c(2, -1)[cl] * x + rnorm(n, 0, 0.5))
  fit <- .mr_q(fit_mixture_regression(d, list(y = list(family = "gaussian",
    by_class = ~ x)), n_classes = 2, n_init = 10, random_state = 1,
    bayes_constants = .mr_off, n_cores = 1))
  fm <- flexmix::flexmix(y ~ x, data = d, k = 2,
                         control = list(tolerance = 1e-12, iter.max = 2000),
                         cluster = ifelse(fit$log_resp[, 1] > log(0.5), 1L, 2L))
  # flexmix's Gaussian standard deviation divides by the residual degrees of
  # freedom, not the class's weight, so its fit is not the maximum and sits
  # slightly below it; the coefficients agree closely.
  expect_gte(fit$metrics$ll, fm@logLik - 1e-8)
  expect_lt(fit$metrics$ll - fm@logLik, 0.01)
  b <- fit$mm$parameters$out$y$beta
  pf <- flexmix::parameters(fm)
  expect_equal(unname(b), unname(t(pf[c("coef.(Intercept)", "coef.x"), ])),
               tolerance = 1e-3)
})

test_that("a missing outcome value drops that value only", {
  d <- .mr_long(n = 150)
  set.seed(5)
  d$y[sample(nrow(d), 60)] <- NA
  out <- list(y = list(family = "gaussian", by_class = ~ age, shared = ~ w),
              b = list(family = "binomial", by_class = ~ age))
  f1 <- .mr_q(fit_mixture_regression(d, out, n_classes = 2, id = "id", n_init = 5,
                                     random_state = 2, n_cores = 1))
  # The same likelihood from the outcomes on separate rows: y's rows and b's
  # rows stacked, each carrying NA for the other outcome.
  d2 <- rbind(transform(d, b = NA), transform(d, y = NA))
  d2 <- d2[order(d2$id), ]
  f2 <- .mr_q(fit_mixture_regression(d2, out, n_classes = 2, id = "id", n_init = 5,
                                     random_state = 2, n_cores = 1))
  expect_equal(f1$metrics$ll, f2$metrics$ll, tolerance = 1e-8)
  expect_equal(f1$metrics$n_params, 2 * 2 + 1 + 2 + 2 * 2 + 1)
  # A row with a missing predictor is dropped with a message.
  d3 <- d; d3$age[1:3] <- NA
  expect_message(fit_mixture_regression(d3, out, n_classes = 2, id = "id",
                                        n_init = 1, n_cores = 1),
                 "3 row\\(s\\) dropped")
})

test_that("the finish's scores are derivatives of the case log-likelihood", {
  d <- .mr_long(n = 120)
  d$y[c(2, 9, 30)] <- NA
  d$y2 <- d$y + rnorm(nrow(d))
  fit <- .mr_q(fit_mixture_regression(d, list(
    y = list(family = "gaussian", by_class = ~ age, shared = ~ w),
    b = list(family = "binomial", by_class = ~ age),
    u = list(family = "poisson", by_class = ~ 1, shared = ~ age),
    y2 = list(family = "gaussian", by_class = ~ 1, variance = "shared")),
    n_classes = 2, id = "id", predictors = ~ z, n_init = 3, random_state = 1,
    n_cores = 1))
  pr <- .qn_mixture_problem(fit, fit$data, fit$Y)
  expect_false(is.null(pr))
  set.seed(11)
  for (par in list(pr$par, pr$par + rnorm(length(pr$par), sd = 0.05))) {
    an <- .qn_mixture_scores(pr$unpack(par), pr$lay, fit$data, pr$Yp)
    expect_false(is.null(an))
    fd <- .qn_fd_scores(pr$case_ll, par, seq_along(par))
    expect_lt(max(abs(an$S - fd)), 1e-5)
  }
  # The fit reproduces its own log-likelihood from the packed point.
  expect_equal(sum(pr$case_ll(pr$par)), fit$metrics$ll, tolerance = 1e-8)
})

test_that("inputs are checked with one-line messages", {
  d <- .mr_long(n = 50)
  expect_error(fit_mixture_regression(d, list(y = list(family = "gamma")), id = "id"),
               "`family` must be one of")
  expect_error(fit_mixture_regression(d, list(y = list(family = "binomial")), id = "id"),
               "needs 0/1")
  expect_error(fit_mixture_regression(d, list(y = list(family = "gaussian",
    by_class = ~ age, shared = ~ age)), id = "id"), "in both")
  expect_error(fit_mixture_regression(d, list(y = list(family = "gaussian")),
                                      id = "id", predictors = ~ age),
               "same on all of a person's rows")
  expect_error(fit_mixture_regression(d, list(y = list(family = "gaussian",
    by_clas = ~ age)), id = "id"), "unknown entry")
  expect_error(fit_mixture_regression(d, list(nope = list(family = "gaussian")),
                                      id = "id"), "not found")
})

test_that("print, summary and the follow-up steps work on the fit", {
  d <- .mr_long(n = 100)
  fit <- .mr_q(fit_mixture_regression(d, list(y = list(family = "gaussian",
    by_class = ~ age)), n_classes = 2, id = "id", n_init = 3, random_state = 1,
    n_cores = 1))
  expect_output(print(fit), "Mixture regression: 2 classes, 100 people, 400 rows")
  expect_s3_class(measurement_summary(fit), "data.frame")
  pdf(NULL); expect_silent(plot(fit)); grDevices::dev.off()
  expect_length(class_assignments(fit), 100)
  P <- d[!duplicated(d$id), ]
  f2 <- .mr_q(add_covariates(fit, P["z"]))
  expect_output(print(f2), "step-3 model added")
  expect_equal(f2$step1_metrics$ll, fit$metrics$ll)
})

test_that("a Gaussian outcome's per-person moments give the row-wise fit", {
  # Far from 0 (cancellation), missing values, a shared variance and a second
  # outcome: the moment route and the row route are the same arithmetic.
  d <- .mr_long(n = 120, T = 5, seed = 4)
  d$y <- d$y + 30
  d$y[c(3, 17, 40, 41, 42)] <- NA
  d$y2 <- 2 + 0.3 * d$age + rnorm(nrow(d))
  outs <- list(y = list(family = "gaussian", by_class = ~ age, shared = ~ w,
                        variance = "shared"),
               y2 = list(family = "gaussian", by_class = ~ age))
  fit_with <- function(on) {
    old <- options(mixtureEM.mr_moments = on)
    on.exit(options(old))
    .mr_q(fit_mixture_regression(d, outs, n_classes = 2, id = "id",
      predictors = ~ z, n_init = 2, random_state = 1, n_cores = 1))
  }
  a <- fit_with(TRUE); b <- fit_with(FALSE)
  expect_false(is.null(a$mm$spec$out$y$mom))
  expect_null(b$mm$spec$out$y$mom)
  expect_equal(a$metrics$ll, b$metrics$ll, tolerance = 1e-10)
  ea <- measurement_estimates(a); eb <- measurement_estimates(b)
  expect_equal(ea$estimate, eb$estimate, tolerance = 1e-8)
  expect_equal(ea$se, eb$se, tolerance = 1e-8)
  R <- exp(a$log_resp)
  mb <- a$mm
  for (o in names(mb$spec$out)) mb$spec$out[[o]]$mom <- NULL
  expect_equal(log_likelihood(a$mm, a$data), log_likelihood(mb, a$data), tolerance = 1e-10)
  expect_equal(.qn_mixreg_scores(a$mm, a$data, R), .qn_mixreg_scores(mb, a$data, R),
               tolerance = 1e-10)
})

test_that("binomial and Poisson outcomes on design points give the row-wise fit", {
  # A hazard's risk set (rows stop after the event), a shared person-level
  # factor (the joint M-step) and a count with missing cells (the per-class
  # M-step), under the default priors: the design-point route and the row
  # route are the same sums.
  set.seed(21)
  n <- 150; cl <- sample(1:2, n, TRUE)
  g2 <- rbinom(n, 1, 0.3)
  L <- lapply(seq_len(n), function(i) {
    h <- plogis(c(-2, -0.5)[cl[i]] + c(0.3, -0.2)[cl[i]] * (1:6) + 0.5 * g2[i])
    ev <- rbinom(6, 1, h); last <- if (any(ev == 1)) which(ev == 1)[1] else 6
    data.frame(id = i, t = 1:last, g2 = g2[i], y = ev[1:last])
  })
  d <- do.call(rbind, L)
  d$u <- rpois(nrow(d), exp(c(0.2, 1)[cl[d$id]] + 0.1 * d$t))
  d$u[sample(nrow(d), 25)] <- NA
  outs <- list(y = list(family = "binomial", by_class = ~ t, shared = ~ g2),
               u = list(family = "poisson", by_class = ~ t))
  fit_with <- function(on) {
    old <- options(mixtureEM.mr_points = on)
    on.exit(options(old))
    .mr_q(fit_mixture_regression(d, outs, n_classes = 2, id = "id", n_init = 3,
                                 random_state = 1, n_cores = 1))
  }
  a <- fit_with(TRUE); b <- fit_with(FALSE)
  expect_equal(a$mm$spec$out$y$pts$P, 12L)
  expect_equal(a$mm$spec$out$u$pts$P, 6L)
  expect_null(b$mm$spec$out$y$pts)
  expect_equal(a$metrics$ll, b$metrics$ll, tolerance = 1e-10)
  ea <- measurement_estimates(a, se = "hessian")
  eb <- measurement_estimates(b, se = "hessian")
  expect_equal(ea$estimate, eb$estimate, tolerance = 1e-6)
  expect_equal(ea$se, eb$se, tolerance = 1e-6)
  # At one point, every piece the fit is built from.
  R <- exp(a$log_resp)
  mb <- a$mm
  for (o in names(mb$spec$out)) mb$spec$out[[o]]$pts <- NULL
  expect_equal(log_likelihood(a$mm, a$data), log_likelihood(mb, a$data), tolerance = 1e-12)
  expect_equal(.mr_log_prior(a$mm), .mr_log_prior(mb), tolerance = 1e-12)
  expect_equal(.mr_prior_gh(a$mm), .mr_prior_gh(mb), tolerance = 1e-10)
  expect_equal(.qn_mixreg_scores(a$mm, a$data, R), .qn_mixreg_scores(mb, a$data, R),
               tolerance = 1e-12)
  ma <- a$mm
  for (o in names(ma$parameters$out))
    ma$parameters$out[[o]]$beta <- 0.8 * ma$parameters$out[[o]]$beta
  mc <- ma
  for (o in names(mc$spec$out)) mc$spec$out[[o]]$pts <- NULL
  expect_equal(m_step(ma, a$data, R)$parameters, m_step(mc, a$data, R)$parameters,
               tolerance = 1e-10)
  # predict() on new rows ignores the fitted rows' points
  P <- predict(a, newdata = d[d$id <= 5, ], type = "posterior")
  expect_equal(unname(P), unname(exp(a$log_resp[1:5, ])), tolerance = 1e-10)
})

# Categorical and overdispersed outcomes on the .mr_long() rows.
.mr_long_cat <- function(n = 150, seed = 2) {
  d <- .mr_long(n = n, seed = seed)
  set.seed(seed + 10)
  k <- ifelse(d$b == 1, 1, 0) + 1
  d$o <- cut(d$y + rnorm(nrow(d)), c(-Inf, 0, 1.5, 3, Inf), labels = FALSE)
  d$v <- stats::rnbinom(nrow(d), size = 2, mu = exp(0.5 + 0.2 * d$age))
  d
}

test_that("one class of the new families is the single-group model", {
  skip_if_not_installed("MASS")
  d <- .mr_long_cat()
  one <- function(out) .mr_q(fit_mixture_regression(d, out, n_classes = 1, id = "id",
    n_init = 1, bayes_constants = .mr_off, n_cores = 1))
  # cumulative logit = proportional odds, logit P(y <= j) = zeta_j - x'b
  f <- one(list(o = list(family = "ordinal", by_class = ~ age + w)))
  po <- MASS::polr(factor(o) ~ age + w, data = d, method = "logistic",
                   control = list(reltol = 1e-14, maxit = 1000))
  p <- f$mm$parameters$out$o$beta[1, ]
  expect_equal(unname(p[1:3]), unname(po$zeta), tolerance = 1e-5)
  expect_equal(unname(p[4:5]), unname(stats::coef(po)), tolerance = 1e-5)
  expect_equal(f$metrics$ll, as.numeric(stats::logLik(po)), tolerance = 1e-7)
  # negative binomial: alpha = 1 / theta
  f <- one(list(v = list(family = "negbin", by_class = ~ age)))
  nb <- MASS::glm.nb(v ~ age, data = d)
  expect_equal(unname(f$mm$parameters$out$v$beta[1, ]), unname(stats::coef(nb)),
               tolerance = 1e-5)
  expect_equal(f$mm$parameters$out$v$alpha, 1 / nb$theta, tolerance = 1e-4)
  expect_equal(f$metrics$ll, as.numeric(stats::logLik(nb)), tolerance = 1e-7)
  # nominal: multinomial logit against the first category
  skip_if_not_installed("nnet")
  f <- one(list(o = list(family = "nominal", by_class = ~ age)))
  mn <- nnet::multinom(factor(o) ~ age, data = d, trace = FALSE, reltol = 1e-12,
                       maxit = 1000)
  expect_equal(f$metrics$ll, as.numeric(stats::logLik(mn)), tolerance = 1e-6)
  b <- f$mm$parameters$out$o$beta[1, ]
  expect_equal(unname(b), as.vector(t(stats::coef(mn))), tolerance = 1e-3)
})

test_that("two categories reduce every categorical family to the binary model", {
  d <- .mr_long_cat()
  fit_one <- function(fam) .mr_q(fit_mixture_regression(d, stats::setNames(list(
    list(family = fam, by_class = ~ age)), "b"), n_classes = 2, id = "id",
    n_init = 4, random_state = 3, bayes_constants = .mr_off, n_cores = 1))
  ll <- vapply(c("binomial", "nominal", "ordinal", "ordinal_adjacent"),
               function(f) fit_one(f)$metrics$ll, numeric(1))
  expect_equal(unname(ll[-1]), rep(unname(ll[1]), 3), tolerance = 1e-8)
})

test_that("the new families' scores are derivatives of the case log-likelihood", {
  d <- .mr_long_cat(n = 100)
  d$o[c(3, 8, 40)] <- NA
  d$o2 <- d$o
  fit <- .mr_q(fit_mixture_regression(d, list(
    o = list(family = "ordinal", by_class = ~ age, shared = ~ w),
    o2 = list(family = "ordinal_adjacent", by_class = ~ 0 + age, shared = ~ 1),
    b = list(family = "nominal", by_class = ~ age),
    v = list(family = "negbin", by_class = ~ age)),
    n_classes = 2, id = "id", predictors = ~ z, n_init = 2, random_state = 1,
    n_cores = 1))
  expect_output(print(fit), "cumulative logit")
  pr <- .qn_mixture_problem(fit, fit$data, fit$Y)
  set.seed(12)
  for (par in list(pr$par, pr$par + rnorm(length(pr$par), sd = 0.03))) {
    an <- .qn_mixture_scores(pr$unpack(par), pr$lay, fit$data, pr$Yp)
    fd <- .qn_fd_scores(pr$case_ll, par, seq_along(par))
    expect_lt(max(abs(an$S - fd)), 1e-5)
  }
  expect_equal(sum(pr$case_ll(pr$par)), fit$metrics$ll, tolerance = 1e-8)
  e <- measurement_estimates(fit)
  expect_true(all(c("o: threshold 1", "o2: step 1", "b: age [1]") %in% e$item))
  expect_equal(sum(e$parameter == "dispersion"), 2L)
  # the log-prior's curvature in closed form is the differenced gradient's
  ph <- .mr_reported_prior_hessian(fit, pr, fit$data, pr$par)
  ref <- .reported_prior_hessian(fit, pr, fit$data, pr$par)
  expect_lt(max(abs(ph$H - ref$H)), 1e-7)
  expect_lt(max(abs(ph$fd - ref$fd)), 1e-6)
})

test_that("an adjacent-category outcome steps by its codes or by position", {
  d <- .mr_long_cat(n = 100)
  d$o[c(3, 8, 40)] <- NA
  d$u <- c(1, 2, 4, 7)[d$o]                     # uneven codes
  fit_adj <- function(v, sc = NULL, data = d) .mr_q(fit_mixture_regression(data,
    stats::setNames(list(c(list(family = "ordinal_adjacent", by_class = ~ age),
                           if (!is.null(sc)) list(scores = sc))), v),
    n_classes = 2, id = "id", predictors = ~ z, n_init = 3, random_state = 1,
    bayes_constants = .mr_off, n_cores = 1))
  codes <- fit_adj("u")
  pos <- fit_adj("u", "position")
  # Stepping by position is the codes model on the codes 1..J.
  expect_equal(pos$metrics$ll, fit_adj("o")$metrics$ll, tolerance = 1e-8)
  expect_equal(fit_adj("o", "position")$metrics$ll, fit_adj("o")$metrics$ll, tolerance = 1e-8)
  expect_false(isTRUE(all.equal(codes$metrics$ll, pos$metrics$ll)))
  expect_output(print(codes), "steps by the category codes")
  # A factor with numeric labels is stepped by them; text labels by position.
  d$uf <- factor(d$u); d$ot <- factor(c("a", "b", "c", "d")[d$o])
  expect_equal(fit_adj("uf")$metrics$ll, codes$metrics$ll, tolerance = 1e-8)
  expect_equal(fit_adj("ot")$metrics$ll, pos$metrics$ll, tolerance = 1e-8)
  # The scores stay the case log-likelihood's derivatives on uneven codes.
  pr <- .qn_mixture_problem(codes, codes$data, codes$Y)
  an <- .qn_mixture_scores(pr$unpack(pr$par), pr$lay, codes$data, pr$Yp)
  expect_lt(max(abs(an$S - .qn_fd_scores(pr$case_ll, pr$par, seq_along(pr$par)))), 1e-5)
  expect_error(fit_adj("u", "ranks"), "`scores` must be")
  expect_error(.mr_q(fit_mixture_regression(d, list(o = list(family = "ordinal",
    scores = "codes")), n_classes = 2, id = "id", n_cores = 1)), "belongs to family")
})

test_that("the categorical families' observed information is the differenced scores'", {
  d <- .mr_long_cat(n = 100)
  d$o[c(3, 8, 40)] <- NA
  d$o2 <- d$o
  outs <- list(o = list(family = "ordinal", by_class = ~ age, shared = ~ w),
               o2 = list(family = "ordinal_adjacent", by_class = ~ 0 + age, shared = ~ 1),
               b = list(family = "nominal", by_class = ~ age))
  # with a class regression, and with class sizes alone
  for (z in list(~ z, NULL)) {
    fit <- .mr_q(fit_mixture_regression(d, outs, n_classes = 2, id = "id",
      predictors = z, n_init = 2, random_state = 1, n_cores = 1))
    pr <- .qn_mixture_problem(fit, fit$data, fit$Y)
    w <- rep(1, nrow(fit$data))
    cf <- .mr_closed_information(pr, fit$data, w)
    expect_false(is.null(cf))
    gr <- function(x) colSums(.qn_mixture_scores(pr$unpack(x), pr$lay, fit$data, pr$Yp)$S)
    h <- 1e-4 * pmax(1, abs(pr$par))
    H <- vapply(seq_along(pr$par), function(j) {
      a <- b <- pr$par; a[j] <- a[j] + h[j]; b[j] <- b[j] - h[j]
      (gr(a) - gr(b)) / (2 * h[j])
    }, numeric(length(pr$par)))
    expect_lt(max(abs(cf$info + (H + t(H)) / 2)) / max(abs(cf$info)), 1e-6)
    expect_lt(max(abs(cf$S - .qn_mixture_scores(pr$unpack(pr$par), pr$lay,
                                                fit$data, pr$Yp)$S)), 1e-10)
  }
})

test_that("splines keep their knots and predict() reproduces the fit's posteriors", {
  d <- .mr_long(n = 150, T = 5)
  d$age <- d$age + runif(nrow(d), -0.3, 0.3)
  d$y[sample(nrow(d), 40)] <- NA
  fit <- .mr_q(fit_mixture_regression(d, id = "id", n_classes = 2, n_init = 3,
    random_state = 1, predictors = ~ z, n_cores = 1,
    outcomes = list(y = list(family = "gaussian",
                             by_class = ~ splines::bs(age, knots = equal_knots(age, 1))),
                    b = list(family = "binomial", by_class = ~ age))))
  sp <- fit$regression$splines
  expect_equal(nrow(sp), 1L)
  expect_equal(as.numeric(sp$knots), signif(equal_knots(d$age, 1), 6))
  expect_output(print(fit), "inner knots")
  # On the estimation data predict() is the fit's own E-step.
  P <- predict(fit, d, type = "posterior")
  expect_equal(unname(P), unname(exp(fit$log_resp)), tolerance = 1e-12)
  # The spline is the fitted one on new data: scoring three people alone
  # gives what they got in the full data (their knots are not re-placed).
  sub <- d[d$id %in% c(2, 7, 9), ]
  expect_equal(unname(predict(fit, sub, type = "posterior")),
               unname(P[c("2", "7", "9"), ]), tolerance = 1e-12)
  # A person with no outcome values gets the class-predictor prior.
  sub$y <- NA; sub$b <- NA
  pr <- predict(fit, sub, type = "posterior")
  eta <- fit$sm$parameters$beta
  expect_true(all(abs(rowSums(pr) - 1) < 1e-12))
  r <- predict(fit, d[d$id == 2, ], type = "response")
  expect_named(r, c("y", "b"))
  expect_true(all(r$b[, c("class 1", "class 2")] > 0 & r$b[, c("class 1", "class 2")] < 1))
  expect_equal(r$y$expected, as.vector(as.matrix(r$y[, 2:3]) %*% P["2", ]))
  pdf(NULL); on.exit(grDevices::dev.off())
  pl <- plot(fit, x_var = "age")
  expect_equal(dim(pl), c(101L, 3L))
  expect_error(predict(fit, d[, setdiff(names(d), "age")]), "age")
})

test_that("a nominal outcome without shared terms counts its own parameters only", {
  d <- .mr_long_cat()
  fit <- .mr_q(fit_mixture_regression(d, id = "id", n_classes = 2, n_init = 2,
    random_state = 1, n_cores = 1,
    outcomes = list(o = list(family = "nominal", by_class = ~ age))))
  # 3 log-odds x (intercept, age) x 2 classes + 1 class logit
  expect_equal(as.integer(fit$metrics$n_params), 13L)
  expect_error(predict(fit, transform(d, o = 9)), "never saw")
})

test_that("lr_test() compares shared and class-specific effects on the same rows only", {
  d <- .mr_long(n = 150)
  f <- function(dd, bc, sh = ~ 0) .mr_q(fit_mixture_regression(dd, id = "id",
    n_classes = 2, n_init = 3, random_state = 1, bayes_constants = .mr_off, n_cores = 1,
    outcomes = list(y = list(family = "gaussian", by_class = bc, shared = sh))))
  full <- f(d, ~ age + w)
  res  <- f(d, ~ age, ~ w)
  t <- lr_test(res, full)
  expect_equal(t$df, 1)
  expect_equal(t$statistic, 2 * (full$metrics$ll - res$metrics$ll))
  # the robust (scaled) form reaches a mixture regression's packing
  ts <- lr_test(res, full, scaled = "yes")
  expect_true(is.finite(ts$scaling_factor) && ts$scaling_factor > 0)
  expect_equal(ts$statistic_raw, t$statistic)
  d2 <- d; d2$y[1] <- NA
  expect_error(lr_test(f(d2, ~ age, ~ w), full), "same outcome")
})

test_that("corrected step-3 standard errors carry step 1's uncertainty", {
  d <- .mr_long(n = 150)
  fit <- .mr_q(fit_mixture_regression(d, id = "id", n_classes = 2, n_init = 3,
    random_state = 1, n_cores = 1,
    outcomes = list(y = list(family = "gaussian", by_class = ~ age),
                    b = list(family = "binomial", by_class = ~ 1))))
  Z <- data.frame(z = d$z[match(fit$regression$ids, d$id)])
  st3 <- function(se) .mr_q(add_covariates(fit, Z, correction = "ML",
                                           assignment = "modal", se = se))
  ro <- st3("robust"); co <- st3("corrected")
  expect_equal(co$sm$parameters$beta, ro$sm$parameters$beta)
  expect_match(co$sm$parameters$V_method, "corrected")
  vr <- diag(ro$sm$parameters$V_robust); vc <- diag(co$sm$parameters$V_robust)
  free <- vr > 0
  expect_true(all(vc[free] >= vr[free] - 1e-12))
  expect_true(any(vc[free] > vr[free] * (1 + 1e-6)))
})

test_that("blrt() bootstraps a mixture regression on its own rows", {
  d <- .mr_long(n = 120)
  d$y[sample(nrow(d), 30)] <- NA
  f <- function(K) .mr_q(fit_mixture_regression(d, id = "id", n_classes = K,
    n_init = 3, random_state = 1, bayes_constants = .mr_off, n_cores = 1,
    outcomes = list(y = list(family = "gaussian", by_class = ~ age),
                    b = list(family = "binomial", by_class = ~ 1))))
  f1 <- f(1); f2 <- f(2)
  # a replicate draws new values in the observed cells only
  set.seed(3)
  X <- .mr_draw(f2$mm, sample(1:2, 120, TRUE))
  sp <- attr(X, "mr_spec")
  expect_identical(is.na(sp$out$y$y), is.na(f2$mm$spec$out$y$y))
  expect_false(isTRUE(all.equal(sp$out$y$y, f2$mm$spec$out$y$y)))
  expect_true(all(sp$out$b$y %in% c(0, 1)))
  set.seed(4)
  b <- .mr_q(blrt(fits = list(f1, f2), k_small = 1, k_large = 2, n_reps = 3,
                  n_init_boot = 2, n_cores = 1, sequential = FALSE, verbose = FALSE))
  expect_equal(b$obs_diff, 2 * (f2$metrics$ll - f1$metrics$ll))
  expect_length(b$null_dist, 3L)
  expect_true(all(is.finite(b$null_dist)))
  g <- .mr_q(fit_mixture_regression(d, id = "id", n_classes = 2, n_init = 2,
    predictors = ~ z, n_cores = 1, outcomes = list(y = list(family = "gaussian"))))
  expect_error(blrt(from_fit = g, k_small = 1, k_large = 2), "class predictors")
})

test_that("a latent class growth model gets one answer through both doors", {
  # The default priors sit on the outcome's distinct design points, as the
  # latent class growth model's sit on its occasions, so with missing cells
  # fit_lcga() and fit_mixture_regression() reach the same maximum.
  set.seed(77)
  n <- 200; T <- 4; tt <- 0:(T - 1)
  cl <- sample(1:2, n, TRUE, prob = c(.6, .4))
  Wb <- t(sapply(cl, function(k) rbinom(T, 1, plogis(c(-1, 1)[k] + c(0.5, -0.4)[k] * tt))))
  Wp <- t(sapply(cl, function(k) rpois(T, exp(c(0.2, 1)[k] + c(0.15, -0.1)[k] * tt))))
  miss <- matrix(runif(n * T) < 0.15, n, T)
  Wb[miss] <- NA; Wp[miss] <- NA
  for (fam in c("binomial", "poisson")) {
    W <- if (fam == "binomial") Wb else Wp
    a <- .mr_q(fit_lcga(W, n_classes = 2, times = T, family = fam, degree = 1,
                        n_init = 5, random_state = 1, n_cores = 1))
    d <- data.frame(id = rep(seq_len(n), each = T), t = rep(tt, n), y = as.vector(t(W)))
    b <- .mr_q(fit_mixture_regression(d, id = "id", n_classes = 2, n_init = 5,
      random_state = 1, n_cores = 1,
      outcomes = list(y = list(family = fam, by_class = ~ t))))
    expect_lt(abs(a$metrics$ll - b$metrics$ll), 1e-7)
    ca <- a$mm$parameters$coefs; cb <- unname(b$mm$parameters$out$y$beta)
    expect_lt(max(abs(ca[order(ca[, 1]), ] - cb[order(cb[, 1]), ])), 1e-4)
  }
  # each observed row's share of the design points: 1 / (points x rows on it)
  s <- b$mm$spec$out$y
  to <- s$Xb[s$obs, "t"]
  expect_equal(sum(s$pshare), 1)
  expect_equal(s$pshare, as.vector(1 / (T * table(to)[as.character(to)])))
  # people with a missing value are counted as incomplete, not "complete"
  expect_equal(b$missing_data$n_incomplete,
               length(unique(d$id[is.na(d$y) & d$id %in% b$regression$ids])))
  expect_equal(.step1_counts(b)$incomplete, b$missing_data$n_incomplete)
  expect_gt(b$missing_data$n_incomplete, 0)
})

test_that("a direction the data cannot pin down is lost even above the eigenvalue cut", {
  # No event where the third column is active: its slope has no finite
  # maximum, but at 15 the scaled information is still far from singular.
  set.seed(2)
  n <- 400; x <- seq(-2, 2, length.out = n)
  Xb <- cbind(1, x, pmin(x + 1, 0))
  y <- as.numeric(x > 0 & runif(n) < .5)
  s <- list(y = y, obs = rep(TRUE, n), family = "binomial")
  lost <- function(b, y) {
    s$y <- y
    eta <- drop(Xb %*% b); mu <- plogis(eta)
    I <- crossprod(Xb, mu * (1 - mu) * Xb); d <- sqrt(diag(I))
    list(eig = min(eigen(I / outer(d, d), symmetric = TRUE)$values),
         n = .mr_lost_directions(I, d, Xb, eta, rep(1, n), s, NA))
  }
  r <- lost(c(0, 0, 15), y)
  expect_gt(r$eig, 1e-6)
  expect_gte(r$n, 1L)
  # Events everywhere: the maximum is finite and nothing is lost.
  y2 <- stats::rbinom(n, 1, stats::plogis(x))
  b2 <- stats::coef(stats::glm.fit(Xb, y2, family = stats::binomial()))
  expect_identical(lost(b2, y2)$n, 0L)
})
