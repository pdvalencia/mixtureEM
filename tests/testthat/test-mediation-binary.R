# add_outcome(mediators = ) with a binary mediator and/or binary outcomes
# (R/mediation_glm.R), and mediation_effects() on the probability scale.

medb_fixture <- function(n = 500, seed = 5, mtype = "binary", miss = FALSE) {
  set.seed(seed)
  cl <- sample(1:2, n, replace = TRUE, prob = c(.55, .45))
  U  <- sapply(1:6, function(j) rbinom(n, 1, c(.85, .15)[cl]))
  z  <- rnorm(n)
  m  <- if (mtype == "binary") rbinom(n, 1, plogis(c(-.8, .8)[cl] + .4 * z))
        else c(0, 1)[cl] + .4 * z + rnorm(n)
  yb <- rbinom(n, 1, plogis(c(-.5, .3)[cl] + c(.7, .2)[cl] * m + .3 * z))
  yc <- c(0, .5)[cl] + .5 * m + .2 * z + rnorm(n)
  if (miss) {
    m[sample(n, n / 6)] <- NA
    yb[sample(which(!is.na(m)), n / 12)] <- NA
    yc[sample(which(!is.na(m)), n / 12)] <- NA
  }
  f <- suppressWarnings(fit_mixture(U, n_classes = 2, measurement = "binary",
                                    n_init = 5, random_state = 1))
  list(fit = f, m = m, yb = yb, yc = yc, z = data.frame(z = z))
}

glm_block <- function(types, cs = "class_specific", vm = 1.2) {
  mp <- mixtureEM:::mediation_path_model(2, n_outcomes = length(types) - 1L,
                                         mediator_slopes = cs, types = types)
  D <- length(types) - 1L; gy <- sum(types[-1] == "gaussian")
  mp$parameters <- list(a = c(-.4, .6), g = .3,
                        cint = matrix(c(-.5, .3, .1, .4)[seq_len(2 * D)], 2),
                        b = matrix(c(.7, .2, .5, .5)[seq_len(2 * D)], 2),
                        dz = matrix(c(.3, -.2)[seq_len(D)], 1),
                        vm = if (types[1] == "binary") NA_real_ else vm,
                        Psi = if (gy) diag(.9, gy) else matrix(0, 0, 0))
  if (cs == "pooled")
    mp$parameters$b <- matrix(mp$parameters$b[1, ], 2, D, byrow = TRUE)
  mp
}

test_that("a binary mediator is summed over its two values when missing", {
  mp <- glm_block(c("binary", "binary", "gaussian"))
  expect_s3_class(mp, "mediation_glm")
  X <- rbind(c(NA, 1, .7, .2), c(1, 0, NA, -.5), c(0, NA, 1.3, 1))
  ll <- mixtureEM:::log_likelihood(mp, X)
  p <- mp$parameters
  for (k in 1:2) {
    fy <- function(m, yb, yc, z) {
      out <- 1
      if (!is.na(yb)) out <- out * dbinom(yb, 1, plogis(p$cint[k, 1] + p$b[k, 1] * m + .3 * z))
      if (!is.na(yc)) out <- out * dnorm(yc, p$cint[k, 2] + p$b[k, 2] * m - .2 * z, sqrt(.9))
      out
    }
    pm <- function(m, z) dbinom(m, 1, plogis(p$a[k] + .3 * z))
    by_hand <- c(log(pm(0, .2) * fy(0, 1, .7, .2) + pm(1, .2) * fy(1, 1, .7, .2)),
                 log(pm(1, -.5) * fy(1, 0, NA, -.5)),
                 log(pm(0, 1) * fy(0, NA, 1.3, 1)))
    expect_equal(ll[, k], by_hand, tolerance = 1e-12)
  }
})

test_that("a continuous mediator is integrated out for a binary outcome", {
  mp <- glm_block(c("gaussian", "binary"))
  X <- rbind(c(NA, 1, .4), c(NA, NA, .4), c(.8, 0, -1))
  ll <- mixtureEM:::log_likelihood(mp, X)
  p <- mp$parameters
  for (k in 1:2) {
    mu <- p$a[k] + .3 * .4
    f <- function(m) dnorm(m, mu, sqrt(1.2)) *
      plogis(p$cint[k, 1] + p$b[k, 1] * m + .3 * .4)
    expect_equal(ll[1, k], log(integrate(f, -Inf, Inf, rel.tol = 1e-12)$value),
                 tolerance = 1e-9)
    expect_equal(ll[2, k], 0)
    expect_equal(ll[3, k], dnorm(.8, p$a[k] - .3, sqrt(1.2), log = TRUE) +
                   dbinom(0, 1, plogis(p$cint[k, 1] + p$b[k, 1] * .8 - .3), log = TRUE))
  }
})

test_that("the block's exact derivatives match differences of its density", {
  set.seed(4)
  n <- 30
  for (types in list(c("binary", "binary", "gaussian"), c("gaussian", "binary"),
                     c("binary", "gaussian", "gaussian"))) {
    for (cs in c("pooled", "class_specific")) {
      mp <- glm_block(types, cs)
      D <- length(types) - 1L
      if (sum(types[-1] == "gaussian") == 2)
        mp$parameters$Psi <- matrix(c(.9, .3, .3, 1.1), 2)
      dep <- sapply(types, function(t) if (t == "binary") rbinom(n, 1, .5) else rnorm(n))
      X <- cbind(dep, rnorm(n))
      X[2, 1] <- NA; X[3, 2] <- NA; X[4, c(1, 3)] <- NA; X[5, 1] <- NA
      th <- mixtureEM:::.mp_pack(mp)
      G  <- mixtureEM:::.mp_grad(mp, X)
      for (i in seq_along(th)) {
        e  <- replace(numeric(length(th)), i, 1e-6)
        fd <- (mixtureEM:::log_likelihood(mixtureEM:::.mp_unpack(mp, th + e), X) -
                 mixtureEM:::log_likelihood(mixtureEM:::.mp_unpack(mp, th - e), X)) / 2e-6
        expect_lt(max(abs(G[, , i] - fd)), 1e-6)
      }
    }
  }
})

test_that("a binary mediation fit is at a maximum of its own step-3 objective", {
  d <- medb_fixture(miss = TRUE)
  for (corr in c("ML", "BCH")) {
    o <- suppressMessages(add_outcome(d$fit, data.frame(yb = d$yb, yc = d$yc),
                                      mediators = d$m, covariates = d$z,
                                      mediator_slopes = "class_specific",
                                      correction = corr, se = "robust"))
    expect_s3_class(o$sm$models$mediation, "mediation_glm")
    sm <- o$sm
    pieces <- lapply(sm$models, mixtureEM:::.nested_block_pack)
    lens <- lengths(pieces); th <- unlist(pieces, use.names = FALSE)
    Y <- mixtureEM:::complete_structural_covariates(sm, o$Y)
    dv <- mixtureEM:::.nested_derivs(sm, Y, th, lens, 1e-5 * pmax(1, abs(th)))
    r  <- exp(mixtureEM:::e_step(o, o$data, NULL)$log_resp)
    A  <- if (corr == "ML") r else mixtureEM:::.bch_weights(r, r, rep(1, nrow(r)))
    Cv <- if (corr == "ML") sweep(t(r) %*% r, 1, colSums(r), "/")
    g  <- colSums(dv$score(A, Cv))[-seq_len(lens[[1L]])]
    expect_lt(max(abs(g)), 1e-3)
    expect_true(all(is.finite(sqrt(diag(sm$parameters$vcov_joint)))))
  }
})

test_that("the effects add on the difference scale and multiply on ratio scales", {
  d <- medb_fixture()
  o <- suppressMessages(add_outcome(d$fit, d$yb, mediators = d$m,
                                    covariates = d$z, correction = "ML",
                                    mediator_slopes = "class_specific"))
  p <- o$sm$models$mediation$parameters
  zb <- unname(o$sm$models$mediation$zbar)
  Q <- function(k, r) {
    pm <- plogis(p$a[r] + p$g * zb)
    unname((1 - pm) * plogis(p$cint[k, 1] + p$dz[1, 1] * zb) +
             pm * plogis(p$cint[k, 1] + p$b[k, 1] + p$dz[1, 1] * zb))
  }
  e <- mediation_effects(o)
  v <- setNames(e$estimate, e$effect)
  expect_equal(v[["TE"]], Q(2, 2) - Q(1, 1))
  expect_equal(v[["PNDE"]], Q(2, 1) - Q(1, 1))
  expect_equal(v[["TNIE"]], Q(2, 2) - Q(2, 1))
  expect_equal(v[["TE"]], v[["PNDE"]] + v[["TNIE"]])
  expect_equal(v[["TE"]], v[["TNDE"]] + v[["PNIE"]])
  for (sc in c("ratio", "odds_ratio")) {
    er <- mediation_effects(o, scale = sc)
    w <- setNames(er$estimate, er$effect)
    expect_equal(w[["TE"]], w[["PNDE"]] * w[["TNIE"]])
    expect_equal(w[["TE"]], w[["TNDE"]] * w[["PNIE"]])
    expect_true(all(er$lower < er$estimate & er$estimate < er$upper & er$lower > 0))
    expect_output(print(er), "multipl|x TNIE")
  }
  expect_equal(mediation_effects(o, scale = "ratio")$estimate[1], Q(2, 2) / Q(1, 1))
  # Averaged over the sample's covariates: a different estimand once the
  # model is not linear, and the mean of the per-case Q's.
  ea <- mediation_effects(o, covariates_at = "average")
  zs <- o$sm$models$mediation$zsample
  Qi <- function(k, r) {
    pm <- plogis(p$a[r] + p$g * zs$Z[, 1])
    mean((1 - pm) * plogis(p$cint[k, 1] + p$dz[1, 1] * zs$Z[, 1]) +
           pm * plogis(p$cint[k, 1] + p$b[k, 1] + p$dz[1, 1] * zs$Z[, 1]))
  }
  expect_equal(ea$estimate[1], Qi(2, 2) - Qi(1, 1))
  expect_false(isTRUE(all.equal(ea$estimate[1], e$estimate[1])))
  expect_output(print(ea), "averaged over")
})

test_that("a continuous mediator with continuous outcomes keeps its old fit", {
  d <- medb_fixture(mtype = "gaussian")
  o <- suppressMessages(add_outcome(d$fit, d$yc, mediators = d$m,
                                    covariates = d$z, correction = "ML"))
  expect_false(inherits(o$sm$models$mediation, "mediation_glm"))
  e <- mediation_effects(o); ea <- mediation_effects(o, covariates_at = "average")
  expect_equal(e$estimate, ea$estimate, tolerance = 1e-10)
  expect_equal(e$se, ea$se, tolerance = 1e-8)
})

test_that("binary variables are recognised and coded, and the rest refused", {
  d <- medb_fixture(n = 300)
  expect_message(o <- add_outcome(d$fit, factor(d$yb, labels = c("no", "yes")),
                                  mediators = d$m == 1, correction = "ML"),
                 "Treated as binary")
  mp <- o$sm$models$mediation
  expect_equal(mp$types, c("binary", "binary"))
  expect_equal(unname(mp$coding[[2]]), c("no", "yes"))
  expect_equal(unname(mp$coding[[1]]), c("FALSE", "TRUE"))
  # A 0/1 mediator can still be fitted as continuous when asked.
  o2 <- suppressMessages(add_outcome(d$fit, d$yc, mediators = d$m,
                                     mediator_type = "continuous", correction = "ML"))
  expect_false(inherits(o2$sm$models$mediation, "mediation_glm"))
  expect_error(add_outcome(d$fit, d$yc, mediators = cut(d$yc, 3)), "3 categories")
  expect_error(add_outcome(d$fit, d$yc, mediators = d$m, mediator_type = "binary",
                           outcome_type = "categorical"), "categories")
})
