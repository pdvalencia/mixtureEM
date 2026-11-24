# add_outcome(mediators = ) and mediation_effects(): class -> mediator ->
# distal outcome(s) in one step-3 model.

med_fixture <- function(n = 400, seed = 11, miss = FALSE) {
  set.seed(seed)
  cl <- sample(1:2, n, replace = TRUE, prob = c(.55, .45))
  U  <- sapply(1:6, function(j) rbinom(n, 1, c(.85, .15)[cl]))
  z  <- rnorm(n)
  m  <- c(0, 1)[cl] + .3 * z + rnorm(n)
  y1 <- c(0, .4)[cl] + .5 * m + .2 * z + rnorm(n)
  y2 <- c(0, -.3)[cl] + .3 * m + .5 * (y1 - .5 * m) + rnorm(n)
  if (miss) { m[sample(n, n / 5)] <- NA; y1[sample(which(!is.na(m)), n / 10)] <- NA }
  f <- suppressWarnings(fit_mixture(U, n_classes = 2, measurement = "binary",
                                    n_init = 5, random_state = 1))
  list(fit = f, m = m, Y = data.frame(y1 = y1, y2 = y2), z = data.frame(z = z))
}

test_that("a mediation fit is at a maximum of its own step-3 objective", {
  d <- med_fixture()
  for (corr in c("ML", "BCH")) {
    o <- suppressMessages(add_outcome(d$fit, d$Y, mediators = d$m,
                                      covariates = d$z, correction = corr,
                                      se = "robust"))
    sm <- o$sm
    pieces <- lapply(sm$models, mixtureEM:::.nested_block_pack)
    lens <- lengths(pieces); th <- unlist(pieces, use.names = FALSE)
    Y <- mixtureEM:::complete_structural_covariates(sm, o$Y)
    dv <- mixtureEM:::.nested_derivs(sm, Y, th, lens, 1e-5 * pmax(1, abs(th)))
    r  <- exp(mixtureEM:::e_step(o, o$data, NULL)$log_resp)
    A  <- if (corr == "ML") r else mixtureEM:::.bch_weights(r, r, rep(1, nrow(r)))
    Cv <- if (corr == "ML") sweep(t(r) %*% r, 1, colSums(r), "/")
    # The class sizes carry the package's prior on the class regression, so
    # the mediation block's coordinates are where the plain objective peaks.
    g  <- colSums(dv$score(A, Cv))[-seq_len(lens[[1L]])]
    expect_lt(max(abs(g)), 1e-3)
  }
})

test_that("a missing mediator contributes the marginal density of the outcome", {
  mp <- mixtureEM:::mediation_path_model(2, n_outcomes = 1)
  mp$parameters <- list(a = c(0, 1), g = numeric(0), cint = matrix(c(0, .4), 2),
                        b = matrix(.5, 2, 1), dz = matrix(0, 0, 1), vm = 1.3,
                        Psi = matrix(.8))
  X <- rbind(c(NA, 1.1), c(.4, 1.1), c(.4, NA))
  ll <- mixtureEM:::log_likelihood(mp, X)
  for (k in 1:2) {
    mu_y <- c(0, .4)[k] + .5 * c(0, 1)[k]
    expect_equal(ll[1, k], dnorm(1.1, mu_y, sqrt(.5^2 * 1.3 + .8), log = TRUE))
    expect_equal(ll[2, k], dnorm(.4, c(0, 1)[k], sqrt(1.3), log = TRUE) +
                   dnorm(1.1, c(0, .4)[k] + .5 * .4, sqrt(.8), log = TRUE))
    expect_equal(ll[3, k], dnorm(.4, c(0, 1)[k], sqrt(1.3), log = TRUE))
  }
})

test_that("the block's exact derivatives match differences of its density", {
  set.seed(3)
  for (cs in c("pooled", "class_specific")) {
    mp <- mixtureEM:::mediation_path_model(2, n_outcomes = 2, mediator_slopes = cs)
    mp$parameters <- list(a = c(0, 1), g = c(.3, -.2),
                          cint = matrix(c(0, .4, .1, -.3), 2),
                          b = if (cs == "pooled") matrix(c(.5, .5, .3, .3), 2)
                              else matrix(c(.5, .2, .3, .6), 2),
                          dz = matrix(c(.2, .1, 0, .3), 2), vm = 1.3,
                          Psi = matrix(c(.8, .3, .3, 1.1), 2))
    X <- cbind(rnorm(12), rnorm(12), rnorm(12), rnorm(12), rnorm(12))
    X[2, 1] <- NA; X[3, 2] <- NA; X[4, c(1, 3)] <- NA
    th <- mixtureEM:::.mp_pack(mp)
    G  <- mixtureEM:::.mp_grad(mp, X)
    for (i in seq_along(th)) {
      e  <- replace(numeric(length(th)), i, 1e-6)
      fd <- (mixtureEM:::log_likelihood(mixtureEM:::.mp_unpack(mp, th + e), X) -
               mixtureEM:::log_likelihood(mixtureEM:::.mp_unpack(mp, th - e), X)) / 2e-6
      expect_lt(max(abs(G[, , i] - fd)), 1e-6)
    }
  }
})

test_that("the effects decompose and reduce to products with a pooled slope", {
  d <- med_fixture(miss = TRUE)
  o <- suppressMessages(add_outcome(d$fit, d$Y, mediators = d$m,
                                    covariates = d$z, correction = "ML"))
  e <- mediation_effects(o)
  expect_s3_class(e, "mediation_effects")
  expect_equal(nrow(e), 10L)
  for (y in c("y1", "y2")) {
    v <- setNames(e$estimate[e$outcome == y], e$effect[e$outcome == y])
    expect_equal(v[["TE"]], v[["PNDE"]] + v[["TNIE"]])
    expect_equal(v[["TE"]], v[["TNDE"]] + v[["PNIE"]])
    expect_equal(v[["TNIE"]], v[["PNIE"]])
    p <- o$sm$models$mediation$parameters
    j <- match(y, c("y1", "y2"))
    expect_equal(v[["TNIE"]], p$b[1, j] * (p$a[2] - p$a[1]))
    expect_equal(v[["PNDE"]], p$cint[2, j] - p$cint[1, j])
  }
  # The indirect effect's SE is the delta method on the joint covariance.
  p  <- o$sm$models$mediation$parameters
  V  <- o$sm$parameters$vcov_joint
  ia <- match(c("mediation[1]", "mediation[2]", "mediation[6]"), rownames(V))
  gr <- c(-p$b[1, 1], p$b[1, 1], p$a[2] - p$a[1])
  expect_equal(e$se[e$outcome == "y1" & e$effect == "TNIE"],
               sqrt(drop(t(gr) %*% V[ia, ia] %*% gr)), tolerance = 1e-5)
  expect_output(print(e), "TE = PNDE \\+ TNIE")
})

test_that("class-specific slopes are tested in summary()", {
  d <- med_fixture()
  o <- suppressMessages(add_outcome(d$fit, d$Y$y1, mediators = d$m,
                                    mediator_slopes = "class_specific",
                                    correction = "ML", se = "hessian"))
  out <- capture.output(s <- summary(o))
  expect_true(any(grepl("MEDIATION MODEL", out)))
  expect_equal(nrow(s$mediation$slope_tests), 1L)
  e <- mediation_effects(o, reference = 2)
  expect_true(all(e$comparison == "Class 1 vs 2"))
  v <- setNames(e$estimate, e$effect)
  expect_equal(v[["TE"]], v[["PNDE"]] + v[["TNIE"]])
  expect_false(isTRUE(all.equal(v[["TNIE"]], v[["PNIE"]])))
})

test_that("standard errors do not depend on the units of a covariate", {
  # A covariate in large units makes the step-3 information span many orders
  # of magnitude; a weakly determined class-specific slope must keep its
  # variance rather than lose it to a cutoff relative to the largest
  # curvature. Rescaling z leaves every parameter but z's slopes unchanged.
  d <- med_fixture()
  for (corr in c("ML", "BCH")) {
    se_at <- function(s) {
      o <- suppressMessages(add_outcome(d$fit, d$Y$y1, mediators = d$m,
                                        covariates = data.frame(z = s * d$z$z),
                                        mediator_slopes = "class_specific",
                                        correction = corr, se = "robust"))
      m <- o$sm$models$mediation
      lab <- mixtureEM:::.mp_labels(m)
      setNames(m$parameters$ses, lab)[!grepl("ON z", lab)]
    }
    expect_equal(se_at(1e4), se_at(1), tolerance = 1e-4)
  }
})

test_that("mediators refuses what it does not fit yet", {
  d <- med_fixture(n = 200)
  expect_error(add_outcome(d$fit, d$Y$y1, mediators = cbind(a = d$m, b = 2 * d$m)),
               "perfectly correlated")
  expect_error(add_outcome(d$fit, cut(d$Y$y1, 3), mediators = d$m),
               "3 categories")
  expect_error(add_outcome(d$fit, d$Y$y1, mediators = d$m, steps = 2),
               "three-step")
  expect_error(mediation_effects(suppressMessages(add_outcome(d$fit, d$Y$y1))),
               "no mediator")
})
