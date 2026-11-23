# add_outcome(mediators = <several>) and mediation_effects(structure = ):
# class -> several continuous mediators -> distal outcome(s).

multi_fixture <- function(n = 500, seed = 21, miss = FALSE) {
  set.seed(seed)
  cl <- sample(1:2, n, replace = TRUE, prob = c(.55, .45))
  U  <- sapply(1:6, function(j) rbinom(n, 1, c(.85, .15)[cl]))
  z  <- rnorm(n)
  m1 <- c(0, 1)[cl] + .3 * z + rnorm(n)
  m2 <- c(0, .5)[cl] + .4 * m1 + rnorm(n)
  y  <- c(0, .4)[cl] + .5 * m1 + .3 * m2 + .2 * z + rnorm(n)
  if (miss) {
    m1[sample(n, n / 8)] <- NA
    m2[sample(n, n / 10)] <- NA
    y[sample(which(!is.na(m1)), n / 12)] <- NA
  }
  f <- suppressWarnings(fit_mixture(U, n_classes = 2, measurement = "binary",
                                    n_init = 5, random_state = 1))
  list(fit = f, M = data.frame(m1 = m1, m2 = m2), y = y, z = data.frame(z = z))
}

test_that("with one mediator the several-mediator block is the one-mediator block", {
  mp <- mixtureEM:::mediation_path_model(2, n_outcomes = 2)
  mp$parameters <- list(a = c(0, 1), g = .3, cint = matrix(c(0, .4, .1, -.3), 2),
                        b = matrix(c(.5, .5, .3, .3), 2), dz = matrix(c(.2, -.1), 1),
                        vm = 1.3, Psi = matrix(c(.8, .3, .3, 1.1), 2))
  mm <- mp
  class(mm) <- c("mediation_multi", class(mp))
  mm$n_mediators <- 1L
  mm$parameters <- list(A = matrix(c(0, 1)), G = matrix(.3), Sm = matrix(1.3),
                        cint = mp$parameters$cint,
                        b = array(c(.5, .5, .3, .3), c(2, 2, 1)),
                        dz = mp$parameters$dz, Psi = mp$parameters$Psi)
  set.seed(4)
  X <- matrix(rnorm(40), 10)
  X[2, 1] <- NA; X[3, 2] <- NA; X[4, c(1, 3)] <- NA
  expect_equal(mixtureEM:::log_likelihood(mm, X), mixtureEM:::log_likelihood(mp, X))
  expect_equal(mixtureEM:::.mp_pack(mm), mixtureEM:::.mp_pack(mp))
  expect_equal(unname(mixtureEM:::.mp_grad(mm, X)), unname(mixtureEM:::.mp_grad(mp, X)))
  # the one-mediator block's weighted sum (formed through the P = 1 block)
  W <- matrix(runif(20), 10)
  for (cs in c("pooled", "class_specific")) {
    mp$mediator_slopes <- cs
    if (cs == "class_specific") mp$parameters$b <- matrix(c(.5, .2, .3, -.1), 2)
    expect_equal(mixtureEM:::.mp_grad(mp, X, W = W),
                 apply(mixtureEM:::.mp_grad(mp, X) * as.vector(W), 3, sum),
                 tolerance = 1e-10)
  }
})

test_that("the several-mediator block's exact derivatives match differences", {
  set.seed(5)
  for (cs in c("pooled", "class_specific")) {
    mp <- mixtureEM:::mediation_path_model(2, n_outcomes = 2, n_mediators = 3,
                                           mediator_slopes = cs)
    b <- array(runif(12, -.5, .8), c(2, 2, 3))
    if (cs == "pooled") b[2, , ] <- b[1, , ]
    mp$parameters <- list(A = matrix(c(0, 1, .2, -.4, .5, .1), 2),
                          G = matrix(c(.3, -.2, .1), 1),
                          Sm = matrix(c(1, .3, .2, .3, 1.2, .25, .2, .25, .9), 3),
                          cint = matrix(c(0, .4, .1, -.3), 2), b = b,
                          dz = matrix(c(.2, .1), 1),
                          Psi = matrix(c(.8, .3, .3, 1.1), 2))
    X <- matrix(rnorm(14 * 6), 14)
    X[2, 1] <- NA; X[3, c(2, 4)] <- NA; X[5, 1:3] <- NA; X[6, 5] <- NA
    th <- mixtureEM:::.mp_pack(mp)
    G  <- mixtureEM:::.mp_grad(mp, X)
    for (i in seq_along(th)) {
      e  <- replace(numeric(length(th)), i, 1e-6)
      fd <- (mixtureEM:::log_likelihood(mixtureEM:::.mp_unpack(mp, th + e), X) -
               mixtureEM:::log_likelihood(mixtureEM:::.mp_unpack(mp, th - e), X)) / 2e-6
      expect_lt(max(abs(G[, , i] - fd)), 1e-6)
    }
    # the weighted sum the standard errors use, formed without the full array
    W <- matrix(runif(28), 14)
    expect_equal(mixtureEM:::.mp_grad(mp, X, W = W),
                 apply(G * as.vector(W), 3, sum), tolerance = 1e-10)
  }
})

test_that("several mediators: at the maximum, and the splits add up", {
  d <- multi_fixture(miss = TRUE)
  o <- suppressMessages(add_outcome(d$fit, d$y, mediators = d$M, covariates = d$z,
                                    correction = "ML", se = "hessian",
                                    mediator_slopes = "class_specific"))
  sm <- o$sm
  pieces <- lapply(sm$models, mixtureEM:::.nested_block_pack)
  lens <- lengths(pieces); th <- unlist(pieces, use.names = FALSE)
  Y  <- mixtureEM:::complete_structural_covariates(sm, o$Y)
  dv <- mixtureEM:::.nested_derivs(sm, Y, th, lens, 1e-5 * pmax(1, abs(th)))
  r  <- exp(mixtureEM:::e_step(o, o$data, NULL)$log_resp)
  g  <- colSums(dv$score(r, sweep(t(r) %*% r, 1, colSums(r), "/")))[-seq_len(lens[[1L]])]
  expect_lt(max(abs(g)), 1e-3)

  par <- mediation_effects(o)
  ser <- mediation_effects(o, structure = "serial")
  core <- c("TE", "PNDE", "TNIE", "TNDE", "PNIE")
  expect_equal(par$estimate[par$effect %in% core], ser$estimate[ser$effect %in% core])
  expect_equal(par$se[par$effect %in% core], ser$se[ser$effect %in% core])
  tnie <- par$estimate[par$effect == "TNIE"]
  expect_equal(sum(par$estimate[startsWith(par$effect, "IND(")]), tnie)
  expect_equal(sum(ser$estimate[startsWith(ser$effect, "IND(")]), tnie)
  expect_setequal(ser$effect[startsWith(ser$effect, "IND(")],
                  c("IND(m1)", "IND(m2)", "IND(m1 -> m2)"))
  # the chain's slope is the regression of m2 on m1 within a class
  Sm <- sm$models$mediation$parameters$Sm
  expect_equal(attr(ser, "serial_slopes")$estimate, Sm[2, 1] / Sm[1, 1])
  expect_output(print(ser), "m2 ON m1")
  expect_output(s <- summary(o), "slopes on m1, m2 equal across classes")
  expect_equal(s$mediation$slope_tests$df, 2)
})

mglm_block <- function(cs) {
  mp <- mixtureEM:::mediation_path_model(2, n_outcomes = 2, n_mediators = 2,
                                         mediator_slopes = cs,
                                         types = c("gaussian", "gaussian", "binary", "gaussian"))
  b <- array(c(.6, .2, -.3, .4, .5, .1, .3, -.2), c(2, 2, 2))
  if (cs == "pooled") b[2, , ] <- b[1, , ]
  mp$parameters <- list(A = matrix(c(0, 1, .2, -.4), 2), G = matrix(c(.3, -.2), 1),
                        Sm = matrix(c(1, .3, .3, 1.2), 2),
                        cint = matrix(c(-.4, .3, .1, -.3), 2), b = b,
                        dz = matrix(c(.2, .1), 1), Psi = matrix(.8))
  mp
}

test_that("several mediators with a binary outcome: exact derivatives match differences", {
  set.seed(6)
  X <- cbind(matrix(rnorm(16 * 2), 16), rbinom(16, 1, .5), rnorm(16), rnorm(16))
  X[2, 1] <- NA; X[3, 2] <- NA; X[4, 1:2] <- NA; X[5, c(1, 4)] <- NA
  X[6, 3] <- NA; X[7, c(1:2, 3)] <- NA
  for (cs in c("pooled", "class_specific")) {
    mp <- mglm_block(cs)
    expect_s3_class(mp, "mediation_mglm")
    th <- mixtureEM:::.mp_pack(mp)
    expect_length(th, mixtureEM:::n_parameters(mp))
    G  <- mixtureEM:::.mp_grad(mp, X)
    for (i in seq_along(th)) {
      e  <- replace(numeric(length(th)), i, 1e-6)
      fd <- (mixtureEM:::log_likelihood(mixtureEM:::.mp_unpack(mp, th + e), X) -
               mixtureEM:::log_likelihood(mixtureEM:::.mp_unpack(mp, th - e), X)) / 2e-6
      expect_lt(max(abs(G[, , i] - fd)), 1e-6)
    }
    W <- matrix(runif(32), 16)
    expect_equal(mixtureEM:::.mp_grad(mp, X, W = W),
                 apply(G * as.vector(W), 3, sum), tolerance = 1e-10)
  }
})

test_that("a missing mediator with a binary outcome is integrated exactly", {
  mp <- mglm_block("class_specific")
  p <- mp$parameters
  x <- c(NA, .7, 1, .4, -.5)                     # m1 missing; y1 = 1; y2; z
  ll <- mixtureEM:::log_likelihood(mp, rbind(x))
  for (k in 1:2) {
    mu <- p$A[k, ] + p$G[1, ] * x[5]
    f <- function(m1) vapply(m1, function(v) {
      m <- c(v, x[2])
      dm <- -0.5 * drop(t(m - mu) %*% solve(p$Sm) %*% (m - mu)) -
        0.5 * log(det(2 * pi * p$Sm))
      e1 <- p$cint[k, 1] + sum(p$b[k, 1, ] * m) + p$dz[1, 1] * x[5]
      e2 <- p$cint[k, 2] + sum(p$b[k, 2, ] * m) + p$dz[1, 2] * x[5]
      exp(dm + stats::plogis(e1, log.p = TRUE) +
            stats::dnorm(x[4], e2, sqrt(p$Psi[1, 1]), log = TRUE))
    }, 0)
    expect_equal(ll[1, k], log(stats::integrate(f, -Inf, Inf, rel.tol = 1e-12)$value),
                 tolerance = 1e-9)
  }
})

test_that("several mediators with a binary outcome: at the maximum, effects add up", {
  d <- multi_fixture(miss = TRUE)
  yb <- as.numeric(d$y > stats::median(d$y, na.rm = TRUE))
  o <- suppressMessages(add_outcome(d$fit, data.frame(y = d$y, yb = yb),
                                    mediators = d$M, covariates = d$z,
                                    correction = "ML", se = "hessian",
                                    mediator_slopes = "class_specific"))
  sm <- o$sm
  expect_s3_class(sm$models$mediation, "mediation_mglm")
  pieces <- lapply(sm$models, mixtureEM:::.nested_block_pack)
  lens <- lengths(pieces); th <- unlist(pieces, use.names = FALSE)
  Y  <- mixtureEM:::complete_structural_covariates(sm, o$Y)
  dv <- mixtureEM:::.nested_derivs(sm, Y, th, lens, 1e-5 * pmax(1, abs(th)))
  r  <- exp(mixtureEM:::e_step(o, o$data, NULL)$log_resp)
  g  <- colSums(dv$score(r, sweep(t(r) %*% r, 1, colSums(r), "/")))[-seq_len(lens[[1L]])]
  expect_lt(max(abs(g)), 1e-3)

  ef <- mediation_effects(o)
  pick <- function(e, y, x = ef) x$estimate[x$outcome == y & x$effect == e]
  for (y in c("y", "yb")) {
    expect_equal(pick("TE", y), pick("PNDE", y) + pick("TNIE", y))
    expect_equal(pick("TE", y), pick("TNDE", y) + pick("PNIE", y))
  }
  # the continuous outcome is split by mediator, the binary one is not
  expect_equal(sum(ef$estimate[ef$outcome == "y" & startsWith(ef$effect, "IND(")]),
               pick("TNIE", "y"))
  expect_false(any(ef$outcome == "yb" & startsWith(ef$effect, "IND(")))
  rr <- mediation_effects(o, scale = "ratio")
  expect_equal(pick("TE", "yb", rr), pick("PNDE", "yb", rr) * pick("TNIE", "yb", rr))
  expect_equal(rr$estimate[rr$outcome == "y"], ef$estimate[ef$outcome == "y"])
  ser <- mediation_effects(o, structure = "serial")
  Sm <- sm$models$mediation$parameters$Sm
  expect_equal(attr(ser, "serial_slopes")$estimate, Sm[2, 1] / Sm[1, 1])
  expect_output(print(ef), "Binary outcome (yb)", fixed = TRUE)
  expect_output(s <- summary(o), "logit yb: Class 1")
})

test_that("several mediators refuse a binary mediator", {
  d <- multi_fixture(n = 200)
  expect_error(suppressMessages(add_outcome(d$fit, d$y,
               mediators = cbind(d$M, b = d$M$m1 > 0))), "each mediator must be continuous")
  o <- suppressMessages(add_outcome(d$fit, d$y, mediators = d$M$m1))
  expect_error(mediation_effects(o, structure = "serial"), "several mediators")
})
