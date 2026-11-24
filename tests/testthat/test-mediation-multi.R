# add_outcome(mediators = <several>) and mediation_effects(structure = ):
# class -> several mediators (continuous, or binary beside continuous) ->
# distal outcome(s).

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

test_that("several mediators: one binary needs a continuous one beside it", {
  d <- multi_fixture(n = 200)
  expect_error(suppressMessages(add_outcome(d$fit, d$y,
               mediators = data.frame(a = d$M$m1 > 0, b = d$M$m2 > 0))),
               "at least one must be continuous")
  o <- suppressMessages(add_outcome(d$fit, d$y, mediators = d$M$m1))
  expect_error(mediation_effects(o, structure = "serial"), "several mediators")
})

# Two binary mediators (the second on the first), one continuous mediator on
# both, a binary and a continuous outcome.
mixed_block <- function(cs) {
  mp <- mixtureEM:::mediation_path_model(
    2, n_outcomes = 2, n_mediators = 3, mediator_slopes = cs,
    types = c("binary", "binary", "gaussian", "binary", "gaussian"))
  b <- array(c(.6, .2, -.3, .4, .5, .1, .3, -.2, .4, .6, -.1, .2), c(2, 2, 3))
  if (cs == "pooled") b[2, , ] <- b[1, , ]
  H <- matrix(0, 3, 3); H[2, 1] <- .7; H[3, 1] <- .5; H[3, 2] <- -.4
  mp$parameters <- list(A = matrix(c(-.5, .6, .2, -.3, 0, 1), 2),
                        G = matrix(c(.3, -.2, .25), 1), H = H, Sm = matrix(1.1),
                        cint = matrix(c(-.4, .3, .1, -.3), 2), b = b,
                        dz = matrix(c(.2, .1), 1), Psi = matrix(.8))
  mp
}

test_that("a binary mediator among several: exact derivatives match differences", {
  set.seed(7)
  n <- 20
  X <- cbind(rbinom(n, 1, .5), rbinom(n, 1, .5), rnorm(n), rbinom(n, 1, .5),
             rnorm(n), rnorm(n))
  X[2, 1] <- NA; X[3, 3] <- NA; X[4, c(1, 3)] <- NA; X[5, 1:2] <- NA
  X[6, c(2, 3, 5)] <- NA; X[7, 4] <- NA; X[8, c(1, 4)] <- NA; X[9, 1:3] <- NA
  for (cs in c("pooled", "class_specific")) {
    mp <- mixed_block(cs)
    expect_s3_class(mp, "mediation_mglm")
    th <- mixtureEM:::.mp_pack(mp)
    expect_length(th, mixtureEM:::n_parameters(mp))
    expect_length(mixtureEM:::.mp_labels(mp), length(th))
    expect_equal(mixtureEM:::.mp_pack(mixtureEM:::.mp_unpack(mp, th)), th)
    G  <- mixtureEM:::.mp_grad(mp, X)
    for (i in seq_along(th)) {
      e  <- replace(numeric(length(th)), i, 1e-6)
      fd <- (mixtureEM:::log_likelihood(mixtureEM:::.mp_unpack(mp, th + e), X) -
               mixtureEM:::log_likelihood(mixtureEM:::.mp_unpack(mp, th - e), X)) / 2e-6
      expect_lt(max(abs(G[, , i] - fd)), 1e-6)
    }
    W <- matrix(runif(2 * n), n)
    expect_equal(mixtureEM:::.mp_grad(mp, X, W = W),
                 apply(G * as.vector(W), 3, sum), tolerance = 1e-10)
  }
})

test_that("a missing binary mediator is summed and a continuous one integrated", {
  mp <- mixed_block("class_specific")
  p <- mp$parameters
  x <- c(NA, 1, NA, 1, .4, -.5)          # b1, m missing; b2 = 1; y1 = 1; y2; z
  ll <- mixtureEM:::log_likelihood(mp, rbind(x))
  z <- x[6]
  for (k in 1:2) {
    tot <- 0
    for (b1 in 0:1) {
      e1 <- p$A[k, 1] + p$G[1, 1] * z
      e2 <- p$A[k, 2] + p$G[1, 2] * z + p$H[2, 1] * b1
      pb <- stats::plogis(if (b1) e1 else -e1) * stats::plogis(e2)
      mu <- p$A[k, 3] + p$G[1, 3] * z + p$H[3, 1] * b1 + p$H[3, 2] * 1
      f <- function(m) vapply(m, function(v) {
        mm <- c(b1, 1, v)
        ey1 <- p$cint[k, 1] + sum(p$b[k, 1, ] * mm) + p$dz[1, 1] * z
        ey2 <- p$cint[k, 2] + sum(p$b[k, 2, ] * mm) + p$dz[1, 2] * z
        exp(stats::dnorm(v, mu, sqrt(p$Sm[1, 1]), log = TRUE) +
              stats::plogis(ey1, log.p = TRUE) +
              stats::dnorm(x[5], ey2, sqrt(p$Psi[1, 1]), log = TRUE))
      }, 0)
      tot <- tot + pb * stats::integrate(f, -Inf, Inf, rel.tol = 1e-12)$value
    }
    expect_equal(ll[1, k], log(tot), tolerance = 1e-9)
  }
})

test_that("a binary mediator among several: at the maximum, effects add up", {
  d <- multi_fixture(miss = TRUE)
  set.seed(3)
  n <- length(d$y)
  cl <- 1 + (rowSums(d$fit$data) < 3)
  b <- rbinom(n, 1, stats::plogis(c(-.4, .6)[cl]))
  m2 <- d$M$m2 + .5 * b
  b[sample(n, n / 10)] <- NA
  yb <- as.numeric(d$y + .4 * ifelse(is.na(b), 0, b) > stats::median(d$y, na.rm = TRUE))
  fit_b <- function(M) suppressMessages(add_outcome(
    d$fit, data.frame(y = d$y, yb = yb), mediators = M, covariates = d$z,
    correction = "ML", se = "hessian"))
  o <- fit_b(data.frame(b = b, m2 = m2))
  sm <- o$sm
  mp <- sm$models$mediation
  expect_s3_class(mp, "mediation_mglm")
  expect_false(mp$mediators_reordered)
  pieces <- lapply(sm$models, mixtureEM:::.nested_block_pack)
  lens <- lengths(pieces); th <- unlist(pieces, use.names = FALSE)
  Y  <- mixtureEM:::complete_structural_covariates(sm, o$Y)
  dv <- mixtureEM:::.nested_derivs(sm, Y, th, lens, 1e-5 * pmax(1, abs(th)))
  r  <- exp(mixtureEM:::e_step(o, o$data, NULL)$log_resp)
  g  <- colSums(dv$score(r, sweep(t(r) %*% r, 1, colSums(r), "/")))[-seq_len(lens[[1L]])]
  expect_lt(max(abs(g)), 1e-3)
  expect_true("m2 ON b" %in% mixtureEM:::.mp_labels(mp))

  ef <- mediation_effects(o)
  pick <- function(e, y, x = ef) x$estimate[x$outcome == y & x$effect == e]
  for (y in c("y", "yb")) {
    expect_equal(pick("TE", y), pick("PNDE", y) + pick("TNIE", y))
    expect_equal(pick("TE", y), pick("TNDE", y) + pick("PNIE", y))
  }
  ind <- ef$outcome == "y" & startsWith(ef$effect, "IND(")
  expect_equal(ef$effect[ind], c("IND(b)", "IND(m2)"))
  expect_equal(sum(ef$estimate[ind]), pick("TNIE", "y"))
  ser <- mediation_effects(o, structure = "serial")
  si <- ser$outcome == "y" & startsWith(ser$effect, "IND(")
  expect_equal(sum(ser$estimate[si]), pick("TNIE", "y"))
  expect_equal(attr(ser, "serial_slopes")$estimate, mp$parameters$H[2, 1])
  av <- mediation_effects(o, covariates_at = "average")
  expect_equal(av$estimate[av$effect == "TE"],
               av$estimate[av$effect == "PNDE"] + av$estimate[av$effect == "TNIE"])
  expect_output(s <- summary(o), "logit b: Class 1")

  # listed after the continuous mediator: the same fit, but no serial chain
  o2 <- fit_b(data.frame(m2 = m2, b = b))
  expect_true(o2$sm$models$mediation$mediators_reordered)
  expect_equal(sum(o2$lower_bound), sum(o$lower_bound), tolerance = 1e-8)
  expect_error(mediation_effects(o2, structure = "serial"), "must come first")
})
