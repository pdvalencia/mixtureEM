# add_outcome(mediators =, variances = "class_specific"): the mediator's
# residual variance (the mediators' covariance) and the outcomes' residual
# covariance free in every class.

var_fixture <- function(n = 600, seed = 31, P = 1, miss = FALSE) {
  set.seed(seed)
  cl <- sample(1:2, n, replace = TRUE, prob = c(.55, .45))
  U  <- sapply(1:6, function(j) rbinom(n, 1, c(.85, .15)[cl]))
  z  <- rnorm(n)
  sd_m <- c(.7, 1.6)[cl]
  m1 <- c(0, 1)[cl] + .3 * z + sd_m * rnorm(n)
  m2 <- c(0, .5)[cl] - .2 * z + c(1, .6)[cl] * rnorm(n)
  e1 <- rnorm(n); e2 <- rnorm(n)
  y1 <- c(0, .4)[cl] + .5 * m1 + .2 * z + c(.8, 1.5)[cl] * e1
  y2 <- c(0, -.3)[cl] + .3 * m1 + c(.6, .9)[cl] * (c(.5, -.4)[cl] * e1 + e2)
  if (P == 2) y1 <- y1 + .3 * m2
  if (miss) { m1[sample(n, n / 6)] <- NA; y1[sample(which(!is.na(m1)), n / 10)] <- NA }
  f <- suppressWarnings(fit_mixture(U, n_classes = 2, measurement = "binary",
                                    n_init = 5, random_state = 1))
  list(fit = f, M = if (P == 1) data.frame(m = m1) else data.frame(m1 = m1, m2 = m2),
       Y = data.frame(y1 = y1, y2 = y2), z = data.frame(z = z))
}

test_that("the class-specific block's exact derivatives match differences", {
  set.seed(7)
  for (P in 1:2) for (cs in c("pooled", "class_specific")) {
    mp <- mixtureEM:::mediation_path_model(2, n_outcomes = 2, n_mediators = P,
                                           mediator_slopes = cs,
                                           variances = "class_specific")
    expect_s3_class(mp, "mediation_multi")
    b <- array(runif(4 * P, -.5, .8), c(2, 2, P))
    if (cs == "pooled") b[2, , ] <- b[1, , ]
    Sm <- array(0, c(P, P, 2)); Psi <- array(0, c(2, 2, 2))
    Sm[, , 1] <- diag(P) + .2 * (P > 1) * (1 - diag(P)); Sm[, , 2] <- 1.7 * diag(P)
    Psi[, , 1] <- matrix(c(.8, .3, .3, 1.1), 2); Psi[, , 2] <- matrix(c(1.5, -.4, -.4, .6), 2)
    mp$parameters <- list(A = matrix(runif(2 * P), 2), G = matrix(c(.3, -.2)[seq_len(P)], 1),
                          Sm = Sm, cint = matrix(c(0, .4, .1, -.3), 2), b = b,
                          dz = matrix(c(.2, -.1), 1), Psi = Psi)
    X <- matrix(rnorm(12 * (P + 3)), 12)
    X[2, 1] <- NA; X[3, P + 1] <- NA; X[4, c(1, P + 2)] <- NA
    th <- mixtureEM:::.mp_pack(mp)
    expect_length(th, mixtureEM:::n_parameters(mp))
    G  <- mixtureEM:::.mp_grad(mp, X)
    for (i in seq_along(th)) {
      e  <- replace(numeric(length(th)), i, 1e-6)
      fd <- (mixtureEM:::log_likelihood(mixtureEM:::.mp_unpack(mp, th + e), X) -
               mixtureEM:::log_likelihood(mixtureEM:::.mp_unpack(mp, th - e), X)) / 2e-6
      expect_lt(max(abs(G[, , i] - fd)), 1e-6)
    }
    W <- matrix(runif(24), 12)
    expect_equal(mixtureEM:::.mp_grad(mp, X, W = W),
                 apply(G * as.vector(W), 3, sum), tolerance = 1e-10)
  }
})

test_that("a class-specific-variance fit is at a maximum and nests the equal one", {
  for (P in 1:2) {
    d <- var_fixture(P = P, miss = P == 1)
    for (corr in c("ML", "BCH")) {
      fit_v <- function(v) suppressMessages(add_outcome(d$fit, d$Y, mediators = d$M,
                 covariates = d$z, variances = v, correction = corr, se = "robust"))
      o  <- fit_v("class_specific"); o0 <- fit_v("equal")
      sm <- o$sm
      pieces <- lapply(sm$models, mixtureEM:::.nested_block_pack)
      lens <- lengths(pieces); th <- unlist(pieces, use.names = FALSE)
      Y <- mixtureEM:::complete_structural_covariates(sm, o$Y)
      dv <- mixtureEM:::.nested_derivs(sm, Y, th, lens, 1e-5 * pmax(1, abs(th)))
      r  <- exp(mixtureEM:::e_step(o, o$data, NULL)$log_resp)
      A  <- if (corr == "ML") r else mixtureEM:::.bch_weights(r, r, rep(1, nrow(r)))
      Cv <- if (corr == "ML") sweep(t(r) %*% r, 1, colSums(r), "/")
      g  <- colSums(dv$score(A, Cv))[-seq_len(lens[[1L]])]
      # BCH with a missing mediator stops on its relative LL change a little
      # short (a Newton step from there moves no estimate 0.5% of its SE).
      expect_lt(max(abs(g)), if (corr == "BCH" && P == 1) 5e-3 else 1e-3)
      # The equal-variance model is the class-specific one with the classes'
      # variances tied, so it cannot fit better.
      expect_gt(sum(o$lower_bound), sum(o0$lower_bound) - 1e-6)
      nv <- P * (P + 1) / 2 + 3
      expect_equal(mixtureEM:::n_parameters(sm$models$mediation) -
                     mixtureEM:::n_parameters(o0$sm$models$mediation), nv)
      lab <- mixtureEM:::.mp_labels(sm$models$mediation)
      expect_true(all(c("Residual variance y1: Class 2", "y2 WITH y1: Class 1") %in% lab))
      expect_true(all(is.finite(sm$models$mediation$parameters$ses)))
    }
  }
})

test_that("the effects keep their shape and the options they cannot take refuse", {
  d <- var_fixture()
  o <- suppressMessages(add_outcome(d$fit, d$Y, mediators = d$M, covariates = d$z,
                                    variances = "class_specific", correction = "ML"))
  e <- mediation_effects(o)
  expect_equal(nrow(e), 10L)
  expect_setequal(unique(e$effect), c("TE", "PNDE", "TNIE", "TNDE", "PNIE"))
  out <- capture.output(summary(o))
  expect_true(any(grepl("Residual variance m: Class 2", out)))
  expect_error(mediation_effects(o, structure = "serial"), "several mediators")
  d2 <- var_fixture(P = 2)
  o2 <- suppressMessages(add_outcome(d2$fit, d2$Y$y1, mediators = d2$M, covariates = d2$z,
                                     variances = "class_specific", correction = "ML"))
  expect_error(mediation_effects(o2, structure = "serial"), "differs by class")
  yb <- as.numeric(d$Y$y1 > median(d$Y$y1))
  expect_error(suppressMessages(add_outcome(d$fit, yb, mediators = d$M,
                                            variances = "class_specific")),
               "continuous for now")
})
