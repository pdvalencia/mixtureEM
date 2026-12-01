# ==============================================================================
# Growth mixture models (the structured multivariate-normal emission)
# ==============================================================================
#
# Checks that need no external oracle: the likelihood against closed-form
# densities, boundary reporting, parameter-count arithmetic, and estimation
# on simulated data with known structure.

# ------------------------------------------------------------------------------
# Level 1: the likelihood
# ------------------------------------------------------------------------------

test_that("the structured-normal likelihood is the multivariate normal density", {
  set.seed(101)
  n <- 300; ts <- 0:3
  L <- .lcga_design(ts, 1)
  Y <- matrix(rnorm(n * 4, 2, 2), n, 4)

  alpha <- rbind(c(0.5, 0.30), c(2.0, -0.20))
  psi   <- matrix(c(0.8, 0.1, 0.1, 0.3), 2, 2)
  theta <- rbind(c(0.5, 0.6, 0.7, 0.8), c(0.5, 0.6, 0.7, 0.8))

  mm <- structured_normal_model(2, L, random_effects = "intercept_slope",
                                psi = "equal", residual = "occasion")
  mm$parameters$alpha <- alpha
  mm$parameters$psi   <- list(psi, psi)
  mm$parameters$theta <- theta

  # Written out the long way on purpose: a class contributes a single
  # multivariate normal density over the whole T-vector, whose covariance is
  # Lambda Psi Lambda' + Theta. That the occasions are *not* conditionally
  # independent given class is the entire difference from LCGA.
  expected <- matrix(0, n, 2)
  for (k in 1:2) {
    mu  <- as.vector(L %*% alpha[k, ])
    Sig <- L %*% psi %*% t(L) + diag(theta[k, ])
    ch  <- chol(Sig)
    z   <- backsolve(ch, t(sweep(Y, 2, mu, "-")), transpose = TRUE)
    expected[, k] <- -0.5 * (4 * log(2 * pi) + 2 * sum(log(diag(ch))) +
                               colSums(z^2))
  }

  expect_equal(log_likelihood(mm, Y), expected, tolerance = 1e-12)
})

test_that("with no random effects the emission is the Gaussian LCGA likelihood", {
  set.seed(103)
  n <- 200; ts <- 0:3
  L <- .lcga_design(ts, 1)
  Y <- matrix(rnorm(n * 4, 1, 1.5), n, 4)

  alpha <- rbind(c(0.5, 0.30), c(2.0, -0.20))
  disp  <- c(0.8, 1.5)

  sn <- structured_normal_model(2, L, random_effects = "none",
                                residual = "constant", residual_equal = FALSE)
  sn$parameters$alpha <- alpha
  sn$parameters$psi   <- rep(list(matrix(0, 0, 0)), 2)
  sn$parameters$theta <- cbind(disp, disp, disp, disp)

  # Written out: each class a normal density along its own line, one variance
  # per class at every occasion.
  want <- sapply(1:2, function(k)
    rowSums(dnorm(Y, rep(as.vector(L %*% alpha[k, ]), each = n),
                  sqrt(disp[k]), log = TRUE)))
  expect_equal(log_likelihood(sn, Y), want, tolerance = 1e-10)
})

test_that("an unobserved occasion drops out of the likelihood", {
  set.seed(107)
  n <- 150
  L <- .lcga_design(0:3, 1)
  Y <- matrix(rnorm(n * 4), n, 4)
  Y_miss <- Y; Y_miss[1:20, 3] <- NA

  planted <- function(design) {
    mm <- structured_normal_model(2, design, random_effects = "intercept_slope",
                                  psi = "equal", residual = "occasion")
    mm$parameters$alpha <- rbind(c(0.3, 0.2), c(0.9, -0.1))
    psi <- matrix(c(0.7, 0.05, 0.05, 0.2), 2, 2)
    mm$parameters$psi   <- list(psi, psi)
    mm$parameters$theta <- rbind(c(0.4, 0.5, 0.6, 0.7), c(0.4, 0.5, 0.6, 0.7))
    mm
  }

  full <- log_likelihood(planted(L), Y_miss)

  # The same cases with occasion 3 removed from the model entirely must give the
  # same contribution. For a model with random effects this is a stronger claim
  # than it is for LCGA: the marginal of a multivariate normal over the observed
  # occasions has to equal the model built on those occasions alone, which is
  # true only because Sigma is being sub-setted rather than the density masked.
  mm3 <- planted(L[-3, , drop = FALSE])
  mm3$parameters$theta <- mm3$parameters$theta[, -3, drop = FALSE]
  drop <- log_likelihood(mm3, Y_miss[1:20, -3, drop = FALSE])

  expect_equal(full[1:20, ], drop, tolerance = 1e-12)
})

# Four occasions with a marginal variance of about 2 each: enough spread that
# the ratio test has something to be a ratio of, and no class structure, since
# these tests plant parameters rather than estimate them.
.sim_boundary_data <- function(n = 400, Tn = 4) {
  outer(rnorm(n, 0, 1), rep(1, Tn)) + matrix(rnorm(n * Tn, 0, 1), n, Tn)
}

test_that("a solution on the boundary is reported rather than passed off", {
  L  <- .lcga_design(0:3, 1)
  mm <- structured_normal_model(2, L, psi = "free", residual = "occasion",
                                residual_equal = FALSE)
  mm$parameters$alpha <- rbind(c(1, 0.5), c(3, 0.1))
  mm$parameters$psi   <- list(matrix(c(1, 0.1, 0.1, 0.3), 2, 2),
                              matrix(c(1, 0.1, 0.1, 0.3), 2, 2))
  mm$parameters$theta <- rbind(c(0.5, 0.5, 0.5, 0.5), c(0.5, 0.5, 0.5, 0.5))

  # Data whose occasions vary by about 2, so every parameter above is a healthy
  # fraction of the spread it is compared with.
  set.seed(11)
  X <- .sim_boundary_data()
  expect_length(.gmm_boundary(mm, X), 0L)

  floored <- mm
  floored$parameters$theta[2, 3] <- .sn_theta_floor
  expect_match(.gmm_boundary(floored, X), "residual variance",  all = FALSE)
  expect_match(.gmm_boundary(floored, X), "class 2 at occasion 3", all = FALSE)

  degenerate <- mm
  degenerate$parameters$psi[[1]] <- matrix(0, 2, 2)
  expect_match(.gmm_boundary(degenerate, X), "growth factors in class 1",
               all = FALSE)
  # Theta stays healthy, so the likelihood is bounded there: a real maximum
  # on the edge (the latent class growth model), not a spike.
  expect_true(all(attr(.gmm_boundary(degenerate, X), "bounded")))
})

test_that("a spike is a class on one value, judged on the data, not on the variance", {
  # The package's one definition of a collapsed fit (R/one_score.R): a class
  # whose own dispersion governs an occasion on which more than 90% of it sits
  # on one value. A small residual variance on its own is not one -- the
  # likelihood is bounded there and the solution is admissible -- while a class
  # parked on tied scores is, whatever its variance has reached so far.
  set.seed(12)
  X  <- .sim_boundary_data()
  L  <- .lcga_design(0:3, 1)
  mm <- structured_normal_model(2, L, psi = "free", residual = "occasion",
                                residual_equal = FALSE)
  mm$parameters$alpha <- rbind(c(1, 0.5), c(3, 0.1))
  mm$parameters$psi   <- list(matrix(c(1, 0.1, 0.1, 0.3), 2, 2),
                              matrix(c(1, 0.1, 0.1, 0.3), 2, 2))
  mm$parameters$theta <- rbind(rep(0.5, 4), rep(0.5, 4))
  post <- cbind(rep(0.5, nrow(X)), rep(0.5, nrow(X)))

  small <- mm
  small$parameters$theta[1, 4] <- stats::var(X[, 4]) * 8e-4
  expect_gt(small$parameters$theta[1, 4], .sn_theta_floor * 10)
  expect_length(.gmm_boundary(small, X, post = post), 0L)

  # Thirty cases tied at occasion 4, and class 1 holding nothing else.
  Xt <- X; Xt[1:30, 4] <- 1
  spike <- cbind(c(rep(1, 30), rep(0, nrow(X) - 30)), c(rep(0, 30), rep(1, nrow(X) - 30)))
  flag <- .gmm_boundary(mm, Xt, post = spike)
  expect_length(flag, 1L)
  expect_match(flag, "class 1 sits on a single value at occasion 4")
  expect_match(flag, "100% of the class at 1")

  # A class whose dispersion is held equal across the classes owns nothing to
  # collapse, so the same posteriors flag nothing.
  shared <- structured_normal_model(2, L, psi = "equal", residual = "occasion",
                                    residual_equal = TRUE)
  shared$parameters <- mm$parameters
  shared$parameters$psi <- mm$parameters$psi[1]
  shared$parameters$theta <- mm$parameters$theta[1, , drop = FALSE]
  expect_length(.gmm_boundary(shared, Xt, post = spike), 0L)

  # The whole of Psi, not one entry of it. A slope variance at zero under a
  # healthy intercept variance is the random_effects = "intercept" model and
  # must not be flagged; the whole of a class's Psi going to zero must be.
  slope_only <- mm
  slope_only$parameters$psi[[1]] <- matrix(c(1, 0, 0, 1e-5), 2, 2)
  expect_length(.gmm_boundary(slope_only, X), 0L)

  tiny <- mm
  tiny$parameters$psi[[2]] <- matrix(c(1e-4, 0, 0, 1e-5), 2, 2)
  expect_gt(min(eigen(tiny$parameters$psi[[2]])$values), 1e-7)
  expect_match(.gmm_boundary(tiny, X), "growth factors in class 2")

  # Without posteriors there is no spike test, and the floor tests still run.
  expect_length(.gmm_boundary(mm, Xt), 0L)
})

test_that("a start whose class sits on tied scores is set aside", {
  # Thirty cases tied on every occasion let a class sit on them with no spread
  # left: Sigma_k goes singular and the likelihood grows without bound. Such a
  # start outscores every meaningful one, so the search counts it as a failure
  # to converge and reports the best of the others.
  set.seed(7); n <- 200
  z   <- rbinom(n, 1, 0.4)
  eta <- cbind(rnorm(n, ifelse(z == 1, 2.5, 1.5), 0.4),
               rnorm(n, ifelse(z == 1, 0.1, 0.2), 0.08))
  Y <- eta %*% t(cbind(1, 0:3)) + matrix(rnorm(4 * n, 0, 0.25), n)
  Y[1:30, ] <- 1

  L  <- .lcga_design(0:3, 1)
  mm <- structured_normal_model(2, L, psi = "free", residual = "occasion",
                                residual_equal = FALSE)
  mm$parameters$alpha <- rbind(c(1, 0), c(2, 0.2))
  mm$parameters$psi   <- list(matrix(c(.1, 0, 0, .01), 2), matrix(c(.1, 0, 0, .01), 2))
  mm$parameters$theta <- rbind(rep(.06, 4), rep(.06, 4))
  state <- function(p1) list(mm = mm, sample_weights = rep(1, n),
                             log_resp = log(cbind(p1, 1 - p1)))
  mixed <- rep(0.5, n)
  on_ties <- c(rep(1, 30), rep(0, n - 30))
  expect_false(.em_state_degenerate(state(mixed), Y))
  expect_true(.em_state_degenerate(state(on_ties), Y))
  expect_true(.em_state_degenerate(c(state(mixed), spike_stopped = TRUE), Y))

  skip_on_cran()
  off <- list(categorical = 0, latent = 0, variances = 0, poisson = 0)
  fit <- suppressWarnings(fit_gmm(Y, n_classes = 2, times = 4, residual_equal = FALSE,
                 n_init = 4, random_state = 1, bayes_constants = off, family = "gaussian"))
  expect_null(.one_score_cells(fit$mm, fit$data, exp(fit$log_resp)))
  expect_gt(fit$metrics$n_set_aside, 0L)
  expect_lt(fit$metrics$ll, max(fit$start_lls) - 100)
  expect_equal(fit$metrics$n_starts, 4L - fit$metrics$n_set_aside)
  expect_output(print(fit), "Set aside")
})

test_that("fitting random effects to data that have none warns and goes negative", {
  # No within-class variation in the growth factors: every case sits on its
  # class's line up to occasion noise, which is an LCGA. Psi is estimated
  # without bounds, so its variances land on either side of zero by sampling
  # noise -- here below it -- and a user who asked for a growth mixture model
  # should be told that is what happened, and pointed at the model the data
  # support, rather than reading a variance of -0.03 as an estimate.
  set.seed(151)
  n <- 400; Tn <- 4
  cls <- rbinom(n, 1, 0.5)
  Y <- outer(ifelse(cls == 1, 3, 0), rep(1, Tn)) +
    outer(ifelse(cls == 1, 0.8, -0.2), 0:3) +
    matrix(rnorm(n * Tn), n, Tn)

  expect_warning(
    fit <- fit_gmm(Y, times = 4, n_classes = 2, n_init = 5, random_state = 3, family = "gaussian"),
    "outside its usual range.*random_effects = \"(none|intercept)\"")
  expect_match(fit$growth$inadmissible, "variance is -", fixed = TRUE,
               all = FALSE)
  expect_lt(max(diag(fit$growth$psi[[1]])), 0.05)

  # And it is still there on a later print(), not only as a transient warning.
  expect_output(print(fit), "NOTE - growth-factor covariance outside")
})

# ------------------------------------------------------------------------------
# Behaviour of the emission and the wrapper
# ------------------------------------------------------------------------------

# Two classes with genuine within-class variation in both growth factors.
#
# Simulating without random effects would be a trap rather than a simplification:
# Psi would converge to zero, which is a boundary solution the fit warns about,
# and every assertion that involves Psi would then be testing the degenerate
# case instead of the model.
.sim_gmm <- function(n = 600, Tn = 4, prob = 0.5, sd_i = 1.0, sd_s = 0.35,
                     sd_e = 0.7) {
  cls   <- rbinom(n, 1, prob)
  icept <- ifelse(cls == 1, 3, 0) + rnorm(n, 0, sd_i)
  slope <- ifelse(cls == 1, 0.8, -0.2) + rnorm(n, 0, sd_s)
  outer(icept, rep(1, Tn)) + outer(slope, seq.int(0L, Tn - 1L)) +
    matrix(rnorm(n * Tn, 0, sd_e), n, Tn)
}

test_that("free parameters are counted from the constraints, not the storage", {
  L <- .lcga_design(0:4, 1)
  np <- function(...) n_parameters(structured_normal_model(3, L, ...))

  # 3 classes x 2 growth means = 6, then the covariance structure.
  expect_equal(np(random_effects = "intercept_slope", psi = "equal",
                  residual = "constant", residual_equal = TRUE), 6 + 3 + 1)
  expect_equal(np(random_effects = "intercept_slope", psi = "equal",
                  residual = "occasion", residual_equal = TRUE), 6 + 3 + 5)
  expect_equal(np(random_effects = "intercept_slope", psi = "free",
                  residual = "occasion", residual_equal = FALSE),
               6 + 3 * 3 + 5 * 3)
  expect_equal(np(random_effects = "intercept", psi = "equal",
                  residual = "occasion", residual_equal = TRUE), 6 + 1 + 5)
  expect_equal(np(random_effects = "none", psi = "equal",
                  residual = "occasion", residual_equal = TRUE), 6 + 0 + 5)
  # Class-specific variances, one shared covariance: 3 x 2 + 1.
  expect_equal(np(random_effects = "intercept_slope", psi = "variances",
                  residual = "occasion", residual_equal = TRUE), 6 + 7 + 5)
  # With one random effect there is no covariance to share.
  expect_equal(np(random_effects = "intercept", psi = "variances",
                  residual = "occasion", residual_equal = TRUE),
               np(random_effects = "intercept", psi = "free",
                  residual = "occasion", residual_equal = TRUE))
})

test_that("psi = \"variances\" shares the covariance and climbs its own Q", {
  # The Psi update has no closed form under this constraint. It has to keep
  # the covariance identical across classes, keep every Psi_k positive
  # definite, and never lower the expected complete-data log-likelihood it
  # maximises -- which is what keeps EM monotone.
  S <- list(matrix(c(1.0, 0.30, 0.30, 0.20), 2),
            matrix(c(0.4, -0.05, -0.05, 0.50), 2))
  n <- c(300, 150)
  num <- Map(`*`, S, n)
  Q <- function(P) -0.5 * sum(vapply(1:2, function(k)
    n[k] * (as.numeric(determinant(P[[k]])$modulus) +
              sum(diag(solve(P[[k]], S[[k]])))), numeric(1)))
  start <- rep(list(diag(c(0.5, 0.3))), 2)
  P <- .sn_psi_variances(num, n, start)
  expect_equal(P[[1]][1, 2], P[[2]][1, 2])
  expect_true(all(vapply(P, function(M) min(eigen(M)$values) > 0, logical(1))))
  expect_gt(Q(P), Q(start))
  # At the maximum each class's variance is where its own score is zero, and
  # the covariance where the scores summed over classes are.
  G <- lapply(1:2, function(k) {
    Pi <- solve(P[[k]]); 0.5 * n[k] * (Pi %*% S[[k]] %*% Pi - Pi)
  })
  expect_lt(max(abs(c(diag(G[[1]]), diag(G[[2]]), G[[1]][1, 2] + G[[2]][1, 2]))),
            1e-4)
})

test_that("the psi = \"variances\" update reaches its maximum with three growth factors and an empty class", {
  # Newton's method on Q, tried before the general search: at its answer every
  # live class's variance score and the summed covariance scores are zero to
  # rounding, an empty class keeps its variances and takes the shared
  # covariances, and Q has not fallen.
  set.seed(3)
  S <- lapply(1:3, function(k) {
    Z <- matrix(rnorm(120), 40) %*% diag(c(1, 0.5, 0.3)); crossprod(Z) / 40 })
  n <- c(250, 120, 0)
  num <- Map(`*`, S, n)
  start <- rep(list(diag(c(0.8, 0.3, 0.1))), 3)
  P <- .sn_psi_variances(num, n, start)
  lt <- lower.tri(diag(3))
  expect_equal(P[[1]][lt], P[[2]][lt])
  expect_equal(P[[3]][lt], P[[1]][lt])
  expect_equal(diag(P[[3]]), diag(start[[3]]))
  G <- lapply(1:2, function(k) {
    Pi <- solve(P[[k]]); 0.5 * n[k] * (Pi %*% S[[k]] %*% Pi - Pi)
  })
  expect_lt(max(abs(c(diag(G[[1]]), diag(G[[2]]), (G[[1]] + G[[2]])[lt]))), 1e-5)
  Q <- function(P) -0.5 * sum(vapply(1:2, function(k)
    n[k] * (as.numeric(determinant(P[[k]])$modulus) +
              sum(diag(solve(P[[k]], S[[k]])))), numeric(1)))
  expect_gt(Q(P), Q(start))
})

test_that("psi = \"variances\" hands its starts to the Newton finish, as psi = \"free\" does", {
  L <- .lcga_design(0:4, 1)
  sched <- function(...) {
    mm <- structured_normal_model(3, L, ...)
    c(mm$em_finish_after %||% NA, mm$qn_curvature$em_finish_after %||% NA)
  }
  expect_identical(sched(psi = "variances"), sched(psi = "free"))
  expect_identical(sched(psi = "variances"), c(300L, 50L))
  # Class-varying residuals keep the plain EM schedule.
  expect_identical(sched(psi = "variances", residual_equal = FALSE), c(NA, NA))
})

test_that("a Psi outside the cone with a positive definite Sigma is a valid fit, and says so", {
  # The likelihood sees Psi only through Sigma = Lambda Psi Lambda' + Theta.
  # A slightly negative slope variance with a healthy Theta leaves Sigma
  # positive definite, so the density exists and is the one written out.
  L  <- .lcga_design(0:3, 1)
  mm <- structured_normal_model(2, L, psi = "variances")
  mm$parameters$alpha <- rbind(c(0, 0.2), c(2, -0.1))
  mm$parameters$psi   <- list(matrix(c(0.5, 0.02, 0.02, -0.004), 2),
                              matrix(c(0.8, 0.02, 0.02, 0.10), 2))
  mm$parameters$theta <- matrix(0.5, 2, 4)
  set.seed(7)
  Y <- matrix(rnorm(40), 10, 4)
  ll <- log_likelihood(mm, Y)
  expect_true(all(is.finite(ll)))
  Sig <- L %*% mm$parameters$psi[[1]] %*% t(L) + diag(0.5, 4)
  r <- Y[1, ] - as.vector(L %*% mm$parameters$alpha[1, ])
  expect_equal(ll[1, 1], -0.5 * (4 * log(2 * pi) +
                                   as.numeric(determinant(Sig)$modulus) +
                                   sum(r * solve(Sig, r))))

  # The report names the class and the quantity, calls the fit valid, and
  # gives both remedies a shared covariance can need.
  lines <- .gmm_inadmissible(mm)
  expect_identical(lines, "in class 1 the linear variance is -0.004")
  msg <- .gmm_inadmissible_message(lines, mm)
  expect_match(msg, "valid maximum")
  expect_match(msg, "random_effects = \"intercept\"", fixed = TRUE)
  expect_match(msg, "psi = \"free\"", fixed = TRUE)
  # It is not reported as a collapse, whose advice about BIC would be wrong.
  expect_false(any(grepl("no within-class variation", .gmm_boundary(mm))))

  # Once Sigma itself stops being positive definite there is no likelihood,
  # and the class reads NaN, which is what makes the finish refuse the step.
  mm$parameters$psi[[1]][2, 2] <- -0.2
  expect_true(all(is.nan(log_likelihood(mm, Y)[, 1])))

  # The same in the last class, the others untouched.
  mm$parameters$psi[[1]][2, 2] <- -0.004
  ok <- log_likelihood(mm, Y)[, 1]
  mm$parameters$psi[[2]][2, 2] <- -0.2
  ll <- log_likelihood(mm, Y)
  expect_true(all(is.nan(ll[, 2])))
  # Equal to the rounding, not bit for bit: every class is evaluated in one
  # batched product, whose summation order can differ by platform.
  expect_equal(ll[, 1], ok, tolerance = 1e-12)
})

test_that("a residual variance whose maximum is below zero is estimated there, and says so", {
  # The last occasion carries no measurement error at all, and the classes
  # are close, so the maximum puts its residual variance a little below zero
  # while every class's Sigma stays positive definite.
  set.seed(7); n <- 300
  ts <- c(0, 1, 3, 4, 6); L <- cbind(1, ts)
  cl <- sample(2, n, TRUE, c(.6, .4))
  eta <- rbind(c(2, 0), c(2.5, .15))[cl, ] +
    matrix(rnorm(2 * n), n) %*% chol(matrix(c(.5, .02, .02, .02), 2))
  X <- round(eta %*% t(L) +
               sweep(matrix(rnorm(5 * n), n), 2, c(.63, .63, .63, .63, 0), "*"), 3)
  colnames(X) <- paste0("y", 1:5)
  w <- character(0)
  fit <- withCallingHandlers(
    fit_gmm(X, n_classes = 2, times = 5, time_scores = ts,
            bayes_constants = list(categorical = 0, latent = 0, variances = 0),
            n_init = 4, random_state = 3, n_cores = 1, family = "gaussian"),
    warning = function(cw) { w <<- c(w, conditionMessage(cw)); invokeRestart("muffleWarning") })
  th <- fit$mm$parameters$theta[1, ]
  expect_lt(th[5], 0)
  expect_true(all(th[1:4] > 0.2))
  expect_equal(as.integer(fit$metrics$n_params), 13L)
  # The reported log-likelihood is the mixture density at the reported
  # parameters, written out.
  d <- vapply(1:2, function(k) {
    S <- L %*% fit$mm$parameters$psi[[k]] %*% t(L) + diag(fit$mm$parameters$theta[k, ])
    expect_gt(min(eigen(S, only.values = TRUE)$values), 0)
    ch <- chol(S)
    z <- backsolve(ch, t(X) - as.vector(L %*% fit$mm$parameters$alpha[k, ]), transpose = TRUE)
    log(fit$weights[k]) - sum(log(diag(ch))) - 2.5 * log(2 * pi) - colSums(z^2) / 2
  }, numeric(n))
  m <- apply(d, 1, max)
  expect_lt(abs(sum(m + log(rowSums(exp(d - m)))) - fit$metrics$ll), 1e-6)
  # One warning names the column and the value and gives both remedies; the
  # floor note does not appear, since nothing is held at a floor.
  hit <- grep("estimated below zero", w, value = TRUE)
  expect_length(hit, 1L)
  expect_match(hit, "y1@T5", fixed = TRUE)
  expect_match(hit, "value = 0", fixed = TRUE)
  expect_match(hit, "label", fixed = TRUE)
  expect_false(any(grepl("estimation floor", w)))
})

test_that("EM at the edge of the cone steps across it and stays monotone", {
  # A class with no slope variation at all: its slope variance's maximum sits
  # below zero about half the time. The random-effects update can only creep
  # towards zero; at the edge the M-step climbs the observed-data likelihood
  # instead, which carries Psi across while every Sigma stays positive definite.
  set.seed(4)
  n <- 500; Tn <- 4
  cls <- rbinom(n, 1, 0.3)
  icept <- ifelse(cls == 1, 3, 0) + rnorm(n, 0, 0.8)
  slope <- ifelse(cls == 1, 0.8, -0.2) + ifelse(cls == 1, 0, rnorm(n, 0, 0.35))
  Y <- outer(icept, rep(1, Tn)) + outer(slope, 0:3) +
    matrix(rnorm(n * Tn, 0, 0.7), n, Tn)
  L  <- .lcga_design(0:3, 1)
  mm <- structured_normal_model(2, L, psi = "free", residual_equal = TRUE)
  mm$parameters$alpha <- rbind(c(0, -0.2), c(3, 0.8))
  mm$parameters$psi   <- list(diag(c(0.64, 0.12)), diag(c(0.64, 1e-8)))
  mm$parameters$theta <- matrix(0.49, 2, Tn)
  w <- c(0.7, 0.3)
  expect_true(.sn_psi_at_edge(mm))

  ll <- function(mm, w) {
    le <- sweep(log_likelihood(mm, Y), 2, log(w), "+")
    m <- apply(le, 1, max)
    list(ll = sum(m + log(rowSums(exp(le - m)))), R = exp(le - m) / rowSums(exp(le - m)))
  }
  e <- ll(mm, w); trace <- e$ll
  for (i in 1:30) {
    mm <- m_step(mm, Y, e$R); w <- colMeans(e$R)
    e <- ll(mm, w); trace <- c(trace, e$ll)
  }
  expect_true(all(diff(trace) > -1e-8))
  expect_lt(mm$parameters$psi[[2]][2, 2], 0)
  expect_true(all(eigen(.sn_sigma(mm, 2), only.values = TRUE)$values > 0))
})

test_that("a differenced score next to where the model stops existing is one-sided", {
  # The finish differences the case log-likelihoods. A point a hair inside the
  # region where every Sigma_k is positive definite has one side of its
  # difference outside it, which reads NaN; the score there comes from the
  # side that exists rather than poisoning the gradient.
  case_ll <- function(p) if (p[1] > 1) rep(NaN, 3) else c(1, 2, 3) * p[1] + p[2]
  S <- .qn_fd_scores(case_ll, c(1 - 1e-6, 0.5), 1:2)
  expect_true(all(is.finite(S)))
  expect_equal(S[, 1], c(1, 2, 3), tolerance = 1e-6)
  expect_equal(S[, 2], c(1, 1, 1), tolerance = 1e-6)
})

test_that("the identification arithmetic is right, and fit_gmm() stays inside it", {
  # A class supplies T(T+1)/2 distinct covariance elements and spends
  # q(q+1)/2 + (1 or T) of them.
  expect_error(.gmm_check_identified(4L, 4L, FALSE), "not identified")
  expect_error(.gmm_check_identified(2L, 2L, FALSE), "not identified")
  expect_silent(.gmm_check_identified(4L, 3L, FALSE))   # 10 spent of 10
  expect_silent(.gmm_check_identified(4L, 2L, FALSE))   # 7 spent of 10
  expect_silent(.gmm_check_identified(4L, 2L, TRUE))    # 4 spent of 10

  # With a polynomial design the check can never actually fire, and it is worth
  # knowing why rather than discovering it as dead code: fit_gmm() already
  # requires degree + 1 < times, and every random effect is a column of the
  # design, so q <= degree + 1 <= T - 1. At the extreme q = T - 1 the two sides
  # are equal, never unequal:
  for (Tn in 3:8)
    expect_equal((Tn - 1) * Tn / 2 + Tn, Tn * (Tn + 1) / 2)

  # The check therefore guards the emission's contract rather than this
  # wrapper's, which matters because the same emission takes a non-polynomial
  # Lambda when factor mixture models arrive. The wrapper's own rule is what
  # rejects an over-parameterised trajectory.
  set.seed(109)
  Y <- matrix(rnorm(200 * 3), 200, 3)
  expect_error(fit_gmm(Y, times = 3, n_classes = 2, degree = 2, family = "gaussian"),
               "would reproduce the occasion means exactly")

  # Just identified is allowed: 10 available, 6 for Psi and 4 residuals spent.
  Y4 <- matrix(rnorm(200 * 4), 200, 4)
  expect_no_error(
    suppressWarnings(
      fit_gmm(Y4, times = 4, n_classes = 2, degree = 2, random_effects = "all",
              residual = "occasion", n_init = 2, random_state = 1, family = "gaussian")))
})

test_that("estimation recovers a simulated growth mixture", {
  set.seed(2024)
  n <- 800; Tn <- 5
  cls   <- rbinom(n, 1, 0.5)
  icept <- ifelse(cls == 1, 4, 1) + rnorm(n, 0, 1.0)
  slope <- ifelse(cls == 1, 1.0, 0.1) + rnorm(n, 0, 0.3)
  Y <- outer(icept, rep(1, Tn)) + outer(slope, 0:(Tn - 1)) +
    matrix(rnorm(n * Tn, 0, 0.6), n, Tn)

  fit <- fit_gmm(Y, times = Tn, n_classes = 2, n_init = 10, random_state = 3, family = "gaussian")

  up <- which.max(fit$growth$means[, 2])
  expect_equal(unname(fit$growth$means[up, ]), c(4, 1.0), tolerance = 0.15)
  expect_equal(unname(fit$growth$means[-up, ]), c(1, 0.1), tolerance = 0.15)
  # Psi is class-equal by default, and the simulation used the same one.
  expect_equal(diag(fit$growth$psi[[1]]), c(1.0, 0.3^2), tolerance = 0.1,
               ignore_attr = TRUE)
  expect_equal(mean(fit$growth$residual_variance), 0.6^2, tolerance = 0.05)
  expect_true(fit$converged)
})

test_that("FIML keeps cases with unobserved occasions", {
  set.seed(113)
  n <- 800; Tn <- 5
  cls   <- rbinom(n, 1, 0.5)
  icept <- ifelse(cls == 1, 4, 1) + rnorm(n, 0, 1.0)
  slope <- ifelse(cls == 1, 1.0, 0.1) + rnorm(n, 0, 0.3)
  Y <- outer(icept, rep(1, Tn)) + outer(slope, 0:(Tn - 1)) +
    matrix(rnorm(n * Tn, 0, 0.6), n, Tn)
  Y[sample(seq_len(n), 150), 4] <- NA
  Y[sample(seq_len(n), 100), 5] <- NA

  fit <- fit_gmm(Y, times = Tn, n_classes = 2, n_init = 10, random_state = 3, family = "gaussian")

  expect_equal(nrow(fit$data), n)
  expect_equal(fit$missing_data$n_missing, 250L)
  up <- which.max(fit$growth$means[, 2])
  expect_equal(unname(fit$growth$means[up, ]), c(4, 1.0), tolerance = 0.2)
  expect_true(all(fit$growth$residual_variance > 0))
})

test_that("time_scores rescale the slope without moving the fit", {
  set.seed(127)
  Y <- .sim_gmm(n = 500)

  a <- fit_gmm(Y, times = 4, n_classes = 2, n_init = 5, random_state = 3, family = "gaussian")
  b <- fit_gmm(Y, times = 4, n_classes = 2, n_init = 5, random_state = 3,
               time_scores = c(0, 2, 4, 6), family = "gaussian")

  expect_equal(a$metrics$ll, b$metrics$ll, tolerance = 1e-4)
  expect_equal(a$growth$means[, 1], b$growth$means[, 1], tolerance = 1e-3)
  expect_equal(a$growth$means[, 2], 2 * b$growth$means[, 2], tolerance = 1e-3)
  # Halving the slope halves its standard deviation, so the slope variance goes
  # down by four and the covariance by two.
  expect_equal(a$growth$psi[[1]][2, 2], 4 * b$growth$psi[[1]][2, 2],
               tolerance = 1e-2)
  expect_equal(a$growth$psi[[1]][1, 2], 2 * b$growth$psi[[1]][1, 2],
               tolerance = 1e-2)
})

test_that("classes are sorted by size with all three parameter blocks together", {
  set.seed(131)
  Y <- .sim_gmm(n = 600, prob = 0.25)

  fit <- suppressWarnings(
    fit_gmm(Y, times = 4, n_classes = 2, psi = "free", residual_equal = FALSE,
            n_init = 10, random_state = 5, family = "gaussian"))

  expect_true(fit$weights[1] >= fit$weights[2])
  # The larger class is the one at zero, so after sorting the first row of every
  # per-class block must belong to it. A block left unpermuted would pair the
  # big class's mean with the small class's variances.
  expect_lt(fit$growth$means[1, 1], fit$growth$means[2, 1])
  expect_lt(fit$growth$residual_variance[1, 1], 4)
  expect_equal(length(fit$growth$psi), 2L)
})

test_that("print and plot work, with and without random effects", {
  set.seed(137)
  Y <- .sim_gmm(n = 400)

  g <- fit_gmm(Y, times = 4, n_classes = 2, n_init = 5, random_state = 1, family = "gaussian")
  l <- fit_gmm(Y, times = 4, n_classes = 2, random_effects = "none",
               n_init = 5, random_state = 1, family = "gaussian")

  out_g <- paste(capture.output(print(g)), collapse = "\n")
  out_l <- paste(capture.output(print(l)), collapse = "\n")
  expect_match(out_g, "GROWTH FACTOR \\(CO\\)VARIANCE")
  expect_match(out_g, "held equal across classes")
  expect_match(out_g, "intercept, linear")
  expect_false(grepl("GROWTH FACTOR \\(CO\\)VARIANCE", out_l))
  expect_match(out_l, "none \\(latent class growth analysis\\)")

  pdf(NULL); on.exit(dev.off())
  expect_no_error(plot(g))
  expect_no_error(plot(g, observed = "cases"))
  expect_no_error(plot(g, observed = "none"))
})

test_that("the BLRT generator draws whole correlated trajectories", {
  set.seed(139)
  Y <- .sim_gmm(n = 800)
  fit <- fit_gmm(Y, times = 4, n_classes = 2, n_init = 5, random_state = 1, family = "gaussian")

  set.seed(11)
  N   <- 4000
  cl  <- rep(1L, N)
  gen <- generate_synthetic_data(fit$mm, cl, N)
  expect_equal(dim(gen), c(N, 4L))

  # The point of the generator for this emission: within a class the occasions
  # are correlated, because the random effects are what a case carries across
  # all of them. Generating occasion by occasion would give a diagonal
  # covariance and a null distribution for a model nobody fitted.
  expect_equal(cov(gen), .sn_sigma(fit$mm, 1L), tolerance = 0.15,
               ignore_attr = TRUE)
  expect_gt(cor(gen[, 1], gen[, 2]), 0.3)
  expect_equal(colMeans(gen), fit$growth$fitted[1, ], tolerance = 0.1,
               ignore_attr = TRUE)
})

test_that("predictors of class membership ride the existing machinery", {
  skip_on_cran()
  set.seed(31)
  Y <- .sim_gmm()
  x <- rnorm(nrow(Y))

  fit <- suppressMessages(
    fit_gmm(Y, times = 4, n_classes = 2, predictors = x, n_steps = 1,
            n_init = 10, random_state = 2026, family = "gaussian"))

  # 12 measurement + 1 proportion becomes 12 + 2 regression parameters, since
  # the covariate model replaces the pooled class weights entirely.
  expect_equal(fit$metrics$n_params, 13L)
  expect_true(all(is.finite(fit$sm$parameters$beta)))
  expect_equal(unname(fit$sm$parameters$beta[2, ]), c(0, 0))
})

# ------------------------------------------------------------------------------
# Reporting: the parameters as a table, class enumeration, the BLRT
# ------------------------------------------------------------------------------

test_that("measurement_summary() returns the growth parameters as a table", {
  set.seed(141)
  Y <- .sim_gmm(n = 400)
  fit <- fit_gmm(Y, times = 4, n_classes = 2, n_init = 5, random_state = 1, family = "gaussian")

  out <- capture.output(tab <- measurement_summary(fit))
  expect_s3_class(tab, "data.frame")
  # `overall` is carried so the growth table has the same columns as every
  # other measurement table, and is always NA here: a growth factor mean has no
  # sample marginal to be compared against.
  expect_named(tab, c("block", "parameter", "item", "category", "class",
                      "estimate", "overall"))
  expect_true(all(is.na(tab$overall)))
  expect_setequal(unique(tab$parameter),
                  c("growth_mean", "growth_variance", "growth_covariance",
                    "residual_variance", "fitted"))

  # The table is the printed output, not a second calculation of it. as.vector()
  # of a K x p matrix walks class fastest within parameter, which is the order
  # the rows are built in and the order measurement_summary.default() uses.
  gm <- tab[tab$parameter == "growth_mean", ]
  expect_equal(gm$estimate, as.vector(fit$growth$means))
  expect_setequal(gm$item, fit$growth$factor_names)

  # A parameter held equal across classes is repeated, not dropped: one row per
  # class is what makes the table joinable to anything else per class.
  gv <- tab[tab$parameter == "growth_variance", ]
  expect_equal(nrow(gv), 2L * length(fit$growth$random_names))
  expect_equal(gv$estimate[gv$class == 1], gv$estimate[gv$class == 2])
  expect_match(paste(out, collapse = "\n"), "held equal across classes")

  # And a (binary) LCGA gets the same treatment through the same method.
  Yb <- matrix(rbinom(length(Y), 1, 0.4), nrow(Y))
  l <- fit_lcga(Yb, times = 4, n_classes = 2, family = "binomial", n_init = 5,
                random_state = 1)
  ltab <- capture.output(lt <- measurement_summary(l))
  expect_setequal(unique(lt$parameter), c("growth_mean", "fitted"))
  expect_equal(lt$estimate[lt$parameter == "growth_mean"],
               as.vector(l$growth$coefficients))
})

test_that("compare_longitudinal() enumerates growth classes from one class up", {
  set.seed(143)
  Y <- .sim_gmm(n = 300)

  res <- suppressMessages(
    compare_longitudinal(Y, model = "gmm", times = 4, k_range = 1:2,
                         n_init = 3, random_state = 1, verbose = FALSE, family = "gaussian"))

  expect_equal(res$fit_table$Classes, 1:2)
  expect_named(res$models, c("K1", "K2"))
  expect_s3_class(res$models$K2, "gmm")
  # The one-class model is the latent growth curve model, and it has no
  # classification, so its entropy cell is empty rather than a misleading 1.
  expect_true(is.na(res$fit_table$Entropy[1]))
  expect_lt(res$fit_table$BIC[2], res$fit_table$BIC[1])

  # The default range starts at one class for a growth model and at two for the
  # others, which is the only place the two differ.
  expect_equal(formals(compare_longitudinal)$k_range, NULL)
})

test_that("blrt() reads a growth specification off the fitted model", {
  set.seed(147)
  Y <- .sim_gmm(n = 200)
  fit <- fit_gmm(Y, times = 4, n_classes = 2, psi = "free",
                 residual = "constant", random_effects = "intercept",
                 n_init = 3, random_state = 1, family = "gaussian")

  spec <- .blrt_growth_spec(fit)
  expect_equal(spec$measurement, "structured_normal")
  expect_equal(spec$indicators, fit$data, ignore_attr = TRUE)
  expect_equal(spec$args$design, fit$growth$design)
  expect_equal(spec$args$psi, "free")
  expect_equal(spec$args$residual, "constant")
  expect_equal(spec$args$random_effects, "intercept")
  # The fit's own priors travel with it, so a plain-ML fit is bootstrapped as
  # plain ML (0.8-8).
  off <- list(latent = 0, variances = 0)
  f0 <- fit_gmm(Y, times = 4, n_classes = 1, n_init = 2, random_state = 1,
                family = "gaussian", bayes_constants = off)
  expect_false(is.null(f0$bayes_constants))
  expect_equal(.blrt_growth_spec(f0)$args$bayes_constants, f0$bayes_constants)

  # A discrete LCGA carries a family instead of a covariance structure; the
  # continuous one is the structured normal with no random effects.
  Yb <- matrix(rbinom(length(Y), 1, 0.4), nrow(Y))
  l <- fit_lcga(Yb, times = 4, n_classes = 2, family = "binomial", n_init = 3,
                random_state = 1)
  lspec <- .blrt_growth_spec(l)
  expect_equal(lspec$measurement, "lcga")
  expect_equal(lspec$args$family, "binomial")
  g <- fit_lcga(Y, times = 4, n_classes = 2, family = "gaussian", n_init = 3,
                random_state = 1)
  expect_equal(.blrt_growth_spec(g)$measurement, "structured_normal")

  # Anything else is told where its specification does belong.
  X <- matrix(rbinom(200, 1, 0.5), 50, 4)
  flat <- fit_mixture(X, n_classes = 2, measurement = "binary", n_init = 2)
  expect_error(.blrt_growth_spec(flat), "fit_gmm() or fit_lcga()", fixed = TRUE)
})

test_that("the BLRT runs end to end on a growth model", {
  skip_on_cran()
  set.seed(149)
  Y <- .sim_gmm(n = 200)
  fit <- fit_gmm(Y, times = 4, n_classes = 1, n_init = 3, random_state = 1, family = "gaussian")

  res <- suppressMessages(suppressWarnings(
    blrt(k_small = 1, k_large = 2, from_fit = fit, n_reps = 3,
         n_init_base = 3, n_init_boot = 2, verbose = FALSE)))

  expect_s3_class(res, "blrt_test")
  expect_length(res$null_dist, 3L)
  expect_gt(res$obs_diff, 0)
  expect_true(is.finite(res$p_value))
})

test_that("blrt(fits =) uses the observed fits as they are", {
  skip_on_cran()
  set.seed(149)
  Y  <- .sim_gmm(n = 200)
  f1 <- fit_gmm(Y, times = 4, n_classes = 1, n_init = 3, random_state = 1, family = "gaussian")
  f2 <- fit_gmm(Y, times = 4, n_classes = 2, n_init = 3, random_state = 1, family = "gaussian")

  res <- suppressMessages(suppressWarnings(
    blrt(k_small = 1, k_large = 2, fits = list(f1, f2), n_reps = 2,
         n_init_boot = 2, verbose = FALSE)))
  expect_equal(res$ll_small, f1$metrics$ll)
  expect_equal(res$ll_large, f2$metrics$ll)
  expect_equal(res$obs_diff, 2 * (f2$metrics$ll - f1$metrics$ll))
  expect_length(res$null_dist, 2L)

  expect_error(blrt(k_small = 1, k_large = 2, fits = list(f2, f1), n_reps = 2),
               "has 2 and 1 classes")
  expect_error(blrt(k_small = 1, k_large = 2, fits = list(f1), n_reps = 2),
               "list of two fitted models")
})

test_that("a weighted growth-model BLRT rescales by the null model's design effect", {
  set.seed(149)
  Y <- .sim_gmm(n = 200)
  w <- exp(rnorm(200, 0, 0.5))
  fit <- fit_gmm(Y, times = 4, n_classes = 1, n_init = 2, random_state = 1, family = "gaussian")
  res <- suppressWarnings(
    blrt(k_small = 1, k_large = 2, from_fit = fit, n_reps = 2,
         n_init_base = 2, n_init_boot = 1, verbose = FALSE, weights = w))
  expect_true(res$scaled)
  expect_true(is.finite(res$p_value))

  # The factor is the weighted one-class fit's c = tr(A^-1 B) / p.
  f1 <- fit_gmm(Y, times = 4, n_classes = 1, n_init = 2, random_state = 1,
                weights = w, family = "gaussian")
  expect_equal(res$scaling_factor,
               .scaling_pieces(.nested_fit_info(f1))$c, tolerance = 1e-6)
})

test_that("the VLMR test runs on a growth model", {
  set.seed(149)
  Y <- .sim_gmm(n = 200)
  f1 <- fit_gmm(Y, times = 4, n_classes = 1, n_init = 2, random_state = 1, family = "gaussian")
  f2 <- fit_gmm(Y, times = 4, n_classes = 2, n_init = 3, random_state = 1, family = "gaussian")

  # The step-one packing of a growth model and the finish's (R/qn_pack.R) are
  # two coordinates for one model; the test uses only eigenvalues, so it must
  # not depend on which of them it is given.
  expect_false(is.null(.step1_pack(f2)))
  res <- .vlmr_pair(f1, f2, c("standard", "robust"))
  res_fin <- local({
    local_mocked_bindings(.joint_pack = function(model_state) NULL)
    .vlmr_pair(f1, f2, c("standard", "robust"))
  })
  for (v in c("standard", "robust"))
    expect_equal(res[[v]][c("mean", "sd", "p")], res_fin[[v]][c("mean", "sd", "p")],
                 tolerance = 1e-4)
  expect_null(res$reason)
  expect_equal(res$LR, 2 * (f2$metrics$ll - f1$metrics$ll), tolerance = 1e-6)
  for (v in c("standard", "robust")) {
    expect_gt(res[[v]]$mean, 0)
    expect_gt(res[[v]]$sd, 0)
    expect_true(res[[v]]$p >= 0 && res[[v]]$p <= 1)
  }
})

test_that("growth factors at zero over healthy residuals are a bounded edge, not a collapse", {
  # The likelihood sees Psi only through Sigma = Lambda Psi Lambda' + Theta.
  # Psi at zero with Theta healthy leaves Sigma well away from singular: a real
  # maximum, the latent class growth model one variance heavier, which stays
  # a candidate for the best K (user, 2026-11-23). Only a Sigma that is itself
  # closing is a spike.
  L  <- .lcga_design(0:3, 1)
  mm <- structured_normal_model(2, L, psi = "variances")
  mm$parameters$alpha <- rbind(c(0, 0.2), c(2, -0.1))
  mm$parameters$psi   <- list(diag(1e-6, 2), diag(1e-6, 2))
  mm$parameters$theta <- matrix(0.5, 2, 4)
  set.seed(3)
  X <- matrix(rnorm(400, sd = 1.2), 100, 4)
  b <- .gmm_boundary(mm, X)
  expect_match(b, "no within-class variation left", all = FALSE)
  expect_true(all(attr(b, "bounded")))
  # Theta closing with Psi: the same finding is a spike.
  mm$parameters$theta[1, 2] <- 1e-4
  b2 <- .gmm_boundary(mm, X)
  expect_false(all(attr(b2, "bounded")))
  # Without the data there is nothing to judge against: a collapse, as before.
  expect_false(any(attr(.gmm_boundary(mm), "bounded")))
  # The message names the reduced model and says the BIC compares.
  msg <- .gmm_psi_zero_message(as.character(b))
  expect_match(msg, "random_effects = \"none\"", fixed = TRUE)
  expect_match(msg, "BIC compares as usual", fixed = TRUE)
  # ~300 characters for one class; a second adds only "(and 1 more in ...)".
  expect_lt(nchar(.gmm_psi_zero_message(as.character(b)[1L])), 300L)
  expect_lt(nchar(msg), 350L)
  # The fit is not marked collapsed by the sweeps.
  expect_false(.fit_collapsed(list(growth = list(boundary = character(0),
                                                 psi_zero = as.character(b)))))
})

test_that("a long finding in a warning is cut at a word, never inside one", {
  long <- paste(rep("abcdefghij", 20), collapse = " ")
  out <- .warn_list(long, 1L, "x")
  expect_lte(nchar(out), 140L)
  expect_true(endsWith(out, "abcdefghij..."))
  expect_identical(.warn_list("short finding", 1L, "x"), "short finding")
})

test_that("the growth-factor covariance warning names the random set that is left", {
  # The remedy drops every factor whose variance went negative, in any class,
  # and names what remains; never the model being fitted.
  msg <- function(mm) .gmm_inadmissible_message(.gmm_inadmissible(mm), mm)
  L1 <- .lcga_design(0:4, 1)
  L2 <- .lcga_design(0:4, 2)
  mm <- structured_normal_model(3, L1, psi = "equal", random_effects = "intercept")
  mm$parameters$psi <- list(matrix(-0.09, 1, 1))
  m <- msg(mm)
  expect_match(m, "random_effects = \"none\"", fixed = TRUE)
  expect_no_match(m, "random_effects = \"intercept\"", fixed = TRUE)
  expect_match(m, "this value cannot", fixed = TRUE)
  mm <- structured_normal_model(3, L1, psi = "equal")
  mm$parameters$psi <- list(matrix(c(-0.05, 0.01, 0.01, -0.02), 2))
  m <- msg(mm)
  expect_match(m, "random_effects = \"none\"", fixed = TRUE)
  expect_match(m, "these values cannot", fixed = TRUE)
  mm <- structured_normal_model(3, L2, psi = "equal", random_effects = "all")
  mm$parameters$psi <- list(diag(c(0.5, 0.2, -0.01)))
  expect_match(msg(mm), "random_effects = c(\"intercept\", \"linear\")",
               fixed = TRUE)
  # A correlation beyond +/-1 is not "no correlation".
  mm <- structured_normal_model(3, L2, psi = "free", random_effects = "all")
  P <- diag(c(0.5, 0.2, 0.05)); P[1, 2] <- P[2, 1] <- -1.487 * sqrt(0.1)
  mm$parameters$psi <- list(P, diag(3), diag(3))
  m <- msg(mm)
  expect_match(m, "vary together", fixed = TRUE)
  expect_no_match(m, "no variance or correlation", fixed = TRUE)
  expect_no_match(m, "random_effects =", fixed = TRUE)
  expect_lte(nchar(m), 330)
})
