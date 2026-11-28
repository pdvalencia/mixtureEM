# Partial invariance by class in fit_rmlca(): `invariant_classes` holds the
# named classes' item parameters equal across occasions and leaves the other
# classes free. The extremes reduce to the existing models exactly; the packed
# vector, its scores and the likelihood agree with each other; sorting keeps
# the tie on the classes it names; and the printout says which are tied.

.class_sim <- function(meas = "binary", n = 300, seed = 7) {
  set.seed(seed)
  K <- 3; J <- 4; Tn <- 3
  z <- sample.int(K, n, TRUE, c(.45, .3, .25))
  P <- rbind(rep(.85, J), rep(.2, J), rep(.7, J))
  Pt <- lapply(0:2, function(t) {
    Q <- P
    Q[2, ] <- plogis(qlogis(P[2, ]) + t)        # class 1 the same at every wave
    Q[3, ] <- plogis(qlogis(P[3, ]) - t)
    Q
  })
  draw <- function(Q) switch(meas,
    binary = t(vapply(z, function(k) rbinom(J, 1, Q[k, ]), numeric(J))),
    continuous = t(vapply(z, function(k) rnorm(J, 2 * Q[k, ], 1), numeric(J))))
  X <- do.call(cbind, lapply(Pt, draw))
  colnames(X) <- sprintf("y%d_%d", rep(1:J, Tn), rep(1:Tn, each = J))
  X
}

.fit_r <- function(X, meas = "binary", ...)
  suppressMessages(suppressWarnings(fit_rmlca(X, n_classes = 3, times = 3,
    measurement = meas, n_init = 3, random_state = 2, n_cores = 1, ...)))

test_that("every class tied is the invariant model; none tied is the free one", {
  X <- .class_sim()
  full <- .fit_r(X, measurement_invariance = "full")
  all3 <- .fit_r(X, measurement_invariance = "partial", invariant_classes = 1:3)
  expect_identical(all3$metrics$ll, full$metrics$ll)
  expect_identical(all3$mm$models[[3]]$parameters$pis,
                   full$mm$models[[3]]$parameters$pis)
  expect_identical(all3$metrics$n_params, full$metrics$n_params)

  none <- .fit_r(X)
  zero <- .fit_r(X, measurement_invariance = "partial",
                 invariant_classes = integer(0))
  expect_identical(zero$metrics$ll, none$metrics$ll)

  # Every class on some items is the item-level partial model.
  items <- .fit_r(X, measurement_invariance = "partial", invariant_items = 1:2)
  cls   <- .fit_r(X, measurement_invariance = "partial", invariant_items = 1:2,
                  invariant_classes = 1:3)
  expect_identical(cls$metrics$ll, items$metrics$ll)
})

test_that("one class tied: counts, nesting, the tie survives sorting", {
  X <- .class_sim()
  part <- .fit_r(X, measurement_invariance = "partial", invariant_classes = 1)
  full <- .fit_r(X, measurement_invariance = "full")
  none <- .fit_r(X)
  # 2 sizes + class 1 once (4) + classes 2-3 at each of 3 occasions (24).
  expect_equal(part$metrics$n_params, 30)
  expect_true(full$metrics$ll <= part$metrics$ll + 1e-6)
  expect_true(part$metrics$ll <= none$metrics$ll + 1e-6)
  lr <- suppressMessages(lr_test(part, none))
  expect_equal(lr$df, none$metrics$n_params - part$metrics$n_params)

  p <- lapply(part$mm$models, function(m) m$parameters$pis)
  expect_equal(unname(p[[1]][1, ]), unname(p[[3]][1, ]))
  expect_gt(max(abs(p[[1]][-1, ] - p[[3]][-1, ])), 0.1)
  expect_output(print(part), "class 1 items equal across occasions")
})

test_that("the folded scores are the likelihood's gradient, and SEs exist", {
  for (meas in c("binary", "continuous")) {
    X <- .class_sim(meas, n = 150)
    f <- .fit_r(X, meas, measurement_invariance = "partial",
                invariant_classes = 1,
                invariant_params = if (meas == "continuous") "means")
    st <- f; st$frozen <- NULL; st$sm <- NULL
    pr <- mixtureEM:::.qn_mixture_problem(st, f$data, NULL)
    set.seed(1)
    par <- pr$par + rnorm(length(pr$par), 0, 0.05)
    an  <- colSums(mixtureEM:::.qn_mixture_scores(pr$unpack(par), pr$lay,
                                                 f$data, pr$Yp)$S)
    fd  <- vapply(seq_along(par), function(i) {
      a <- par; a[i] <- a[i] + 1e-5; b <- par; b[i] <- b[i] - 1e-5
      (sum(pr$case_ll(a)) - sum(pr$case_ll(b))) / 2e-5 }, 0)
    expect_lt(max(abs(an - fd)), 1e-4)
    me <- suppressMessages(measurement_estimates(f, se = "hessian"))
    expect_false(anyNA(me$se))
  }
})

test_that("a table ties one class at some occasions only", {
  X <- .class_sim()
  cn <- data.frame(block = 1:2, item = rep(1:4, each = 2), class = 1,
                   label = rep(paste0("a", 1:4), each = 2))
  f <- .fit_r(X, measurement_invariance = "partial", constraints = cn)
  p <- lapply(f$mm$models, function(m) m$parameters$pis)
  expect_equal(unname(p[[1]][1, ]), unname(p[[2]][1, ]))
  expect_gt(max(abs(p[[1]][1, ] - p[[3]][1, ])), 0)
  expect_equal(f$metrics$n_params, 2 + 4 * 2 + 4 * 3 * 2)
  expect_output(print(f), "occasions in `constraints`")
})

test_that("refusals name the problem", {
  X <- .class_sim()
  expect_error(.fit_r(X, invariant_classes = 1), "partial")
  expect_error(.fit_r(X, measurement_invariance = "partial", invariant_classes = 4),
               "class numbers between 1 and 3")
  expect_error(.fit_r(X, measurement_invariance = "partial", invariant_params = "means"),
               "invariant_classes")
  Xc <- .class_sim("continuous")
  expect_error(.fit_r(Xc, "continuous", measurement_invariance = "partial",
                      invariant_classes = 1, variances_equal = TRUE),
               "variances_equal")
  part <- .fit_r(X, measurement_invariance = "partial", invariant_classes = 1)
  expect_error(blrt(from_fit = part, k_small = 2, k_large = 3), "held equal")
})

test_that("continuous occasions take variances_equal", {
  set.seed(11); n <- 400; cl <- sample(1:2, n, TRUE, c(.6, .4))
  X <- sapply(1:6, function(j) rnorm(n, c(0, 1.5)[cl], 1))
  colnames(X) <- paste0("y", 1:6)
  rm <- fit_rmlca(X, n_classes = 2, times = 2, measurement = "continuous",
                  variances_equal = TRUE, n_init = 5, random_state = 1,
                  n_cores = 1)
  lp <- fit_mixture(X, n_classes = 2, measurement = "continuous",
                    variances_equal = TRUE, n_init = 5, random_state = 1,
                    n_cores = 1)
  # Nothing held across occasions: the profile model on all six items.
  expect_equal(rm$metrics$ll, lp$metrics$ll, tolerance = 1e-8)
  expect_equal(rm$metrics$n_params, lp$metrics$n_params)
  full <- fit_rmlca(X, n_classes = 2, times = 2, measurement = "continuous",
                    measurement_invariance = "full", variances_equal = TRUE,
                    n_init = 5, random_state = 1, n_cores = 1)
  # Three means per class, three variances, one class share.
  expect_equal(full$metrics$n_params, 10)
})
