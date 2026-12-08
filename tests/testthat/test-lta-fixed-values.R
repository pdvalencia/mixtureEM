# Fixed values in fit_lta(constraints =): a status whose probability of a 1 is
# set by the user (a random responder at 0.5; a stayer that answers without
# error at 1 or 0). The values hold at every occasion, cost no parameter, carry
# no standard error, and fixing a cell at its own estimate leaves the fit where
# it was.

.fixed_sim <- function(n = 600, seed = 5) {
  set.seed(seed)
  K <- 3; Tn <- 3
  P <- cbind(c(.85, .15, .5), c(.80, .20, .5), c(.90, .25, .5))
  tau <- matrix(.1, K, K); diag(tau) <- .8
  z <- matrix(0L, n, Tn)
  z[, 1] <- sample.int(K, n, TRUE, c(.45, .35, .2))
  for (t in 2:Tn) for (k in 1:K) {
    i <- which(z[, t - 1] == k)
    z[i, t] <- sample.int(K, length(i), TRUE, tau[k, ])
  }
  X <- do.call(cbind, lapply(1:Tn, function(t)
    sapply(1:3, function(j) rbinom(n, 1, P[z[, t], j]))))
  colnames(X) <- sprintf("y%d_%d", rep(1:3, Tn), rep(1:Tn, each = 3))
  as.data.frame(X)
}

.fit_fx <- function(X, measurement = "binary", ...)
  suppressMessages(suppressWarnings(fit_lta(X, n_statuses = 3, times = 3,
    measurement = measurement, n_init = 4, random_state = 2, n_cores = 1, ...)))

test_that("a random-responder status stays at 0.5 and costs no parameter", {
  X  <- .fixed_sim()
  cn <- data.frame(item = 1:3, class = 3, value = 0.5)
  f  <- .fit_fx(X, constraints = cn)
  free <- .fit_fx(X)
  for (m in f$mm$models) expect_identical(unname(m$parameters$pis[3, ]), rep(0.5, 3))
  expect_equal(f$n_params, free$n_params - 3)
  me <- measurement_estimates(f)
  expect_true(all(is.na(me$se[me$status == 3])))
  expect_true(all(is.finite(me$se[me$status != 3])))
  # The statuses keep the numbers the table gives them.
  expect_identical(unname(f$mm$models[[1]]$parameters$pis[3, 1]), 0.5)
})

test_that("fixing a cell at its own estimate leaves the fit where it was", {
  X <- .fixed_sim()
  off <- list(smoothing = 0, bayes_constants = list(categorical = 0, variances = 0))
  free <- do.call(.fit_fx, c(list(X, order_by_size = FALSE), off))
  p11 <- free$mm$models[[1]]$parameters$pis[1, 1]
  cn <- data.frame(item = 1, class = 1, value = p11)
  f <- suppressMessages(suppressWarnings(do.call(fit_lta, c(list(X,
    n_statuses = 3, times = 3, measurement = "binary", constraints = cn,
    refine_from = free, n_cores = 1), off))))
  expect_lt(abs(f$metrics$ll - free$metrics$ll), 1e-6)
  expect_equal(f$n_params, free$n_params - 1)
})

test_that("stayers measured without error are a chain with fixed 0/1 cells", {
  set.seed(9)
  n <- 800
  s <- sample.int(4, n, TRUE, c(.15, .15, .4, .3))
  z <- matrix(s, n, 3)
  for (t in 2:3) {
    m <- z[, t - 1] >= 3
    z[m, t] <- ifelse(runif(sum(m)) < .2, 7L - z[m, t - 1], z[m, t - 1])
  }
  p <- c(1, 0, .85, .2)
  X <- as.data.frame(matrix(rbinom(3 * n, 1, p[z]), n, 3))
  forb <- matrix(TRUE, 4, 4); diag(forb) <- FALSE; forb[3:4, 3:4] <- FALSE
  f <- suppressMessages(suppressWarnings(fit_lta(X, n_statuses = 4, times = 3,
    measurement = "binary", forbidden_transitions = forb,
    transition_invariance = "full",
    constraints = data.frame(item = 1, class = 1:2, value = c(1, 0)),
    n_init = 4, random_state = 1, n_cores = 1)))
  expect_identical(unname(f$mm$models[[2]]$parameters$pis[1:2, 1]), c(1, 0))
  # 3 initial, 2 transitions (rows 3-4, one free cell each), 2 probabilities.
  expect_equal(f$n_params, 7)
  expect_true(is.finite(f$metrics$ll))
  # A value set by the table is not an estimate sitting at the boundary.
  me <- measurement_estimates(f)
  expect_false(any(me$boundary[me$status <= 2]))
  expect_output(print(f), "2 status-item cells set by `constraints` (statuses 1, 2)",
                fixed = TRUE)
})

test_that("fixed values that the model cannot hold are refused", {
  X <- .fixed_sim(n = 200)
  expect_error(.fit_fx(X, constraints = data.frame(block = 2, item = 1, class = 3,
                                                   value = 0.5)),
               "held equal across occasions")
  expect_error(.fit_fx(X, constraints = data.frame(item = 1, class = 3,
                                                   value = 0.5, label = "a")),
               "not both")
  expect_error(.fit_fx(X, constraints = data.frame(item = 1, class = 3, value = 2)),
               "between 0 and 1")
  expect_error(.fit_fx(X, n_classes = 2,
                       constraints = data.frame(item = 1, class = 3, value = 0.5)),
               "not available yet together with `n_classes > 1`")
  Xc <- X; Xc[] <- lapply(Xc, function(v) v + 1L + (runif(length(v)) < .2))
  expect_error(.fit_fx(Xc, measurement = "categorical",
                       constraints = data.frame(item = 1, class = 3, value = 0.5)),
               "cover binary items so far")
  # Free at each occasion, a cell can be fixed at one occasion only.
  f <- .fit_fx(X, measurement_invariance = "none",
               constraints = data.frame(block = 2, item = 1, class = 3, value = 0.5))
  expect_identical(unname(f$mm$models[[2]]$parameters$pis[3, 1]), 0.5)
  expect_false(isTRUE(all.equal(f$mm$models[[1]]$parameters$pis[3, 1], 0.5)))
})
