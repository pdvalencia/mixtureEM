# The observed information of a latent transition model by Louis's identity
# (R/lta_louis.R) equals the differenced score's on every model it covers.

louis_data <- function(seed, n = 300, Tn = 2, J = 5) {
  set.seed(seed)
  P <- rbind(c(.9, .8, .8, .2, .2), c(.2, .3, .8, .8, .7), c(.1, .1, .2, .2, .1))[, seq_len(J)]
  x <- rnorm(n)
  z <- matrix(0L, n, Tn)
  z[, 1] <- vapply(x, function(v) sample(3, 1, prob = exp(c(0.8 * v, 0, -0.5))), 1L)
  for (t in 2:Tn) z[, t] <- ifelse(runif(n) < plogis(1 + 0.5 * x), z[, t - 1], sample(3, n, TRUE))
  U <- do.call(cbind, lapply(seq_len(Tn), function(t) matrix(rbinom(n * J, 1, P[z[, t], ]), n, J)))
  colnames(U) <- paste0("u", rep(seq_len(Tn), each = J), "_", seq_len(J))
  list(U = U, X = data.frame(x = x))
}

fd_hessian <- function(state, X) {
  layout <- .lta_par_layout(state); par <- .lta_par_pack(state, layout)
  w <- state$weights_vec
  g <- function(p) .lta_score_matrix(.lta_par_unpack(p, state, layout, average = FALSE),
                                     X, weights = w)$S[1L, ]
  H <- vapply(seq_along(par), function(j) {
    h <- 1e-5 * max(1, abs(par[j])); e <- numeric(length(par)); e[j] <- h
    (g(par + e) - g(par - e)) / (2 * h)
  }, numeric(length(par)))
  (H + t(H)) / 2
}

expect_louis <- function(fit, U) {
  HL <- .lta_louis_hessian(fit, U)
  expect_false(is.null(HL))
  HF <- fd_hessian(fit, U)
  expect_lt(max(abs(HL - HF)) / max(abs(HF)), 1e-7)
}

test_that("Louis's information equals the differenced score's, with and without covariates", {
  d <- louis_data(1)
  f0 <- fit_lta(d$U, n_statuses = 3, times = 2, measurement = "binary", n_init = 3,
                random_state = 1, n_cores = 1, standard_errors = FALSE)
  expect_louis(f0, d$U)
  for (eff in c("common", "by_origin")) {
    f <- fit_lta(d$U, n_statuses = 3, times = 2, measurement = "binary", n_init = 3,
                 random_state = 1, n_cores = 1, predictors_initial = d$X,
                 predictors_transition = d$X, transition_effects = eff,
                 standard_errors = FALSE)
    expect_louis(f, d$U)
  }
})

test_that("Louis's information covers three occasions, missing items and weights", {
  d <- louis_data(2, n = 250, Tn = 3, J = 4)
  set.seed(3); d$U[sample(length(d$U), 60)] <- NA
  w <- runif(nrow(d$U), 0.5, 1.5)
  f <- fit_lta(d$U, n_statuses = 3, times = 3, measurement = "binary", n_init = 3,
               random_state = 1, n_cores = 1, predictors_initial = d$X,
               predictors_transition = d$X, weights = w, standard_errors = FALSE)
  expect_louis(f, d$U)
})

test_that("models outside Louis's cover keep the differenced score", {
  set.seed(4)
  Y <- matrix(rnorm(200 * 6), 200, 6); colnames(Y) <- paste0("y", rep(1:2, each = 3), "_", 1:3)
  f <- fit_lta(Y, n_statuses = 2, times = 2, measurement = "continuous", n_init = 2,
               random_state = 1, n_cores = 1, standard_errors = FALSE)
  expect_null(.lta_louis_hessian(f, Y))
})
