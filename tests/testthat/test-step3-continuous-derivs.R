# The lone normal outcome's step-3 scores and curvature in closed form
# (.step3_cont_derivs(), read by .step3_cat_info()) against central
# differences of the step-3 log-likelihood itself, with missing outcomes,
# weights and either variance setting.

test_that("a lone normal outcome's exact step-3 derivatives match differences", {
  set.seed(31)
  n <- 300; K <- 3
  A1 <- matrix(runif(n * K), n); A1 <- A1 / rowSums(A1)
  Cn <- matrix(c(.85, .10, .05, .10, .80, .10, .05, .15, .80), K, byrow = TRUE)
  y  <- rnorm(n, sample(c(0, 1.5, 3), n, TRUE), 1)
  y[sample(n, 25)] <- NA
  Y  <- matrix(y, ncol = 1)
  w  <- runif(n, .5, 1.5)
  for (vv in c("class_specific", "equal")) {
    sm <- structure(list(n_components = K, variances = vv, parameters = list(
      means = matrix(c(.2, 1.4, 2.8), K),
      covariances = matrix(if (vv == "equal") rep(1.2, K) else c(.8, 1.1, 1.5), K))),
      class = "distal_continuous")
    ia  <- seq_len(K - 1L)
    par <- c(log(c(.3, .3) / .4), .qn_pack_sm(sm)$par)
    case_ll <- function(th) {
      a  <- c(th[ia], 0); p <- exp(a) / sum(exp(a))
      ls <- log_likelihood(.qn_unpack_sm(sm, th[-ia]), Y)
      Z  <- (exp(ls) * rep(p, each = n)) %*% Cn
      rowSums(A1 * log(Z))
    }
    exact <- function(th) {
      s  <- .qn_unpack_sm(sm, th[-ia])
      d  <- .step3_cont_derivs(s, Y, th[ia])
      .step3_cat_info(s, Y, A1, Cn, w, th[ia], d, .step3_cat_shares(d, A1, Cn))
    }
    ex <- exact(par)
    h  <- 1e-5
    S_fd <- vapply(seq_along(par), function(j) {
      a <- par; a[j] <- a[j] + h; b <- par; b[j] <- b[j] - h
      (case_ll(a) - case_ll(b)) / (2 * h)
    }, numeric(n))
    expect_lt(max(abs(ex$S - S_fd)), 1e-6)
    H_fd <- vapply(seq_along(par), function(j) {
      a <- par; a[j] <- a[j] + h; b <- par; b[j] <- b[j] - h
      (colSums(w * exact(a)$S) - colSums(w * exact(b)$S)) / (2 * h)
    }, numeric(length(par)))
    expect_lt(max(abs(ex$H - H_fd)) / max(abs(ex$H)), 1e-6)
  }
})

test_that("with outcome covariates, pooled and moderated, they match too", {
  set.seed(32)
  n <- 300; K <- 2
  A1 <- matrix(runif(n * K), n); A1 <- A1 / rowSums(A1)
  Cn <- matrix(c(.9, .1, .2, .8), K, byrow = TRUE)
  z1 <- rnorm(n); z2 <- rbinom(n, 1, .4)
  y  <- rnorm(n, sample(c(0, 2), n, TRUE) + .5 * z1 + .3 * z2, 1)
  y[sample(n, 20)] <- NA
  Y  <- cbind(y, z1, z2)
  w  <- runif(n, .5, 1.5)
  for (vv in c("class_specific", "equal")) {
    # intercepts (2), pooled slope on z1, class slopes on z2 (2)
    sm <- structure(list(n_components = K, variances = vv, moderated = 2L,
      parameters = list(beta_pooled = matrix(c(.1, 1.9, .45, .2, .4), 1),
        covariances = matrix(if (vv == "equal") rep(1.1, K) else c(.9, 1.3), K))),
      class = "distal_continuous_pooled")
    ia  <- seq_len(K - 1L)
    par <- c(log(.45 / .55), .qn_pack_sm(sm)$par)
    case_ll <- function(th) {
      a  <- c(th[ia], 0); p <- exp(a) / sum(exp(a))
      ls <- log_likelihood(.qn_unpack_sm(sm, th[-ia]), Y)
      rowSums(A1 * log((exp(ls) * rep(p, each = n)) %*% Cn))
    }
    exact <- function(th) {
      s <- .qn_unpack_sm(sm, th[-ia])
      d <- .step3_cont_derivs(s, Y, th[ia])
      .step3_cat_info(s, Y, A1, Cn, w, th[ia], d, .step3_cat_shares(d, A1, Cn))
    }
    ex <- exact(par)
    h  <- 1e-5
    S_fd <- vapply(seq_along(par), function(j) {
      a <- par; a[j] <- a[j] + h; b <- par; b[j] <- b[j] - h
      (case_ll(a) - case_ll(b)) / (2 * h)
    }, numeric(n))
    expect_lt(max(abs(ex$S - S_fd)), 1e-6)
    H_fd <- vapply(seq_along(par), function(j) {
      a <- par; a[j] <- a[j] + h; b <- par; b[j] <- b[j] - h
      (colSums(w * exact(a)$S) - colSums(w * exact(b)$S)) / (2 * h)
    }, numeric(length(par)))
    expect_lt(max(abs(ex$H - H_fd)) / max(abs(ex$H)), 1e-6)
  }
})

test_that("the collapsed-variance warning names an intercept when the outcome has covariates", {
  set.seed(33)
  y  <- c(rep(0, 60), rnorm(140, 2))
  sm <- structure(list(n_components = 2L, variances = "class_specific",
    parameters = list(beta_pooled = matrix(c(0, 2.1, .3), 1),
                      covariances = matrix(c(1e-8, 1.2), 2))),
    class = "distal_continuous_pooled")
  expect_warning(.warn_step3_collapsed(sm, cbind(y, rnorm(200)), rep(1, 200)),
                 "class 1 has collapsed.*its intercept \\(0\\)")
  sm2 <- structure(list(n_components = 2L, variances = "class_specific",
    parameters = list(means = matrix(c(0, 2.1), 2),
                      covariances = matrix(c(1e-8, 1.2), 2))),
    class = "distal_continuous")
  expect_warning(.warn_step3_collapsed(sm2, cbind(y), rep(1, 200)),
                 "its mean \\(0\\)")
})
