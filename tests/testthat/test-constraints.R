# fit_mixture(constraints = ): fixed values and equalities on item parameters
# (R/constraints.R). Binary items.

.cn_zero <- list(latent = 0, categorical = 0)

# Goodman's all-nothing data: a class answering 0 to everything, one answering
# 1 to everything, and two classes in between.
.cn_allnothing <- function(n = 400, seed = 5) {
  set.seed(seed)
  P  <- rbind(rep(0, 6), rep(1, 6), c(.8, .8, .7, .3, .2, .2),
              c(.2, .3, .3, .7, .8, .8))
  cl <- sample(4, n, TRUE, c(.1, .1, .45, .35))
  X  <- matrix(rbinom(n * 6, 1, P[cl, ]), n)
  colnames(X) <- paste0("u", 1:6)
  X
}
.cn_table <- function(items = paste0("u", 1:6))
  rbind(data.frame(parameter = "probability", item = items, class = 1, value = 0),
        data.frame(parameter = "probability", item = items, class = 2, value = 1))
.cn_fit <- function(X, cons, K = 4, measurement = "binary", ...)
  suppressMessages(fit_mixture(X, n_classes = K, measurement = measurement,
                               constraints = cons, n_init = 5, random_state = 1,
                               n_cores = 1, ...))

test_that("fixed cells stay exactly where the table puts them", {
  fit <- .cn_fit(.cn_allnothing(), .cn_table())
  P <- fit$mm$parameters$pis
  expect_identical(unname(P[1, ]), rep(0, 6))
  expect_identical(unname(P[2, ]), rep(1, 6))
  expect_true(all(P[3:4, ] > 0 & P[3:4, ] < 1))
  # Twelve fixed cells are no parameters: 12 free probabilities + 3 class logits.
  expect_equal(fit$metrics$n_params, 15)
  me <- suppressMessages(measurement_estimates(fit, "hessian"))
  fx <- me$constrained %in% "fixed"
  expect_equal(sum(fx), 12)
  expect_true(all(is.na(me$se[fx])))
  expect_false(any(me$boundary[fx]))
  expect_true(all(is.finite(me$se[!fx & me$parameter == "probability"])))
})

test_that("a constrained fit keeps the class numbers the table gives them", {
  # Class 1 is the all-ones class here, whatever the sizes.
  tab <- .cn_table(); tab$class <- 3 - tab$class
  fit <- .cn_fit(.cn_allnothing(), tab)
  expect_identical(unname(fit$mm$parameters$pis[1, ]), rep(1, 6))
  expect_identical(unname(fit$mm$parameters$pis[2, ]), rep(0, 6))
})

test_that("a tie is one parameter with one estimate and one standard error", {
  X <- .cn_allnothing()
  tie <- data.frame(parameter = "probability", item = c("u1", "u1", "u2", "u2"),
                    class = c(3, 4, 3, 4), label = c("a", "a", "b", "b"))
  fit <- .cn_fit(X, rbind(transform(.cn_table(), label = NA), transform(tie, value = NA)))
  P <- fit$mm$parameters$pis
  expect_identical(P[3, "u1"], P[4, "u1"])
  expect_identical(P[3, "u2"], P[4, "u2"])
  expect_equal(fit$metrics$n_params, 13)
  me <- suppressMessages(measurement_estimates(fit, "hessian"))
  a  <- me[me$constrained %in% "a", ]
  expect_equal(nrow(a), 2)
  expect_equal(a$se[1], a$se[2])
})

test_that("the pooled update is the ratio of the tie's summed counts", {
  # Hard memberships, priors off: a tie's estimate is its classes' pooled
  # proportion, and a tie across items (parallel items) pools those items.
  X <- .cn_allnothing(n = 60)
  K <- 4
  cl <- rep_len(1:K, nrow(X))
  R <- outer(cl, seq_len(K), "==") * 1
  tab <- data.frame(parameter = "probability",
                    item = c("u1", "u1", "u3", "u4"), class = c(3, 4, 2, 2),
                    value = NA, label = c("a", "a", "p", "p"))
  mm <- .constraints_attach(build_emission("binary", n_components = K), tab,
                            X, K)
  mm <- m_step(mm, X, R, alpha = 0)
  P  <- mm$parameters$pis
  expect_equal(unname(P[3, "u1"]), mean(X[cl %in% 3:4, "u1"]))
  expect_equal(unname(P[2, "u3"]), mean(X[cl == 2, c("u3", "u4")]))
  expect_equal(unname(P[3, "u2"]), mean(X[cl == 3, "u2"]))
})

test_that("missing responses pool over the cases that answered", {
  X <- .cn_allnothing(n = 60)
  X[c(1, 5, 9, 13), "u1"] <- NA
  K <- 4
  cl <- rep_len(1:K, nrow(X))
  R <- outer(cl, seq_len(K), "==") * 1
  tab <- data.frame(parameter = "probability", item = "u1", class = 3:4,
                    label = "a")
  mm <- .constraints_attach(build_emission("binary_nan", n_components = K), tab,
                            X, K)
  mm <- m_step(mm, X, R, alpha = 0)
  expect_equal(unname(mm$parameters$pis[3, "u1"]),
               mean(X[cl %in% 3:4, "u1"], na.rm = TRUE))
})

test_that("packing gives a fixed cell no coordinate and a tie one", {
  X <- .cn_allnothing()
  tie <- data.frame(parameter = "probability", item = c("u1", "u1"), class = 3:4,
                    label = "a", value = NA)
  fit <- .cn_fit(X, rbind(transform(.cn_table(), label = NA), tie))
  par <- .step1_pack_sub(fit$mm)
  expect_length(par, 11)
  back <- .step1_unpack_sub(fit$mm, par)
  expect_equal(back$parameters$pis, fit$mm$parameters$pis, tolerance = 1e-10)
  moved <- .step1_unpack_sub(fit$mm, par + 0.1)
  expect_identical(unname(moved$parameters$pis[1:2, ]),
                   unname(fit$mm$parameters$pis[1:2, ]))
  expect_identical(moved$parameters$pis[3, "u1"], moved$parameters$pis[4, "u1"])
})

test_that("the constrained scores and prior gradient match central differences", {
  X <- .cn_allnothing()
  X[sample(length(X), 40)] <- NA
  tie <- data.frame(parameter = "probability", item = c("u3", "u3", "u4"),
                    class = c(3, 4, 4), label = "a", value = NA)
  fit <- .cn_fit(X, rbind(transform(.cn_table(), label = NA), tie))
  pr <- .qn_mixture_problem(fit, fit$data, NULL)
  free <- setdiff(seq_along(pr$par), pr$fixed)
  set.seed(3)
  par <- pr$par + rnorm(length(pr$par), sd = 0.05)
  an <- .qn_mixture_scores(pr$unpack(par), pr$lay, fit$data, pr$Yp)
  fd <- .qn_fd_scores(pr$case_ll, par, free)
  expect_lt(max(abs(an$S[, free, drop = FALSE] - fd)), 1e-5)
  pg <- .qn_mixture_prior_grad(fit, pr$lay, fit$data, NULL, pr$wt)
  a  <- pg(pr$unpack(par))
  nd <- .qn_fd_grad2(pr$prior, par)
  expect_lt(max(abs(a$g[free] - nd$g[free])), 1e-5)
})

test_that("with the priors off, a constrained fit is the constrained maximum", {
  # Any free direction away from the fit lowers the likelihood.
  fit <- .cn_fit(.cn_allnothing(), .cn_table(), bayes_constants = .cn_zero)
  pr  <- .qn_mixture_problem(fit, fit$data, NULL)
  ll  <- function(p) sum(pr$case_ll(p))
  g   <- vapply(seq_along(pr$par), function(i) {
    h <- 1e-5; e <- replace(numeric(length(pr$par)), i, h)
    (ll(pr$par + e) - ll(pr$par - e)) / (2 * h)
  }, 1)
  expect_lt(max(abs(g)), 1e-3)
})

test_that("an unconstrained fit is unchanged by the new argument", {
  X <- .cn_allnothing()
  a <- .cn_fit(X, NULL)
  b <- suppressMessages(fit_mixture(X, n_classes = 4, measurement = "binary",
                                    n_init = 5, random_state = 1, n_cores = 1))
  expect_identical(a$mm$parameters$pis, b$mm$parameters$pis)
  expect_null(measurement_estimates(a, "hessian")$constrained)
})

test_that("the table is checked before anything is fitted", {
  X <- .cn_allnothing()
  bad <- function(tab, msg, ...) expect_error(.cn_fit(X, tab, ...), msg)
  bad(list(a = 1), "must be a data frame")
  bad(data.frame(parameter = "probability", item = "u9", class = 1, value = 0),
      "not among the indicators")
  bad(data.frame(parameter = "mean", item = "u1", class = 1, value = 0),
      "only \"probability\"")
  bad(data.frame(parameter = "probability", item = "u1", class = 5, value = 0),
      "class number from 1 to 4")
  bad(data.frame(parameter = "probability", item = "u1", class = 1, value = 1.5),
      "between 0 and 1")
  bad(data.frame(parameter = "probability", item = "u1", class = 1, value = 0,
                 label = "a"), "not both")
  bad(data.frame(parameter = "probability", item = "u1", class = 1),
      "needs a `value`")
  bad(data.frame(parameter = "probability", item = c("u1", "u1"), class = 1,
                 value = c(0, 1)), "more than once")
  bad(cbind(.cn_table(), group = 1), "fitted with `group =`")
  expect_error(suppressMessages(fit_mixture(
    matrix(rnorm(200), 100), n_classes = 2, measurement = "gaussian_unit",
    constraints = data.frame(parameter = "mean", item = "V1", class = 1,
                             value = 1), n_cores = 1)), "none of them")
})

test_that("blrt() refuses a constrained fit", {
  X <- .cn_allnothing()
  fit <- .cn_fit(X, .cn_table())
  expect_error(blrt(X, k_small = 3, k_large = 4, measurement = "binary",
                    fits = list(.cn_fit(X, NULL, K = 3), fit), verbose = FALSE),
               "constraint table")
})

# Continuous items: three classes, class 1's means of y1-y2 fixed at 0, y3's
# mean equal across the classes, class 1's variance of y1 fixed at 1.
.cn_lpa <- function(n = 450, na = FALSE, seed = 9) {
  set.seed(seed)
  M  <- rbind(c(0, 0, 1), c(3, 2.5, 1), c(-2, 3, 1))
  V  <- rbind(c(1, .7, 1), c(.6, 1, 1.5), c(1.4, .8, .8))
  cl <- sample(3, n, TRUE, c(.4, .35, .25))
  X  <- M[cl, ] + matrix(rnorm(n * 3), n) * sqrt(V[cl, ])
  if (na) X[sample(length(X), 40)] <- NA
  colnames(X) <- paste0("y", 1:3)
  X
}
.cn_lpa_table <- function()
  data.frame(parameter = c("mean", "mean", "mean", "mean", "mean", "variance"),
             item = c("y1", "y2", "y3", "y3", "y3", "y1"),
             class = c(1, 1, 1, 2, 3, 1), value = c(0, 0, NA, NA, NA, 1),
             label = c(NA, NA, "m3", "m3", "m3", NA))
.cn_lpa_fit <- function(X, cons, ...)
  .cn_fit(X, cons, K = 3, measurement = "continuous", variances_equal = FALSE, ...)

test_that("continuous items: fixed and tied means and variances hold", {
  fit <- suppressWarnings(fit_mixture(.cn_lpa(), n_classes = 3,
    measurement = "continuous", variances_equal = FALSE,
    constraints = .cn_lpa_table(), n_init = 5, random_state = 1, n_cores = 1))
  p <- fit$mm$parameters
  expect_identical(unname(p$means[1, 1:2]), c(0, 0))
  expect_identical(unname(p$covariances[1, 1]), 1)
  expect_equal(p$means[2, "y3"], p$means[1, "y3"])
  expect_equal(p$means[3, "y3"], p$means[1, "y3"])
  # 9 means - 2 fixed - 2 tied away, 9 variances - 1 fixed, 2 class logits.
  expect_equal(fit$metrics$n_params, 5 + 8 + 2)
  me <- suppressMessages(measurement_estimates(fit, "hessian"))
  expect_equal(sum(me$constrained %in% "fixed"), 3)
  expect_true(all(is.na(me$se[me$constrained %in% "fixed"])))
  m3 <- me$se[me$constrained %in% "m3"]
  expect_length(m3, 3)
  expect_equal(m3[2], m3[1]); expect_equal(m3[3], m3[1])
})

test_that("a tied mean is the precision-weighted pooled mean", {
  # Hard memberships, priors off, variances fixed at known values: the tied
  # mean is sum(S1 / v) / sum(n / v), and a free one is the class mean.
  X <- .cn_lpa(n = 90)
  cl <- rep_len(1:3, nrow(X))
  R <- outer(cl, 1:3, "==") * 1
  tab <- data.frame(parameter = "mean", item = "y3", class = 1:3, label = "m")
  mm <- build_emission("gaussian_diag", n_components = 3, variances_equal = FALSE)
  mm <- .constraints_attach(mm, tab, X, 3)
  mm$bayes_constants <- list(variances = 0)
  v <- c(1, 2, 4)
  mm$parameters$covariances <- matrix(v, 3, 3)
  mm <- m_step(mm, X, R)
  num <- sum(tapply(X[, "y3"], cl, sum) / v)
  den <- sum(tabulate(cl) / v)
  expect_equal(unname(mm$parameters$means[, "y3"]), rep(num / den, 3))
  expect_equal(unname(mm$parameters$means[2, "y1"]), mean(X[cl == 2, "y1"]))
})

test_that("continuous constrained scores and prior gradient match central differences", {
  for (na in c(FALSE, TRUE)) {
    fit <- suppressWarnings(.cn_lpa_fit(.cn_lpa(na = na), .cn_lpa_table()))
    pr <- .qn_mixture_problem(fit, fit$data, NULL)
    free <- setdiff(seq_along(pr$par), pr$fixed)
    set.seed(4)
    par <- pr$par + rnorm(length(pr$par), sd = 0.05)
    an <- .qn_mixture_scores(pr$unpack(par), pr$lay, fit$data, pr$Yp)
    fd <- .qn_fd_scores(pr$case_ll, par, free)
    expect_lt(max(abs(an$S[, free, drop = FALSE] - fd)), 1e-5)
    pg <- .qn_mixture_prior_grad(fit, pr$lay, fit$data, NULL, pr$wt)
    a  <- pg(pr$unpack(par))
    nd <- .qn_fd_grad2(pr$prior, par)
    expect_lt(max(abs(a$g[free] - nd$g[free])), 1e-5)
  }
})

test_that("a mean constraint rides along with variances_equal", {
  tab <- .cn_lpa_table()
  tab <- tab[tab$parameter == "mean", ]
  fit <- .cn_fit(.cn_lpa(), tab, K = 3, measurement = "continuous")
  v <- fit$mm$parameters$covariances
  expect_equal(unname(v[2, ]), unname(v[1, ]))
  expect_equal(fit$metrics$n_params, 5 + 3 + 2)
  pr <- .qn_mixture_problem(fit, fit$data, NULL)
  expect_length(pr$par, 5 + 3 + 2)
  # A variance constraint is refused there: variances_equal already sets them.
  expect_error(.cn_fit(.cn_lpa(), .cn_lpa_table(), K = 3,
                       measurement = "continuous"), "variances_equal = FALSE")
  expect_error(.cn_lpa_fit(.cn_lpa(), data.frame(parameter = "variance",
    item = "y1", class = 1, value = 0)), "must be positive")
})

# Polytomous items: three categories, three classes. u1's category 3 fixed at
# 0 in class 1; u4's whole vector equal across the classes.
.cn_cat <- function(n = 450, na = FALSE, seed = 13) {
  set.seed(seed)
  pr <- list(c(.7, .3, 0), c(.15, .25, .6), c(.1, .7, .2))
  cl <- sample(3, n, TRUE, c(.4, .35, .25))
  X <- t(vapply(cl, function(k) c(
    vapply(1:3, function(j) sample.int(3, 1, prob = pr[[(k + j - 2) %% 3 + 1]] + .02), 1L),
    sample.int(3, 1, prob = c(.5, .3, .2))), integer(4)))
  X[cl == 1, 1] <- pmin(X[cl == 1, 1], 2L)
  if (na) X[sample(length(X), 40)] <- NA
  colnames(X) <- paste0("u", 1:4)
  X
}
.cn_cat_table <- function()
  data.frame(parameter = "probability", item = c("u1", "u4", "u4", "u4"),
             category = c(3, NA, NA, NA), class = c(1, 1, 2, 3),
             value = c(0, NA, NA, NA), label = c(NA, "v", "v", "v"))
.cn_cat_fit <- function(X, cons = .cn_cat_table(), ...)
  .cn_fit(X, cons, K = 3, measurement = "categorical", ...)

test_that("polytomous items: a fixed category and a tied vector hold", {
  fit <- .cn_cat_fit(.cn_cat())
  P <- fit$mm$parameters$pis
  M <- fit$mm$max_val
  expect_identical(P[1, 3], 0)
  expect_equal(sum(P[1, 1:3]), 1)
  c4 <- 3 * M + 1:3
  expect_equal(P[2, c4], P[1, c4]); expect_equal(P[3, c4], P[1, c4])
  # 3 classes x 4 items x 2 free = 24; minus 1 (u1 class 1 has one free
  # ratio), minus 4 (u4's three vectors are one): 19, plus 2 class logits.
  expect_equal(fit$metrics$n_params, 21)
  expect_length(.qn_mixture_problem(fit, fit$data, NULL)$par, 21)
  me <- suppressMessages(measurement_estimates(fit, "hessian"))
  expect_equal(sum(me$constrained %in% "fixed"), 1)
  expect_equal(sum(me$constrained %in% "v"), 9)
  v <- me[me$constrained %in% "v" & me$category == 1, "se"]
  expect_equal(v[2], v[1]); expect_equal(v[3], v[1])
})

test_that("free categories share what a fixed one leaves, by their counts", {
  X <- .cn_cat(n = 90)
  cl <- rep_len(1:3, nrow(X))
  R <- outer(cl, 1:3, "==") * 1
  tab <- data.frame(parameter = "probability", item = "u2", category = 1,
                    class = 2, value = 0.5)
  mm <- .constraints_attach(build_emission("categorical", n_components = 3), tab, X, 3)
  mm <- init_params(mm, X, NULL)
  mm <- m_step(mm, X, R, alpha = 0)
  M <- mm$max_val
  n <- tabulate(X[cl == 2, "u2"], 3)
  expect_equal(unname(mm$parameters$pis[2, M + 1:3]),
               c(0.5, 0.5 * n[2:3] / sum(n[2:3])))
  # A tied vector is its classes' pooled proportions.
  tab <- data.frame(parameter = "probability", item = "u3", class = 1:2, label = "t")
  mm <- .constraints_attach(build_emission("categorical", n_components = 3), tab, X, 3)
  mm <- m_step(init_params(mm, X, NULL), X, R, alpha = 0)
  expect_equal(unname(mm$parameters$pis[1, 2 * M + 1:3]),
               tabulate(X[cl %in% 1:2, "u3"], 3) / sum(cl %in% 1:2))
})

test_that("polytomous constrained scores and prior gradient match central differences", {
  for (na in c(FALSE, TRUE)) {
    fit <- .cn_cat_fit(.cn_cat(na = na))
    pr <- .qn_mixture_problem(fit, fit$data, NULL)
    free <- setdiff(seq_along(pr$par), pr$fixed)
    set.seed(5)
    par <- pr$par + rnorm(length(pr$par), sd = 0.05)
    an <- .qn_mixture_scores(pr$unpack(par), pr$lay, fit$data, pr$Yp)
    fd <- .qn_fd_scores(pr$case_ll, par, free)
    expect_lt(max(abs(an$S[, free, drop = FALSE] - fd)), 1e-5)
    pg <- .qn_mixture_prior_grad(fit, pr$lay, fit$data, NULL, pr$wt)
    a  <- pg(pr$unpack(par))
    nd <- .qn_fd_grad2(pr$prior, par)
    expect_lt(max(abs(a$g[free] - nd$g[free])), 1e-5)
    # The step-3 packing is the same layout.
    expect_equal(.step1_pack_sub(fit$mm), .qn_pack_flat(fit$mm)$par)
    back <- .step1_unpack_sub(fit$mm, .step1_pack_sub(fit$mm))
    expect_equal(back$parameters$pis, fit$mm$parameters$pis, tolerance = 1e-10)
  }
})

test_that("the polytomous table is checked", {
  X <- .cn_cat()
  bad <- function(tab, msg) expect_error(.cn_cat_fit(X, tab), msg)
  row <- function(...) data.frame(parameter = "probability", ...)
  bad(row(item = "u1", class = 1, value = 0), "names its `category`")
  bad(row(item = "u1", category = 1, class = 1:2, label = "a"), "whole vector")
  bad(row(item = "u1", category = 4, class = 1, value = 0), "outside its item")
  bad(row(item = c("u1", "u2"), class = 1, label = "a"), "cannot span items")
  bad(rbind(row(item = "u1", category = 1, class = 1, value = 0.2, label = NA),
            row(item = "u1", category = NA, class = 1:2, value = NA, label = "a")),
      "not both")
  bad(row(item = "u1", category = 1:2, class = 1, value = c(.6, .4)),
      "leave nothing")
  bad(row(item = "u1", category = 1:3, class = 1, value = c(.5, .3, .1)),
      "must sum to 1")
})

# Count items: a class's rate fixed or tied (R/poisson.R).
.cn_counts <- function(n = 600, seed = 11) {
  set.seed(seed)
  L  <- rbind(c(1, 2, 0.5, 3), c(1, 2, 3, 0.8), c(4, 0.5, 2, 2))
  cl <- sample(3, n, TRUE, c(.4, .35, .25))
  X  <- matrix(rpois(n * 4, L[cl, ]), n)
  colnames(X) <- paste0("y", 1:4)
  X
}
.cn_rate_table <- function()
  data.frame(parameter = "rate", item = c("y1", "y1", "y2", "y2", "y3"),
             class = c(1, 2, 1, 2, 3), value = c(NA, NA, NA, NA, 2),
             label = c("a", "a", "b", "b", NA))

test_that("a count item's rates are fixed and tied, Poisson and NB2", {
  X <- .cn_counts()
  for (ms in c("count", "negbin")) {
    free <- .cn_fit(X, NULL, K = 3, measurement = ms)
    fit  <- .cn_fit(X, .cn_rate_table(), K = 3, measurement = ms)
    R <- fit$mm$parameters$rates
    expect_identical(R[1, "y1"], R[2, "y1"])
    expect_identical(R[1, "y2"], R[2, "y2"])
    expect_identical(unname(R[3, "y3"]), 2)
    expect_identical(attr(logLik(fit), "df"), attr(logLik(free), "df") - 3L)
    expect_lte(as.numeric(logLik(fit)), as.numeric(logLik(free)) + 1e-6)
    est <- measurement_estimates(fit)
    expect_identical(sum(est$constrained == "fixed", na.rm = TRUE), 1L)
  }
  expect_error(.cn_fit(X, transform(.cn_rate_table()[5, ], value = 0), K = 3,
                       measurement = "count"), "must be positive")
})

test_that("constrained rates pack, unpack and score as the table says", {
  X <- .cn_counts()
  X[sample(length(X), 40)] <- NA
  fit <- .cn_fit(X, .cn_rate_table(), K = 3, measurement = "count")
  par <- .step1_pack_sub(fit$mm)
  expect_length(par, 9)
  back <- .step1_unpack_sub(fit$mm, par)
  expect_equal(back$parameters$rates, fit$mm$parameters$rates, tolerance = 1e-10)
  pr <- .qn_mixture_problem(fit, fit$data, NULL)
  free <- setdiff(seq_along(pr$par), pr$fixed)
  set.seed(3)
  par <- pr$par + rnorm(length(pr$par), sd = 0.05)
  an <- .qn_mixture_scores(pr$unpack(par), pr$lay, fit$data, pr$Yp)
  fd <- .qn_fd_scores(pr$case_ll, par, free)
  expect_lt(max(abs(an$S[, free, drop = FALSE] - fd)), 1e-5)
  pg <- .qn_mixture_prior_grad(fit, pr$lay, fit$data, NULL, pr$wt)
  a  <- pg(pr$unpack(par))
  nd <- .qn_fd_grad2(pr$prior, par)
  expect_lt(max(abs(a$g[free] - nd$g[free])), 1e-5)
})

test_that("a zero-inflated item's rates and inflations are fixed and tied", {
  set.seed(31); n <- 800
  k <- sample(2, n, TRUE, c(.6, .4))
  L <- rbind(c(1, 2, .8, 3), c(4, .5, 2.5, 1))
  P <- rbind(c(.3, .1, .4, .2), c(.1, .35, .1, .3))
  X <- sapply(1:4, function(j) ifelse(runif(n) < P[k, j], 0, rpois(n, L[k, j])))
  X[sample(length(X), 100)] <- NA
  colnames(X) <- paste0("y", 1:4)
  tab <- data.frame(parameter = c("rate", "rate", "inflation", "inflation", "inflation"),
                    item = c("y1", "y3", "y2", "y2", "y4"), class = c(1, 2, 1, 2, 1),
                    value = c(NA, NA, NA, NA, .2), label = c("r", "r", "z", "z", NA))
  free <- .cn_fit(X, NULL, K = 2, measurement = "zip")
  fit  <- .cn_fit(X, tab, K = 2, measurement = "zip")
  p <- fit$mm$parameters
  expect_identical(unname(p$rates[1, "y1"]), unname(p$rates[2, "y3"]))
  expect_identical(p$inflation[1, "y2"], p$inflation[2, "y2"])
  expect_identical(unname(p$inflation[1, "y4"]), 0.2)
  expect_identical(attr(logLik(fit), "df"), attr(logLik(free), "df") - 3L)
  expect_lte(as.numeric(logLik(fit)), as.numeric(logLik(free)) + 1e-6)
  # The packed coordinates are the table's: one per slot, the fixed cell out.
  par <- .qn_pack_flat(fit$mm)$par
  expect_length(par, 13)
  back <- .qn_unpack_flat(fit$mm, par)
  expect_equal(back$parameters$inflation, p$inflation, tolerance = 1e-10)
  expect_equal(back$parameters$rates, p$rates, tolerance = 1e-10)
  expect_error(.cn_fit(X, transform(tab[5, ], value = 1), K = 2,
                       measurement = "zip"), "below 1")
})

# Ordered categories: thresholds fixed and tied (R/ordinal_constraints.R).
.cn_ordered <- function(n = 500, seed = 21) {
  set.seed(seed)
  tau <- list(rbind(c(-1, 0, 1), c(-1.5, -0.5, 0.5), c(-1, 0.5, 1.5)),
              rbind(c(0.5, 1.5, 2.5), c(0, 1, 2), c(-0.5, 0.5, 2.5)))
  cl <- sample(2, n, TRUE, c(.55, .45))
  X <- sapply(1:3, function(j) vapply(cl, function(k) {
    p <- diff(c(0, plogis(tau[[k]][j, ]), 1)); sample(4, 1, prob = p) }, 1L))
  colnames(X) <- paste0("u", 1:3)
  X
}
.cn_tau_table <- function()
  data.frame(parameter = "threshold", item = c("u1", "u2", "u2"),
             category = c(1, 2, 2), class = c(1, 1, 2), value = c(-1, NA, NA),
             label = c(NA, "t", "t"))
.cn_taus <- function(P, cols) qlogis(cumsum(P[cols])[-length(cols)])

test_that("a categorical item's thresholds are fixed and tied", {
  X <- .cn_ordered()
  free <- .cn_fit(X, NULL, K = 2, measurement = "categorical")
  fit  <- .cn_fit(X, .cn_tau_table(), K = 2, measurement = "categorical")
  P <- fit$mm$parameters$pis
  c1 <- .qn_cat_cols(fit$mm, 1); c2 <- .qn_cat_cols(fit$mm, 2)
  expect_equal(.cn_taus(P[1, ], c1)[1], -1, tolerance = 1e-8)
  expect_equal(.cn_taus(P[1, ], c2)[2], .cn_taus(P[2, ], c2)[2], tolerance = 1e-8)
  expect_identical(attr(logLik(fit), "df"), attr(logLik(free), "df") - 2L)
  expect_lte(as.numeric(logLik(fit)), as.numeric(logLik(free)) + 1e-6)
  est <- measurement_estimates(fit)
  expect_true(all(est$constrained[est$item %in% c("u1", "u2")] == "threshold"))
  expect_true(all(is.na(est$constrained[est$item == "u3"])))
  # The summary line names only the kinds of constraint the fit has.
  out <- capture.output(measurement_summary(fit))
  expect_true(any(grepl("^Constrained: 2 items through their thresholds \\(column", out)))
  expect_false(any(grepl("0 parameters fixed|0 held equal", out)))
})

test_that("constrained thresholds pack and score as the table says", {
  X <- .cn_ordered()
  X[sample(length(X), 30)] <- NA
  tab <- rbind(.cn_tau_table(),
               data.frame(parameter = "probability", item = "u3", category = NA,
                          class = 1:2, value = NA, label = "p"))
  fit <- .cn_fit(X, tab, K = 2, measurement = "categorical")
  par <- .step1_pack_sub(fit$mm)
  back <- .step1_unpack_sub(fit$mm, par)
  expect_equal(back$parameters$pis, fit$mm$parameters$pis, tolerance = 1e-8)
  pr <- .qn_mixture_problem(fit, fit$data, NULL)
  free <- setdiff(seq_along(pr$par), pr$fixed)
  set.seed(3)
  par <- pr$par + rnorm(length(pr$par), sd = 0.05)
  an <- .qn_mixture_scores(pr$unpack(par), pr$lay, fit$data, pr$Yp)
  fd <- .qn_fd_scores(pr$case_ll, par, free)
  expect_lt(max(abs(an$S[, free, drop = FALSE] - fd)), 1e-5)
  pg <- .qn_mixture_prior_grad(fit, pr$lay, fit$data, NULL, pr$wt)
  a  <- pg(pr$unpack(par))
  nd <- .qn_fd_grad2(pr$prior, par)
  expect_lt(max(abs(a$g[free] - nd$g[free])), 1e-5)
})

test_that("the threshold rows are checked", {
  X <- .cn_ordered()
  bad <- function(tab, msg) expect_error(.cn_fit(X, tab, K = 2,
                                                 measurement = "categorical"), msg)
  row <- function(...) data.frame(parameter = "threshold", ...)
  bad(row(item = "u1", category = 4, class = 1, value = 0), "names its cut")
  bad(row(item = "u1", category = 1:2, class = 1, value = c(1, 0)), "must increase")
  bad(rbind(row(item = "u1", category = 1, class = 1, value = 0, label = NA),
            data.frame(parameter = "probability", item = "u1", category = 2,
                       class = 2, value = 0.2, label = NA)), "one form or the other")
})

# A mixed measurement model: each row goes to the block holding its item.
.cn_mixed <- function(n = 600, seed = 31) {
  set.seed(seed)
  k <- sample(3, n, TRUE)
  P <- rbind(c(.9, .8), c(.85, .2), c(.1, .3))
  M <- rbind(c(0, 1), c(2, 1), c(2, -1))
  L <- c(1, 3, 1)
  X <- cbind(matrix(rbinom(2 * n, 1, P[k, ]), n),
             M[k, ] + matrix(rnorm(2 * n), n), rpois(n, L[k]))
  colnames(X) <- c("u1", "u2", "y1", "y2", "c1")
  X
}

test_that("a mixed model takes rows on each of its blocks", {
  X <- .cn_mixed()
  meas <- list(binary = 1:2, continuous = 3:4, count = 5)
  tab <- data.frame(parameter = c("probability", "probability", "mean", "mean", "rate", "rate"),
                    item = c("u1", "u1", "y1", "y2", "c1", "c1"),
                    class = c(1, 2, 2, 1, 1, 3), value = c(NA, NA, NA, 0, NA, NA),
                    label = c("p", "p", NA, NA, "r", "r"))
  tab$value[3] <- 2
  free <- .cn_fit(X, NULL, K = 3, measurement = meas)
  fit  <- .cn_fit(X, tab, K = 3, measurement = meas)
  m <- fit$mm$models
  expect_equal(m$binary$parameters$pis[1, 1], m$binary$parameters$pis[2, 1])
  expect_identical(unname(m$continuous$parameters$means[2, 1]), 2)
  expect_identical(unname(m$continuous$parameters$means[1, 2]), 0)
  expect_equal(m$count$parameters$rates[1, 1], m$count$parameters$rates[3, 1])
  expect_identical(attr(logLik(fit), "df"), attr(logLik(free), "df") - 4L)
  est <- measurement_estimates(fit)
  expect_identical(sum(est$constrained %in% "fixed"), 2L)
  expect_identical(sort(unique(est$constrained[!is.na(est$constrained) &
                                                 est$constrained != "fixed"])),
                   c("p", "r"))
  bad <- data.frame(parameter = c("probability", "mean"), item = c("u1", "y1"),
                    class = 1, label = "x")
  expect_error(.cn_fit(X, bad, K = 3, measurement = meas), "different types")
})

test_that("step 3 on a constrained mixed step 1 carries its uncertainty", {
  X <- .cn_mixed()
  meas <- list(binary = 1:2, continuous = 3:4, count = 5)
  tab <- data.frame(parameter = c("probability", "probability", "mean", "rate", "rate"),
                    item = c("u1", "u1", "y2", "c1", "c1"), class = c(1, 2, 1, 1, 3),
                    value = c(NA, NA, 0, NA, NA), label = c("p", "p", NA, "r", "r"))
  fit <- .cn_fit(X, tab, K = 3, measurement = meas,
                 bayes_constants = list(latent = 0, categorical = 0, poisson = 0,
                                        variances = 0))
  set.seed(32); x <- rnorm(nrow(X))
  # A fixed cell is no coordinate and a tie one, so the packing counts the
  # fit's own parameters, and the step-1 term is J Sigma1 J'.
  chk <- .step1_term_fd(fit, x)
  expect_identical(chk$n_par, as.integer(attr(logLik(fit), "df")))
  expect_lt(abs(chk$round_trip), 1e-8)
  expect_gt(chk$size, 1e-5)
  expect_lt(chk$gap, 1e-6 + 1e-4 * chk$size)
  # Every route runs on it.
  z <- rnorm(nrow(X))
  for (cr in c("BCH", "ML"))
    expect_true(all(is.finite(suppressWarnings(suppressMessages(
      add_outcome(fit, z, correction = cr)))$sm$parameters$ses)))
  two <- suppressMessages(add_covariates(fit, x, n_steps = 2))
  expect_true(all(is.finite(two$sm$parameters$V_robust)))
})

test_that("a constrained count fit runs the staged search, and a binary one does not", {
  set.seed(4)
  n  <- 400
  cl <- sample(1:2, n, TRUE)
  X  <- matrix(rpois(n * 3, ifelse(cl == 1, 0.7, 3)), n,
               dimnames = list(NULL, paste0("y", 1:3)))
  tab <- data.frame(parameter = "rate", item = c("y1", "y2"), class = 1,
                    value = NA, label = "r")
  f <- suppressMessages(fit_mixture(X, 2, "count", constraints = tab, n_init = 20,
                                    random_state = 1, n_cores = 1))
  expect_false(is.null(.em_table_stage(f$mm)))
  # Twenty steps rank the starts; the best fifth are run on, more where
  # fewer than half of those reach the maximum.
  expect_lt(f$n_starts, 20L)
  expect_gte(2 * f$n_replicated, f$n_starts)
  expect_null(.em_table_stage(suppressMessages(fit_mixture(X, 2, "count", n_init = 2,
                                                            random_state = 1))$mm))
  B <- (X > 1) * 1
  tb <- data.frame(parameter = "probability", item = c("y1", "y2"), class = 1,
                   value = NA, label = "p")
  fb <- suppressMessages(fit_mixture(B, 2, "binary", constraints = tb, n_init = 2,
                                     random_state = 1))
  expect_null(.em_table_stage(fb$mm))
})
