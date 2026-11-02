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
.cn_fit <- function(X, cons, K = 4, ...)
  suppressMessages(fit_mixture(X, n_classes = K, measurement = "binary",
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
                            colnames(X), K)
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
                            colnames(X), K)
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
  bad(.cn_table(), "not available yet together with `group`",
      group = rep(1:2, length.out = nrow(X)))
  expect_error(suppressMessages(fit_mixture(
    matrix(rnorm(200), 100), n_classes = 2, measurement = "continuous",
    constraints = data.frame(parameter = "probability", item = "V1", class = 1,
                             value = 0), n_cores = 1)), "binary items so far")
})

test_that("blrt() refuses a constrained fit", {
  X <- .cn_allnothing()
  fit <- .cn_fit(X, .cn_table())
  expect_error(blrt(X, k_small = 3, k_large = 4, measurement = "binary",
                    fits = list(.cn_fit(X, NULL, K = 3), fit), verbose = FALSE),
               "constraint table")
})
