# ==============================================================================
# Latent transition analysis - the single-chain forward-backward engine
# ==============================================================================
#
# Structural checks that need no external oracle: internal consistency of
# the forward-backward recursions, weighting, and restriction arithmetic.

# ------------------------------------------------------------------------------
# Structural checks, which need no external oracle
# ------------------------------------------------------------------------------

test_that("frequency weights agree with the expanded case-level data", {
  set.seed(11)
  pat <- as.matrix(expand.grid(rep(list(0:1), 3)))
  w   <- c(40, 12, 9, 15, 11, 7, 6, 30)
  expanded <- pat[rep(seq_len(nrow(pat)), w), , drop = FALSE]

  a <- fit_lta(pat, n_statuses = 2, times = 3, measurement = "binary",
               weights = w, weight_type = "frequency", n_init = 10,
               random_state = 3, standard_errors = FALSE)
  b <- fit_lta(expanded, n_statuses = 2, times = 3, measurement = "binary",
               n_init = 10, random_state = 3, standard_errors = FALSE)

  expect_equal(a$loglik, b$loglik, tolerance = 1e-6)
  expect_equal(a$n_params, b$n_params)
})

test_that("the forward-backward posteriors are proper distributions", {
  set.seed(12)
  X <- matrix(rbinom(400 * 4, 1, 0.5), ncol = 4)
  fit <- fit_lta(X, n_statuses = 2, times = 4, measurement = "binary",
                 n_init = 5, random_state = 4, standard_errors = FALSE)

  for (g in fit$gamma) expect_equal(unname(rowSums(g)), rep(1, nrow(X)),
                                    tolerance = 1e-8)
  # Each pairwise table sums to the effective sample size, being a joint
  # distribution over consecutive statuses summed over cases.
  for (xi in fit$xi) expect_equal(sum(xi), nrow(X), tolerance = 1e-6)
  # And its row sums are the occasion's status counts.
  for (t in seq_along(fit$xi))
    expect_equal(unname(rowSums(fit$xi[[t]])),
                 unname(colSums(fit$gamma[[t]])), tolerance = 1e-6)
})

test_that("forbidden transitions hold the ruled-out cells at exactly zero", {
  set.seed(13)
  X <- matrix(rbinom(300 * 4, 1, 0.5), ncol = 4)
  # No return from status 2 to status 1: an absorbing second stage.
  fit <- fit_lta(X, n_statuses = 2, times = 4, measurement = "binary",
                 forbidden_transitions = matrix(c(0, 0, 1, 0), 2, 2,
                                                byrow = TRUE),
                 n_init = 5, random_state = 5, standard_errors = FALSE)

  for (m in fit$tau) expect_equal(m[2, 1], 0)
  for (m in fit$tau) expect_equal(unname(rowSums(m)), c(1, 1), tolerance = 1e-10)
  # The forbidden cell is not charged a parameter: 1 (delta) + 3 x 1 (row 1 of
  # each transition matrix, row 2 being fixed) + 2 (the one item's response
  # probabilities, held equal across occasions by the default invariance).
  expect_equal(fit$n_params, 1L + 3L + 2L)
})

# ------------------------------------------------------------------------------
# Two-level indicators that are not coded 0/1
# ------------------------------------------------------------------------------

test_that("1/2-coded indicators fit the same model as their 0/1 recoding", {
  set.seed(21)
  n   <- 300
  st  <- sample(1:2, n, TRUE)
  p   <- rbind(c(0.8, 0.75, 0.85), c(0.2, 0.25, 0.15))
  X01 <- cbind(matrix(rbinom(n * 3, 1, p[st, ]), n, 3),
               matrix(rbinom(n * 3, 1, p[st, ]), n, 3))
  colnames(X01) <- paste0("i", rep(1:3, 2), "@T", rep(1:2, each = 3))

  a <- fit_lta(X01, n_statuses = 2, times = 2, measurement = "binary",
               n_init = 5, random_state = 7, standard_errors = FALSE)
  expect_message(
    b <- fit_lta(X01 + 1, n_statuses = 2, times = 2, measurement = "binary",
                 n_init = 5, random_state = 7, standard_errors = FALSE),
    "Recoded binary indicators")

  expect_equal(a$loglik, b$loglik, tolerance = 1e-8)
})

test_that("the binary recode pools the occasions rather than deciding per column", {
  set.seed(22)
  n  <- 200
  # Two well-separated statuses of roughly equal size, so the fit has dense
  # transition rows and nothing else to complain about.
  s1 <- sample(1:2, n, TRUE)
  s2 <- ifelse(runif(n) < .75, s1, 3 - s1)
  mk <- function(s) matrix(rbinom(n * 2, 1, ifelse(s == 1, .9, .1)), n, 2)
  X  <- cbind(mk(s1), mk(s2)) + 1
  colnames(X) <- paste0("i", rep(1:2, 2), "@T", rep(1:2, each = 2))
  # Item 1 happens to observe only the upper level at the second occasion. A
  # per-column recode would map that 2 to 0, contradicting the first occasion.
  X[, 3] <- 2

  expect_silent(
    fit <- suppressMessages(
      fit_lta(X, n_statuses = 2, times = 2, measurement = "binary",
              n_init = 3, random_state = 8, standard_errors = FALSE)))
  expect_true(is.finite(fit$loglik))

  rec <- suppressMessages(.recode_binary_blocks(X, n_items = 2, n_blocks = 2)$X)
  expect_equal(unname(rec[, 3]), rep(1, n))
  expect_true(all(rec %in% c(0, 1)))
})

# ------------------------------------------------------------------------------
# The two priors are separate: `smoothing` for the chain, `bayes_constants` for
# the measurement model
# ------------------------------------------------------------------------------
#
# Four binary items, the fourth of them constant within status, so unsmoothed ML
# drives its response probabilities to exactly 0 and 1 and the measurement prior
# is the only thing holding them off the boundary.
.lta_prior_fixture <- function() {
  set.seed(11)
  n <- 120; J <- 4
  s1 <- sample(1:2, n, TRUE, c(.6, .4))
  s2 <- ifelse(runif(n) < .8, s1, 3 - s1)
  mk <- function(s) {
    m <- matrix(0, n, J)
    for (j in 1:J) {
      p <- ifelse(s == 1, c(.95, .95, .95, 1.0)[j], c(.05, .05, .05, 0.0)[j])
      m[, j] <- rbinom(n, 1, p)
    }
    m
  }
  X <- cbind(mk(s1), mk(s2))
  colnames(X) <- c(paste0("i", 1:J, "_t1"), paste0("i", 1:J, "_t2"))
  X
}

.lta_rho <- function(f)
  sort(as.numeric(unlist(lapply(f$mm$models, function(m) m$parameters$pis))))

test_that("bayes_constants reaches the measurement model", {
  X  <- .lta_prior_fixture()
  go <- function(...) fit_lta(X, n_statuses = 2, times = 2, n_init = 3,
                              measurement = "binary", random_state = 1, standard_errors = FALSE, ...)

  a <- .lta_rho(go())
  b <- .lta_rho(go(bayes_constants = list(categorical = 5)))

  # `smoothing` used to be passed into the measurement model's M-step, where it
  # won the fallback to `bayes_constants$categorical` and made the documented
  # argument inert: these two were identical to the last digit.
  expect_false(isTRUE(all.equal(a, b)))
  expect_lt(max(b), max(a))
})

test_that("smoothing does not supply the measurement model's prior", {
  X <- .lta_prior_fixture()
  f <- fit_lta(X, measurement = "binary", n_statuses = 2, times = 2, n_init = 3, random_state = 1,
               smoothing = 0, standard_errors = FALSE)
  r <- .lta_rho(f)

  # `smoothing = 0` asks for unsmoothed transitions. It used to strip the
  # measurement prior with them, sending rho to 1 and to 3.6e-10 - the boundary
  # estimates that make interval estimates for those parameters meaningless.
  # The default `bayes_constants$categorical` now holds them off it.
  expect_lt(max(r), 1 - 1e-6)
  expect_gt(min(r), 1e-4)
  # The transitions themselves are unsmoothed, which is what was asked for.
  expect_lt(min(vapply(f$tau, min, numeric(1))),
            min(vapply(fit_lta(X, measurement = "binary", n_statuses = 2, times = 2, n_init = 3,
                               random_state = 1, standard_errors = FALSE)$tau,
                       min, numeric(1))))
})

test_that("fit_lta() warns that bayes_constants$latent is not read", {
  X <- .lta_prior_fixture()
  go <- function(...) fit_lta(X, n_statuses = 2, times = 2, n_init = 3,
                              measurement = "binary", random_state = 1, standard_errors = FALSE, ...)

  expect_warning(go(bayes_constants = list(latent = 0)), "smoothing")
  # `categorical` is read, so it must not trigger the same warning.
  expect_warning(go(bayes_constants = list(categorical = 0)), regexp = NA)

  # The warning is purely informational: the fit itself is unaffected.
  a <- suppressWarnings(go(bayes_constants = list(latent = 0)))
  b <- go()
  expect_equal(a$metrics$ll, b$metrics$ll)
})

# ------------------------------------------------------------------------------
# How much of a transition row the prior is carrying
# ------------------------------------------------------------------------------

test_that("the reported pull is the Fienberg-Holland weight of the row", {
  set.seed(41)
  n  <- 400
  s1 <- sample(1:2, n, TRUE)
  s2 <- ifelse(runif(n) < .75, s1, 3 - s1)
  mk <- function(s) matrix(rbinom(n * 3, 1, ifelse(s == 1, .85, .15)), n, 3)
  fit <- fit_lta(cbind(mk(s1), mk(s2)), measurement = "binary", n_statuses = 2, times = 2, n_init = 3,
                 random_state = 1, standard_errors = FALSE)

  inf <- fit$smoothing_influence
  expect_equal(nrow(inf), 2L)                       # one row per origin status
  expect_null(inf$class)                            # dropped for a single chain
  # pull = [a / (m + a)] * (1 - 1/Ka), exactly, where a = alpha / (K * C) is the
  # share of the table's prior mass that one origin row carries. Here alpha = 1,
  # K = 2 and C = 1, so a = 0.5, and both destinations are admissible.
  a <- 1 / 2
  expect_equal(inf$pull, (a / (inf$n_expected + a)) * 0.5, tolerance = 1e-12)
  # The expected counts are the rows of the transition table the M-step formed.
  expect_equal(sum(inf$n_expected), sum(fit$xi[[1]]), tolerance = 1e-8)

  # A row this dense is nowhere near the threshold, so the fit stays quiet and
  # the printed output is unchanged.
  expect_lt(max(inf$pull), 0.05)
  expect_false(any(grepl("prior pull", capture.output(print(fit)))))
})

test_that("a sparse origin row is reported, and pooling the occasions relieves it", {
  # A transition row carries alpha / K of the table's prior mass, not all of it,
  # so a row has to be genuinely thin before the prior is 5% of it: at K = 3 the
  # threshold is crossed below about four expected cases. The rarest status here
  # is fitted at roughly 2.4. The threshold itself is unchanged.
  set.seed(17)
  n  <- 60
  p  <- rbind(c(.9, .9, .9, .9), c(.5, .1, .9, .5), c(.1, .1, .1, .1))
  mk <- function(s) matrix(rbinom(n * 4, 1, p[s, ]), n, 4)
  s  <- lapply(1:3, function(i) sample(1:3, n, TRUE, c(.60, .38, .02)))
  X  <- do.call(cbind, lapply(s, mk))
  go <- function(...) fit_lta(X, n_statuses = 3, times = 3, n_init = 5,
                              measurement = "binary", random_state = 3, standard_errors = FALSE, ...)

  expect_warning(fit <- go(), "transitions out of status",
                 class = "mixtureEM_smoothing")
  expect_true(any(grepl("Max prior pull",
                        capture.output(suppressWarnings(print(fit))))))

  inf <- fit$smoothing_influence
  expect_equal(nrow(inf), 3L * 2L)                  # 3 origin statuses x 2 pairs
  expect_gt(max(inf$pull), 0.05)

  # Pooling the occasions puts three occasions' counts behind one pseudo-case,
  # which is the remedy the message recommends: the pull falls below the
  # threshold and the warning goes away.
  pooled <- suppressWarnings(go(transition_invariance = "full"))
  expect_true(all(is.na(pooled$smoothing_influence$occasion)))
  expect_lt(max(pooled$smoothing_influence$pull), max(inf$pull))

  # With no prior there is nothing to report.
  expect_null(suppressWarnings(go(smoothing = 0))$smoothing_influence)
})

test_that("nothing is reported when the prior does not reach the transitions", {
  # The same data that raises the warning above, which is what makes this a
  # test: the origin rows are just as thin, so anything reported here would be
  # reported on a model whose transition matrices `smoothing` never touches.
  # With covariates they are the fitted values of a multinomial logit
  # (.lta_mstep_tau_cov), which does not call .lta_normalise().
  set.seed(17)
  n  <- 60
  p  <- rbind(c(.9, .9, .9, .9), c(.5, .1, .9, .5), c(.1, .1, .1, .1))
  mk <- function(s) matrix(rbinom(n * 4, 1, p[s, ]), n, 4)
  s  <- lapply(1:3, function(i) sample(1:3, n, TRUE, c(.60, .38, .02)))
  X  <- do.call(cbind, lapply(s, mk))
  go <- function(...) fit_lta(X, n_statuses = 3, times = 3, n_init = 5,
                              measurement = "binary", random_state = 3, standard_errors = FALSE, ...)

  quiet <- function(expr) withCallingHandlers(
    expr, mixtureEM_smoothing = function(w)
      stop("the smoothing warning fired on a covariate model"))

  cov_fit <- suppressWarnings(quiet(go(predictors_transition = rnorm(n))))
  expect_null(cov_fit$smoothing_influence)

  # A grouping variable reaches the transitions the same way, as dummy
  # predictors, so `group_effects` including them is the same case.
  grp_fit <- suppressWarnings(quiet(go(
    group = factor(sample(c("a", "b"), n, TRUE)),
    group_effects = "transitions")))
  expect_null(grp_fit$smoothing_influence)

  # But a group that only shifts the initial prevalences leaves the transitions
  # smoothed, so that model still reports.
  init_fit <- suppressWarnings(go(
    group = factor(sample(c("a", "b"), n, TRUE)), group_effects = "initial"))
  expect_false(is.null(init_fit$smoothing_influence))
})

test_that("an argument fit_lta() does not take is refused, with the nearest name", {
  X <- .lta_ordinal_sim(n = 60, Tn = 2)
  expect_error(fit_lta(X, n_statues = 3, times = 2, measurement = "ordinal",
                       n_init = 1, n_cores = 1),
               "no argument `n_statues`.*Did you mean `n_statuses`")
  expect_error(fit_lta(X, n_statuses = 2, times = 2, measurement = "ordinal",
                       cats = c(3L, 3L, 2L), n_init = 1, n_cores = 1),
               "no argument `cats`")
})
