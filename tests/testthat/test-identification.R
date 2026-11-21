# The identification check (R/identification.R): a warning when the data
# cannot pin down some parameters, silence otherwise.

.id_lca <- function(n, P, w, seed) {
  set.seed(seed)
  z <- sample(seq_along(w), n, TRUE, w)
  X <- matrix(rbinom(n * ncol(P), 1, P[z, ]), n)
  colnames(X) <- paste0("u", seq_len(ncol(P)))
  X
}
.id_P <- rbind(c(.9, .85, .8, .9, .85), c(.2, .8, .15, .75, .2),
               c(.1, .15, .1, .2, .1))
.id_fit <- function(X, K, ...)
  suppressMessages(fit_mixture(X, n_classes = K, measurement = "binary",
                               n_init = 10, random_state = 1, n_cores = 1, ...))
.id_warnings <- function(expr) {
  w <- list()
  val <- withCallingHandlers(expr, warning = function(c) {
    w[[length(w) + 1L]] <<- c
    invokeRestart("muffleWarning")
  })
  list(value = val, warnings = w)
}
.id_fired <- function(r)
  vapply(r$warnings, inherits, logical(1), "mixtureEM_not_identified")

test_that("three classes on four binary items are flagged (Goodman, 1974)", {
  X <- .id_lca(500, .id_P[, 1:4], c(.4, .35, .25), 4601)
  r <- .id_warnings(.id_fit(X, 3))
  expect_equal(sum(.id_fired(r)), 1L)
  msg <- conditionMessage(r$warnings[.id_fired(r)][[1L]])
  expect_lt(nchar(msg), 300)
  expect_match(msg, "default prior chose these")
  chk <- r$value$identification
  expect_false(chk$identified)
  expect_equal(chk$n_directions, 1L)
  expect_lt(chk$smallest, 1e-12)
  expect_true(all(c("parameter", "item", "class", "share") %in%
                    names(chk$parameters)))
  expect_output(summary(r$value), "not identified by the data")
})

test_that("an identified model is silent and leaves the printout alone", {
  X <- .id_lca(400, .id_P[1:2, ], c(.6, .4), 7)
  r <- .id_warnings(.id_fit(X, 2))
  expect_false(any(.id_fired(r)))
  expect_true(r$value$identification$identified)
  expect_gt(r$value$identification$smallest, 1e-6)
  expect_no_match(paste(capture.output(summary(r$value)), collapse = "\n"),
                  "not identified")
})

test_that("a negative df is said once, by its own warning", {
  X <- .id_lca(300, .id_P[, 1:3], c(.4, .35, .25), 11)
  r <- .id_warnings(.id_fit(X, 3))
  msgs <- vapply(r$warnings, conditionMessage, "")
  expect_true(any(grepl("df = ", msgs, fixed = TRUE)))
  expect_false(any(.id_fired(r)))
})

test_that("with the prior off the wording says the values are arbitrary", {
  chk <- list(parameters = data.frame(parameter = "probability", item = "u1",
                                      class = 2L, share = 1),
              item_order = "u1")
  msg <- .identification_message(chk, prior_on = FALSE)
  expect_match(msg, "item u1 in class 2")
  expect_match(msg, "arbitrary")
  chk$unit <- "status"
  chk$parameters <- rbind(chk$parameters,
                          data.frame(parameter = "transition", item = NA,
                                     class = NA, share = 1))
  msg <- .identification_message(chk, prior_on = TRUE)
  expect_match(msg, "in status 2, or the transition probabilities")
  expect_match(msg, "Fewer statuses")
})

test_that("a latent transition model with two items an occasion is flagged", {
  set.seed(5)
  n <- 400
  s1 <- sample(1:3, n, TRUE, c(.4, .35, .25))
  Tm <- rbind(c(.8, .1, .1), c(.1, .8, .1), c(.1, .1, .8))
  s2 <- vapply(s1, function(k) sample(1:3, 1, prob = Tm[k, ]), integer(1))
  P  <- rbind(c(.9, .85), c(.2, .8), c(.1, .15))
  X  <- cbind(matrix(rbinom(2 * n, 1, P[s1, ]), n),
              matrix(rbinom(2 * n, 1, P[s2, ]), n))
  r <- .id_warnings(suppressMessages(fit_lta(
    X, n_statuses = 3, times = 2, measurement = "binary",
    measurement_invariance = "none", n_init = 5, random_state = 1,
    n_cores = 1)))
  expect_equal(sum(.id_fired(r)), 1L)
  expect_false(r$value$identification$identified)
  expect_match(conditionMessage(r$warnings[.id_fired(r)][[1L]]), "statuses")
})
