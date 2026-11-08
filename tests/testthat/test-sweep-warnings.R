# compare_mixtures() and compare_longitudinal(): a warning one K's fit raises
# reaches the user prefixed with the model it came from, an identical message
# from several K once, and with its condition class kept (.sweep_reraise()).

.sweep_lca <- function(n = 300) {
  set.seed(1)
  cl <- sample(2, n, TRUE)
  p <- rbind(c(.8, .8, .7, .2, .3), c(.2, .3, .2, .8, .7))
  X <- sapply(1:5, function(j) rbinom(n, 1, p[cl, j]))
  colnames(X) <- paste0("u", 1:5)
  X
}

.catch_warnings <- function(expr) {
  w <- list()
  withCallingHandlers(invisible(utils::capture.output(expr)),
    warning = function(cw) { w[[length(w) + 1L]] <<- cw; invokeRestart("muffleWarning") })
  w
}

test_that("compare_mixtures() names the K a warning came from and collapses repeats", {
  X <- .sweep_lca()
  orig <- fit_mixture_internal
  local_mocked_bindings(fit_mixture_internal = function(...) {
    k <- list(...)$n_components
    if (k > 1L) warning("the same message at every K")
    if (k == 3L) warning(structure(class = c("mixtureEM_probe", "warning", "condition"),
                                   list(message = "only at three", call = NULL)))
    orig(...)
  })
  w <- .catch_warnings(compare_mixtures(X, k_range = 1:3, measurement = "binary",
                                        n_init = 2, n_cores = 1))
  msgs <- vapply(w, conditionMessage, "")
  expect_length(msgs, 2L)
  expect_true("Models with 2 and 3 classes: the same message at every K" %in% msgs)
  expect_true("3-class model: only at three" %in% msgs)
  # The condition keeps its class, so a handler written for it still matches.
  probe <- w[[which(msgs == "3-class model: only at three")]]
  expect_s3_class(probe, "mixtureEM_probe")
  expect_null(conditionCall(probe))
})

test_that("compare_longitudinal() prefixes each K's warning and still muffles its own", {
  set.seed(2); n <- 300
  cl <- sample(2, n, TRUE)
  Y <- matrix(rnorm(n * 4, rep(c(0, 2)[cl], 4)), n) + outer(rep(1, n), 0:3 * .5)
  colnames(Y) <- paste0("y", 1:4)
  orig <- fit_gmm
  local_mocked_bindings(fit_gmm = function(...) {
    k <- list(...)$n_classes
    warning(sprintf("a message of the %d-class fit", k))
    warning(structure(class = c("mixtureEM_replication", "warning", "condition"),
                      list(message = "unreplicated", call = NULL)))
    orig(...)
  })
  w <- .catch_warnings(suppressMessages(compare_longitudinal(
    Y, k_range = 1:2, model = "gmm", family = "gaussian", times = 4,
    n_init = 2, n_cores = 1, verbose = FALSE)))
  msgs <- vapply(w, conditionMessage, "")
  expect_true("1-class model: a message of the 1-class fit" %in% msgs)
  expect_true("2-class model: a message of the 2-class fit" %in% msgs)
  expect_true(all(grepl("^(1|2)-class model: |^Models with 1 and 2 classes: ", msgs)))
  expect_false(any(vapply(w, inherits, TRUE, "mixtureEM_replication")))
})

test_that("a sweep with no warning raises none", {
  X <- .sweep_lca()
  w <- .catch_warnings(compare_mixtures(X, k_range = 1:2, measurement = "binary",
                                        n_init = 2, n_cores = 1))
  expect_length(w, 0L)
})
