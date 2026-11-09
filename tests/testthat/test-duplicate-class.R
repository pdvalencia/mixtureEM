# Copied and empty classes (R/duplicate_class.R). A K-class fit started on a
# copy of a class, or on a class with no cases, stays there under plain ML: it
# is the (K-1)-class fit again, and must be flagged rather than reported.

dup_data <- function() {
  set.seed(4)
  z <- sample(2, 400, TRUE)
  P <- rbind(c(.8, .75, .8, .7, .75, .8), c(.25, .2, .3, .25, .2, .3))
  X <- matrix(rbinom(400 * 6, 1, P[z, ]), 400) * 1
  colnames(X) <- paste0("u", 1:6)
  X
}
ml <- list(categorical = 0, latent = 0, variances = 0)

# A 3-class donor built from a 2-class fit: class 3 copies class 2 (`copy`),
# or is a class at weight e^-30 with every item probability .5 (`empty`).
donor3 <- function(f2, how = c("copy", "empty")) {
  how <- match.arg(how)
  d <- f2
  P <- d$mm$parameters$pis
  d$mm$parameters$pis <- rbind(P, if (how == "copy") P[2, ] else rep(.5, ncol(P)))
  d$mm$n_components <- 3L
  d$n_components <- 3L
  d$weights <- if (how == "copy")
    c(f2$weights[1], f2$weights[2] / 2, f2$weights[2] / 2)
  else c(f2$weights, exp(-30))
  d
}

test_that("a fit started on a copied class is flagged, and is the K-1 fit", {
  X  <- dup_data()
  f2 <- suppressWarnings(fit_mixture(X, n_classes = 2, measurement = "binary",
                                     n_init = 10, random_state = 1, n_cores = 1,
                                     bayes_constants = ml))
  w  <- list()
  f3 <- withCallingHandlers(
    fit_mixture(X, n_classes = 3, measurement = "binary",
                refine_from = donor3(f2, "copy"), n_cores = 1,
                bayes_constants = ml),
    warning = function(c) { w[[length(w) + 1L]] <<- c
                            invokeRestart("muffleWarning") })
  expect_lt(abs(f3$metrics$ll - f2$metrics$ll), 1e-6)
  d <- .duplicate_classes(f3)
  expect_false(is.null(d$pairs))
  expect_length(d$empty, 0L)
  dup <- Filter(function(c) inherits(c, "mixtureEM_duplicate_class"), w)
  expect_length(dup, 1L)
  expect_match(conditionMessage(dup[[1L]]), "copies of each other")
  # One diagnosis per fit: no replication warning beside it.
  expect_false(any(vapply(w, inherits, TRUE, "mixtureEM_replication")))
  expect_lt(nchar(conditionMessage(dup[[1L]])), 300)

  # A test of 2 against 3 classes on it says why its statistic is zero.
  expect_warning(lr_test(f2, f3), class = "mixtureEM_duplicate_class")
})

test_that("a fit started on an empty class is flagged as empty", {
  X  <- dup_data()
  f2 <- suppressWarnings(fit_mixture(X, n_classes = 2, measurement = "binary",
                                     n_init = 10, random_state = 1, n_cores = 1,
                                     bayes_constants = ml))
  expect_warning(
    f3 <- fit_mixture(X, n_classes = 3, measurement = "binary",
                      refine_from = donor3(f2, "empty"), n_cores = 1,
                      bayes_constants = ml),
    "less than one case", class = "mixtureEM_duplicate_class")
  expect_lt(abs(f3$metrics$ll - f2$metrics$ll), 1e-6)
  d <- .duplicate_classes(f3)
  expect_length(d$empty, 1L)
  expect_null(d$pairs)
})

test_that("a sweep marks a no-gain row, prints it and warns once, by K", {
  X   <- dup_data()
  invisible(capture.output(cmp <- suppressWarnings(compare_mixtures(
    X, k_range = 1:3, measurement = "binary", n_init = 10, n_cores = 1,
    bayes_constants = ml))))
  # A clean sweep: nothing marked.
  expect_false(any(cmp$fit_table$NoGain))
  expect_null(.duplicate_classes(cmp$models$K3))

  # The same table with K = 3 replaced by a copy of K = 2.
  f3 <- suppressWarnings(fit_mixture(X, n_classes = 3, measurement = "binary",
                                     refine_from = donor3(cmp$models$K2, "copy"),
                                     n_cores = 1, bayes_constants = ml))
  tab <- cmp$fit_table
  tab$NoGain <- NULL
  tab$LL[3] <- f3$metrics$ll
  models <- cmp$models
  models$K3 <- f3
  held <- new.env(parent = emptyenv()); held$w <- list()
  tab <- .sweep_flag_duplicates(tab, models, held)
  expect_identical(tab$NoGain, c(FALSE, FALSE, TRUE))
  expect_length(held$w, 1L)
  expect_warning(.sweep_reraise(held), "^3-class model: Classes",
                 class = "mixtureEM_duplicate_class")

  # The likelihood rule alone, for a fit whose own check sees nothing.
  tab2 <- cmp$fit_table
  tab2$LL[3] <- tab2$LL[2] + 0.001
  held$w <- list()
  tab2 <- .sweep_flag_duplicates(tab2, cmp$models, held)
  expect_identical(tab2$NoGain, c(FALSE, FALSE, TRUE))
  expect_match(conditionMessage(held$w[[1L]]$cond), "no higher than the 2-class")

  cmp$fit_table <- tab
  cmp$fit_table$Unreplicated[3] <- TRUE
  out <- capture.output(print(cmp))
  expect_true(any(grepl("!", out[grepl("^ +3 ", out)], fixed = TRUE)))
  expect_true(any(grepl("^! No better than K - 1 at K = 3", out)))
  # The no-gain row carries that diagnosis alone.
  expect_false(any(grepl("Unreplicated maximum", out)))
})
