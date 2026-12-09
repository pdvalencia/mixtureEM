# link_models(): the three-step between two different mixture models.

.link_sim <- function(n = 600, seed = 11) {
  set.seed(seed)
  s1 <- sample(1:3, n, replace = TRUE)
  s2 <- ifelse(runif(n) < c(0.85, 0.5, 0.15)[s1], 1L, 2L)
  X1 <- sapply(1:6, function(j) rbinom(n, 1, c(0.9, 0.5, 0.1)[s1]))
  X2 <- sapply(1:4, function(j) rnorm(n, c(0, 2.5)[s2]))
  list(s1 = s1, s2 = s2, X1 = X1, X2 = X2)
}

test_that("link_models() fits the saturated K1 x K2 table", {
  d <- .link_sim()
  a <- suppressMessages(fit_mixture(d$X1, n_classes = 3, measurement = "binary",
                                    n_init = 5, random_state = 1))
  b <- suppressMessages(fit_mixture(d$X2, n_classes = 2,
                                    measurement = "continuous",
                                    n_init = 5, random_state = 1))
  fit <- link_models(list(early = a, late = b), random_state = 1)

  expect_s3_class(fit, "linked_model")
  expect_equal(fit$n_parameters, 2L + 1L + 2L)
  expect_equal(dim(fit$transitions[[1]]), c(3L, 2L))
  expect_equal(unname(rowSums(fit$transitions[[1]])), rep(1, 3))
  expect_equal(sum(fit$initial), 1)
  expect_length(fit$se, 5L)
  expect_s3_class(logLik(fit), "logLik")
  expect_output(print(fit), "3 -> 2")

  # With no correction, step 3 believes the assignments, and the saturated
  # model reproduces the cross-table of the modal classes.
  naive <- link_models(list(a, b), correction = "none")
  tab <- prop.table(table(fit$modal[, 1], fit$modal[, 2]), 1)
  expect_equal(unname(naive$transitions[[1]]), unname(unclass(tab)),
               tolerance = 1e-5)

  # A covariate adds one slope per initial logit and one per destination.
  x <- rnorm(nrow(d$X1))
  cov <- link_models(list(a, b), predictors_initial = x,
                     predictors_transition = x, standard_errors = FALSE)
  expect_equal(cov$n_parameters, 5L + 2L + 1L)
  # A bare vector is named after the variable passed, not the argument.
  expect_true(any(grepl("\\bx\\b", names(cov$coefficients))))
  expect_false(any(grepl("predictors_", names(cov$coefficients))))
})

test_that("the corrected standard errors add each model's step-1 uncertainty", {
  d <- .link_sim()
  a <- suppressMessages(fit_mixture(d$X1, n_classes = 3, measurement = "binary",
                                    n_init = 5, random_state = 1))
  b <- suppressMessages(fit_mixture(d$X2, n_classes = 2,
                                    measurement = "continuous",
                                    n_init = 5, random_state = 1))
  fc <- link_models(list(a, b), random_state = 1)
  fh <- link_models(list(a, b), random_state = 1, se = "hessian")
  expect_equal(fc$coefficients, fh$coefficients)
  # The step-1 term is a covariance: positive semi-definite and not zero.
  ev <- eigen(fc$vcov - fh$vcov, symmetric = TRUE)$values
  expect_gt(max(ev), 1e-6)
  expect_gt(min(ev), -1e-8)
  expect_true(all(fc$se >= fh$se))
  expect_match(fc$se_method, "corrected")
  expect_null(fc$score_with)
  # Without an error table there is nothing to correct.
  fn <- link_models(list(a, b), correction = "none", random_state = 1)
  expect_match(fn$se_method, "known")
})

test_that("link_models() refuses models fitted on different cases", {
  d <- .link_sim(n = 200)
  a <- suppressMessages(fit_mixture(d$X1, n_classes = 2, measurement = "binary",
                                    n_init = 2, random_state = 1))
  b <- suppressMessages(fit_mixture(d$X2[1:150, ], n_classes = 2,
                                    measurement = "continuous",
                                    n_init = 2, random_state = 1))
  expect_error(link_models(list(a, b)), "same cases")
  expect_error(link_models(a), "at least two")
})

# Shared fixture: a binary 3-class and a continuous 2-class model, with or
# without a survey design (weights, strata, clusters).
.link_fit_pair <- function(n = 600, seed = 11, design = FALSE) {
  d <- .link_sim(n, seed)
  colnames(d$X1) <- paste0("a", 1:6); colnames(d$X2) <- paste0("b", 1:4)
  set.seed(seed + 1)
  st <- rep(1:3, length.out = n); cl <- (st - 1) * 20 + sample(1:20, n, TRUE)
  w  <- exp(rnorm(n, 0, 0.3))
  extra <- if (design) list(weights = w, strata = st, cluster = cl) else list()
  a <- suppressMessages(do.call(fit_mixture, c(list(d$X1, n_classes = 3,
         measurement = "binary", n_init = 5, random_state = 1), extra)))
  b <- suppressMessages(do.call(fit_mixture, c(list(d$X2, n_classes = 2,
         measurement = "continuous", n_init = 5, random_state = 1), extra)))
  list(a = a, b = b, d = d, st = st, cl = cl, w = w)
}

test_that("the closed-form step-3 scores equal central differences", {
  set.seed(3)
  K <- c(3L, 2L, 3L); n <- 40
  W <- cbind(sample(3, n, TRUE), sample(2, n, TRUE), sample(3, n, TRUE))
  D <- lapply(K, function(k) { m <- matrix(runif(k * k), k) + diag(3, k); t(t(m) / colSums(m)) })
  Zd <- matrix(rnorm(n)); Zt <- matrix(rnorm(2 * n), n)
  for (free in c(TRUE, FALSE)) {
    ev  <- .link_eval(K, D, W, Zd, Zt, free = free)
    par <- rnorm(ev$npar, 0, 0.5)
    G   <- ev$scores(par)
    Gfd <- vapply(seq_len(ev$npar), function(j) {
      e <- replace(numeric(ev$npar), j, 1e-6)
      (ev$ll_pattern(par + e) - ev$ll_pattern(par - e)) / 2e-6
    }, numeric(n))
    expect_equal(G, Gfd, tolerance = 1e-6)
  }
})

test_that("a survey design is inherited from the models and gives a sandwich", {
  f  <- .link_fit_pair(design = TRUE)
  li <- link_models(list(f$a, f$b), random_state = 1)
  lx <- link_models(list(f$a, f$b), weights = f$w, strata = f$st,
                    cluster = f$cl, random_state = 1)
  expect_true(li$has_survey_design)
  expect_equal(li$weight_type, "sampling")
  expect_equal(li$vcov, lx$vcov, tolerance = 1e-6)
  expect_match(li$se_method, "survey-linearized")
  # The known-error sandwich is the inverse information around the
  # PSU-aggregated meat of the case scores.
  lh <- link_models(list(f$a, f$b), se = "hessian", random_state = 1)
  S  <- lh$weights * lh$scores$G[lh$scores$grp, , drop = FALSE]
  Bi <- solve(-lh$hessian)
  expect_equal(unname(lh$vcov),
               unname(Bi %*% compute_survey_B(S, lh$strata, lh$cluster) %*% Bi),
               tolerance = 1e-8)
  # The step-1 term is a covariance under the design too.
  ev <- eigen(li$vcov - lh$vcov, symmetric = TRUE)$values
  expect_gt(max(ev), 1e-8)
  expect_gt(min(ev), -1e-8)
  expect_output(print(li), "survey design")
  # Models fitted under different designs cannot share one step 3.
  g <- .link_fit_pair(design = FALSE)
  expect_error(link_models(list(f$a, g$b)), "different weights or survey designs")
})

test_that("association = 'none' nests in 'free' and lr_test() compares them", {
  f  <- .link_fit_pair()
  fr <- link_models(list(f$a, f$b), random_state = 1)
  no <- link_models(list(f$a, f$b), association = "none", random_state = 1)
  expect_equal(no$n_parameters, fr$n_parameters - 2L)
  expect_false(any(grepl("~ Time 1 Class", names(no$coefficients))))
  # No association: every row of the transition table is the same.
  tr <- no$transitions[[1]]
  expect_equal(unname(tr[1, ]), unname(tr[3, ]), tolerance = 1e-8)
  expect_output(print(no), "No association")
  lr <- lr_test(no, fr)
  expect_equal(lr$df, 2L)
  expect_equal(lr$statistic, -2 * (no$loglik - fr$loglik))
  expect_false(lr$scaled)
  expect_error(lr_test(no, f$a), "link_models() fit and the other is not",
               fixed = TRUE)
  other <- link_models(list(f$a, f$b), weights = rep(1:2, length.out = 600))
  expect_error(lr_test(no, other), "different step-1 results")
  # Under a design the difference is scaled, from the step-3 pieces.
  g  <- .link_fit_pair(design = TRUE)
  gs <- lr_test(link_models(list(g$a, g$b), association = "none", se = "hessian"),
                link_models(list(g$a, g$b), se = "hessian"))
  expect_true(gs$scaled)
  expect_true(is.finite(gs$scaling_factor))
})

test_that("predict() classifies new cases through the link", {
  f  <- .link_fit_pair()
  x  <- rnorm(600)
  fit <- link_models(list(early = f$a, late = f$b), predictors_transition = x,
                     random_state = 1)
  p  <- predict(fit, list(f$d$X1, f$d$X2), predictors_transition = x,
                type = "posterior")
  expect_equal(p$early, fit$posterior$early, tolerance = 1e-10)
  expect_equal(p$late, fit$posterior$late, tolerance = 1e-10)
  # Named elements are matched to the occasions.
  q <- predict(fit, list(late = f$d$X2, early = f$d$X1),
               predictors_transition = x, type = "both")
  expect_named(q, c("early", "late"))
  expect_equal(q$late$class, max.col(fit$posterior$late, "first"))
  # A case no model can classify gets NA at every occasion.
  X1m <- f$d$X1; X1m[3, ] <- NA
  m <- predict(fit, list(X1m, f$d$X2), predictors_transition = x)
  expect_true(is.na(m$early[3]) && is.na(m$late[3]) && !anyNA(m$early[-3]))
  expect_error(predict(fit, list(f$d$X1, f$d$X2)), "predictors_transition")
  expect_error(predict(fit), "newdata")
  expect_error(predict(fit, list(f$d$X1)), "one element per linked model")
})

test_that("report_methods() describes a link", {
  f   <- .link_fit_pair()
  fit <- link_models(list(early = f$a, late = f$b), random_state = 1)
  r   <- report_methods(fit)
  expect_s3_class(r, "methods_report")
  txt <- paste(r, collapse = " ")
  expect_match(txt, "three-step")
  expect_match(txt, "3-class latent class model")
  expect_match(txt, "Bakk, Oberski")
  expect_match(txt, "link_models(", fixed = TRUE)
  expect_true(any(grepl("Vermunt, J. K. (2010)", attr(r, "references"),
                        fixed = TRUE)))
  rn <- paste(report_methods(link_models(list(f$a, f$b), correction = "none",
                                         association = "none")), collapse = " ")
  expect_match(rn, "no correction")
  expect_match(rn, "independent")
})
