# `constraints` on a multiple-group fit (R/group_constraints.R), the `mirror`
# relation (R/constraints.R) and fixed class sizes per group
# (R/group_prevalence.R).

.gc_data <- function(seed = 11, n = 600, miss = 0.05) {
  set.seed(seed)
  J <- 4L
  grp <- factor(sample(c("A", "B"), n, replace = TRUE))
  P <- list(A = rbind(c(.9, .85, .8, .2), c(.1, .2, .15, .7)),
            B = rbind(c(.8, .8, .75, .3), c(.15, .1, .2, .8)))
  prev <- list(A = c(.6, .4), B = c(.35, .65))
  X <- t(vapply(seq_len(n), function(i) {
    g <- as.character(grp[i])
    k <- sample(2L, 1L, prob = prev[[g]])
    rbinom(J, 1, P[[g]][k, ])
  }, numeric(J)))
  X[matrix(runif(length(X)) < miss, n)] <- NA
  colnames(X) <- paste0("y", seq_len(J))
  list(X = X, grp = grp)
}

# A one-cell label restricts nothing, so it puts a fit on the padded route
# without changing the model.
.gc_noop <- data.frame(parameter = "probability", item = "y4", class = 1,
                       group = "A", label = "free", stringsAsFactors = FALSE)

.gc_align <- function(f) {
  me <- measurement_estimates(f, se = "hessian")
  me <- me[me$parameter == "probability", ]
  # Class 1 is the one answering y1 more often in group A.
  a <- me$estimate[me$block == "G1" & me$item == "y1"]
  if (a[1] < a[2]) me$class <- 3L - me$class
  me[order(me$block, me$item, me$class), "estimate"]
}

test_that("the padded route is the configural model, priors on and with gaps", {
  d <- .gc_data()
  fb <- fit_mixture(d$X, n_classes = 2, measurement = "binary", group = d$grp,
                    n_steps = 1, n_init = 10, random_state = 3)
  fc <- fit_mixture(d$X, n_classes = 2, measurement = "binary", group = d$grp,
                    constraints = .gc_noop, n_steps = 1, n_init = 10,
                    random_state = 3)
  expect_equal(fc$metrics$ll, fb$metrics$ll, tolerance = 1e-7)
  expect_equal(fc$metrics$n_params, fb$metrics$n_params)
  expect_equal(.gc_align(fc), .gc_align(fb), tolerance = 1e-5)
  af <- absolute_fit(fc)
  expect_equal(af$df, absolute_fit(fb)$df)
  expect_equal(af$g2, absolute_fit(fb)$g2, tolerance = 1e-5)
})

test_that("held-equal items on the padded route equal the group engine's", {
  d <- .gc_data()
  fb <- fit_mixture(d$X, n_classes = 2, measurement = "binary", group = d$grp,
                    group_invariant_items = c("y1", "y2"), n_steps = 1,
                    n_init = 10, random_state = 3)
  fc <- fit_mixture(d$X, n_classes = 2, measurement = "binary", group = d$grp,
                    group_invariant_items = c("y1", "y2"),
                    constraints = .gc_noop, n_steps = 1, n_init = 10,
                    random_state = 3)
  expect_equal(fc$metrics$ll, fb$metrics$ll, tolerance = 1e-7)
  expect_equal(fc$metrics$n_params, fb$metrics$n_params)
})

test_that("a row with group NA reaches every group, and a label then ties them", {
  d <- .gc_data(miss = 0)
  tab <- data.frame(parameter = "probability", item = "y1", class = 1,
                    group = NA, label = "same", stringsAsFactors = FALSE)
  f <- fit_mixture(d$X, n_classes = 2, measurement = "binary", group = d$grp,
                   constraints = tab, n_steps = 1, n_init = 5, random_state = 1)
  me <- measurement_estimates(f, se = "hessian")
  v <- me$estimate[me$item == "y1" & me$class == 1]
  expect_equal(v[1], v[2])
  expect_identical(sort(unique(me$block)), c("G1", "G2"))
  # 2 groups x (8 item cells) + 2 x 1 class logit, minus the one tie.
  expect_equal(f$metrics$n_params, 2 * 8 + 2 - 1)
})

test_that("a mirror holds one cell at 1 minus its label's value, and the fit is stationary", {
  d <- .gc_data(miss = 0)
  tab <- data.frame(parameter = "probability", item = c("y1", "y1"),
                    class = c(1, 2), group = NA, label = "e",
                    mirror = c(FALSE, TRUE), stringsAsFactors = FALSE)
  plain <- list(categorical = 0, latent = 0)
  f <- fit_mixture(d$X, n_classes = 2, measurement = "binary", group = d$grp,
                   constraints = tab, bayes_constants = plain, n_steps = 1,
                   n_init = 10, random_state = 2)
  me <- measurement_estimates(f, se = "hessian")
  p1 <- me[me$item == "y1" & me$class == 1, ]
  p2 <- me[me$item == "y1" & me$class == 2, ]
  expect_equal(p2$estimate, 1 - p1$estimate)
  expect_equal(p2$se, p1$se)
  expect_true(all(p2$constrained == "1 - e"))
  # One coordinate for the four cells.
  expect_equal(f$metrics$n_params, 2 * 8 + 2 - 3)
  # Moving the shared value off the estimate lowers the likelihood both ways.
  ll_at <- function(dl) {
    s <- f
    P <- s$mm$parameters$pis
    g <- s$mm$constraints$grids$pis
    th <- qlogis(P[1, 1]) + dl
    P[!is.na(g$tie) & g$sign > 0] <- plogis(th)
    P[!is.na(g$tie) & g$sign < 0] <- 1 - plogis(th)
    s$mm$parameters$pis <- P
    lp <- log_likelihood(s$mm, s$data)
    lw <- log_likelihood(s$sm, s$Y)
    sum(apply(lp + lw, 1, function(r) max(r) + log(sum(exp(r - max(r))))))
  }
  base <- ll_at(0)
  expect_lt(ll_at(1e-3), base)
  expect_lt(ll_at(-1e-3), base)
})

test_that("a class's size fixed at zero in one group stays at zero", {
  d <- .gc_data(miss = 0)
  tab <- data.frame(parameter = c("prevalence", "probability"),
                    item = c(NA, "y1"), class = c(2, 2), group = c("B", NA),
                    value = c(0, NA), label = c(NA, "c2"),
                    stringsAsFactors = FALSE)
  # Class 2's items are tied across groups, so group B's copy needs no data.
  tab <- rbind(tab, data.frame(parameter = "probability", item = c("y2", "y3", "y4"),
                               class = 2, group = NA, value = NA,
                               label = c("c2b", "c2c", "c2d")))
  f <- fit_mixture(d$X, n_classes = 2, measurement = "binary", group = d$grp,
                   constraints = tab, n_steps = 1, n_init = 5, random_state = 1)
  gm <- f$sm$parameters$gamma
  expect_equal(gm[2, 2], 0)
  expect_equal(sum(exp(f$log_resp)[d$grp == "B", 2]), 0, tolerance = 1e-10)
  # Items: 2 groups x 8 cells, minus 4 cross-group ties; sizes: group A 1, B 0.
  expect_equal(f$metrics$n_params, 16 - 4 + 1)
})

test_that("the table's group rules are refused with a reason", {
  d <- .gc_data(miss = 0)
  fit <- function(tab, ...) fit_mixture(d$X, n_classes = 2, measurement = "binary",
                                        group = d$grp, constraints = tab,
                                        n_steps = 1, n_init = 2, ...)
  row <- function(...) data.frame(parameter = "probability", item = "y1",
                                  class = 1, stringsAsFactors = FALSE, ...)
  expect_error(fit(row(group = "C", value = 0.5)), "names the group \"C\"")
  expect_error(fit(row(group = "A", value = 0.5), group_invariant_items = "y1"),
               "give it `group = NA`")
  expect_error(fit(row(group = "A", value = 0.5), group_effects = "prevalence"),
               "names no `group`")
  expect_error(fit(row(label = "a", mirror = TRUE)), "only mirrored rows")
  expect_error(fit(data.frame(parameter = "prevalence", item = NA, class = 1,
                              group = "A", value = 0.2),
                   group_effects = "measurement"), "differ by group")
  expect_error(fit_mixture(d$X, n_classes = 2, measurement = "binary",
                           constraints = data.frame(parameter = "prevalence",
                                                    item = NA, class = 1,
                                                    value = 0.2)),
               "multiple-group fit")
})

test_that("a fixed class size keeps its class number when nothing else is constrained", {
  set.seed(4)
  n <- 800
  g <- factor(sample(c("A", "B"), n, TRUE))
  k <- ifelse(g == "A", sample(1:3, n, TRUE, c(.2, .3, .5)),
              sample(1:2, n, TRUE, c(.4, .6)))
  P <- rbind(rep(.9, 5), rep(.1, 5), c(.9, .9, .1, .1, .1))
  X <- t(sapply(k, function(z) rbinom(5, 1, P[z, ])))
  colnames(X) <- paste0("y", 1:5)
  tab <- data.frame(parameter = "prevalence", item = NA, class = 1,
                    group = "B", value = 0)
  f <- fit_mixture(X, n_classes = 3, measurement = "binary", group = g,
                   constraints = tab, n_steps = 1, n_init = 5, random_state = 1)
  expect_equal(f$sm$parameters$gamma[2, 1], 0)
  expect_equal(f$metrics$n_params, 30 + 2 + 1)
})
