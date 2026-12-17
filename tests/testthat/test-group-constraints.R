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
  # Class 1 is the one answering y1 more often, in each group: nothing ties
  # the groups' classes together, so their numbering across groups is free.
  for (b in unique(me$block)) {
    a <- me$estimate[me$block == b & me$item == "y1"]
    if (a[1] < a[2]) me$class[me$block == b] <- 3L - me$class[me$block == b]
  }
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

test_that("a table that ties nothing across groups reaches the groups' own maxima", {
  # Dayton and Macready's (2002) M_1G on the three versions: seven scale
  # classes with an intrusion and an omission error per version, and an
  # unscalable class. Nothing is shared across versions, so the maximum is
  # the versions' own maxima side by side, which the per-group warm start
  # supplies; random starts alone needed hundreds to find it.
  data(stouffer_toby)
  pats <- c("0000", "0001", "0011", "0101", "0111", "1101", "1111")
  lv <- levels(factor(stouffer_toby$version))
  rows <- list()
  for (g in lv) for (k in seq_along(pats)) {
    bits <- as.integer(strsplit(pats[k], "")[[1]])
    rows[[length(rows) + 1]] <- data.frame(
      parameter = "probability", item = c("A", "B", "C", "D"), class = k,
      group = g, label = paste0(ifelse(bits == 1, "o_", "i_"), g))
  }
  tab <- do.call(rbind, rows)
  plain <- list(categorical = 0, latent = 0)
  X <- stouffer_toby[c("A", "B", "C", "D")]
  f <- suppressWarnings(fit_mixture(X, n_classes = 8, measurement = "binary",
                                    group = stouffer_toby$version,
                                    constraints = tab, bayes_constants = plain,
                                    n_steps = 1, n_init = 20, random_state = 1,
                                    n_cores = 1, verbose = FALSE))
  own <- vapply(lv, function(g) {
    on <- stouffer_toby$version == g
    sub <- tab[tab$group == g, setdiff(names(tab), "group")]
    suppressWarnings(fit_mixture(X[on, ], n_classes = 8,
                                 measurement = "binary", constraints = sub,
                                 bayes_constants = plain, n_init = 20,
                                 random_state = 1, n_cores = 1,
                                 verbose = FALSE))$metrics$ll
  }, numeric(1))
  expect_equal(f$metrics$ll, sum(own), tolerance = 1e-6)
  af <- suppressMessages(absolute_fit(f))
  expect_equal(af$df, 6)
  expect_lt(abs(af$g2 - 3.132), 1.5e-3)
})

test_that("continuous items take the table with `group`", {
  set.seed(5); n <- 600
  g <- factor(sample(c("A", "B"), n, TRUE)); k <- rbinom(n, 1, .5) + 1
  X <- rbind(c(0, 0, 0), c(2, 1.5, 2))[k, ] + matrix(rnorm(3 * n), n) +
    (g == "B") * 0.3
  X[sample(length(X), 40)] <- NA
  colnames(X) <- paste0("y", 1:3)
  fit <- function(tab) suppressMessages(fit_mixture(X, 2, "continuous",
    group = g, n_steps = 1, variances_equal = FALSE, constraints = tab,
    n_init = 10, random_state = 1, n_cores = 1))
  # A one-cell label: the padded route and the multiple-group engine are one
  # model and one objective.
  noop <- data.frame(parameter = "mean", item = "y3", class = 1, group = "A",
                     label = "free")
  expect_equal(as.numeric(logLik(fit(noop))), as.numeric(logLik(fit(NULL))),
               tolerance = 1e-8)
  tab <- data.frame(parameter = c("mean", "mean", "variance"),
                    item = c("y1", "y1", "y2"), class = c(1, 1, 2),
                    group = c("A", "B", "B"), value = c(NA, NA, 1),
                    label = c("m", "m", NA))
  f <- fit(tab)
  e <- measurement_estimates(f)
  m1 <- e[e$parameter == "mean" & e$item == "y1" & e$class == 1, ]
  expect_equal(m1$estimate[1], m1$estimate[2])
  v <- e[e$parameter == "variance" & e$item == "y2" & e$class == 2 & e$block == "G2", ]
  expect_identical(v$estimate, 1)
  expect_identical(attr(logLik(f), "df"), attr(logLik(fit(noop)), "df") - 2L)
})

test_that("Poisson count items take the table with `group`", {
  set.seed(7); n <- 600
  g <- factor(sample(c("A", "B"), n, TRUE)); k <- rbinom(n, 1, .5) + 1
  X <- sapply(1:3, function(j) rpois(n, rbind(c(.5, 1, 2), c(3, 4, .5))[k, j] *
                                       ifelse(g == "B", 1.2, 1)))
  X[sample(length(X), 30)] <- NA
  colnames(X) <- paste0("c", 1:3)
  fit <- function(tab) suppressMessages(fit_mixture(X, 2, "count",
    group = g, n_steps = 1, constraints = tab, n_init = 10, random_state = 1,
    n_cores = 1))
  # A one-cell label: the padded route and the multiple-group engine are one
  # model and one objective, default priors on and with gaps.
  noop <- data.frame(parameter = "rate", item = "c3", class = 1, group = "A",
                     label = "free")
  expect_equal(as.numeric(logLik(fit(noop))), as.numeric(logLik(fit(NULL))),
               tolerance = 1e-8)
  tab <- data.frame(parameter = "rate", item = c("c1", "c1", "c2"),
                    class = c(1, 1, 2), group = c("A", "B", "B"),
                    value = c(NA, NA, 4), label = c("r", "r", NA))
  f <- fit(tab)
  e <- measurement_estimates(f)
  r1 <- e[e$parameter == "rate" & e$item == "c1" & e$class == 1, ]
  expect_equal(r1$estimate[1], r1$estimate[2])
  r2 <- e[e$parameter == "rate" & e$item == "c2" & e$class == 2 & e$block == "G2", ]
  expect_identical(r2$estimate, 4)
  expect_identical(attr(logLik(f), "df"), attr(logLik(fit(noop)), "df") - 2L)
})

test_that("negative binomial items take the table with `group`, one overdispersion per group", {
  set.seed(8); n <- 600
  g <- factor(sample(c("A", "B"), n, TRUE)); k <- rbinom(n, 1, .5) + 1
  X <- sapply(1:3, function(j) rnbinom(n, size = 2,
    mu = rbind(c(.5, 1, 2), c(3, 4, .5))[k, j] * ifelse(g == "B", 1.2, 1)))
  X[sample(length(X), 30)] <- NA
  colnames(X) <- paste0("c", 1:3)
  fit <- function(tab) suppressMessages(fit_mixture(X, 2, "negbin",
    group = g, n_steps = 1, constraints = tab, n_init = 10, random_state = 1,
    n_cores = 1))
  noop <- data.frame(parameter = "rate", item = "c3", class = 1, group = "A",
                     label = "free")
  f0 <- fit(noop)
  f1 <- fit(NULL)
  # The same model as the multiple-group engine's, and both routes are
  # finished to the same maximum.
  expect_lt(abs(as.numeric(logLik(f0)) - as.numeric(logLik(f1))), 1e-6)
  # Three items' overdispersion in each of the two groups.
  expect_identical(attr(logLik(f0), "df"), attr(logLik(f1), "df"))
  # The engine's estimates and standard errors are the padded route's; the
  # two may number a group's classes differently, so rows are matched by
  # value within each group, item and parameter.
  srt <- function(e) e[order(e$block, e$parameter, e$item, round(e$estimate, 4)),
                       c("block", "parameter", "item", "estimate", "se")]
  e0 <- srt(measurement_estimates(f0)); e1 <- srt(measurement_estimates(f1))
  expect_equal(e1$estimate, e0$estimate, tolerance = 1e-4)
  expect_equal(e1$se, e0$se, tolerance = 1e-3)
  expect_true(all(is.finite(e1$se)))
  tab <- data.frame(parameter = "rate", item = c("c1", "c1"), class = 2,
                    group = c("A", "B"), label = "r")
  e <- measurement_estimates(fit(tab))
  r <- e[e$parameter == "rate" & e$item == "c1" & e$class == 2, ]
  expect_equal(r$estimate[1], r$estimate[2])
})

test_that("step 3 on a constrained group step 1 carries its uncertainty", {
  set.seed(7); n <- 600
  g <- factor(sample(c("A", "B"), n, TRUE)); k <- rbinom(n, 1, .5) + 1
  X <- sapply(1:3, function(j) rpois(n, rbind(c(.5, 1, 2), c(3, 4, .5))[k, j] *
                                       ifelse(g == "B", 1.2, 1)))
  X[sample(length(X), 30)] <- NA
  colnames(X) <- paste0("c", 1:3)
  tab <- data.frame(parameter = "rate", item = c("c1", "c1", "c2"),
                    class = c(1, 1, 2), group = c("A", "B", "B"),
                    value = c(NA, NA, 4), label = c("r", "r", NA))
  fit <- suppressMessages(fit_mixture(X, 2, "count", group = g, constraints = tab,
    n_init = 10, random_state = 1, n_cores = 1,
    bayes_constants = list(latent = 0, categorical = 0, poisson = 0, variances = 0)))
  x <- rnorm(n) + (k == 2)
  # Class sizes per group are step 1's class regression on the group; the
  # packing counts them with the rates, and the step-1 term is J Sigma1 J'.
  chk <- .step1_term_fd(fit, x)
  expect_identical(chk$n_par, as.integer(attr(logLik(fit), "df")))
  expect_lt(abs(chk$round_trip), 1e-8)
  expect_gt(chk$size, 1e-5)
  expect_lt(chk$gap, 1e-6 + 1e-4 * chk$size)
  z <- rnorm(n, ifelse(k == 2, 1, 0))
  for (cr in c("BCH", "ML")) {
    o <- suppressWarnings(suppressMessages(add_outcome(fit, z, correction = cr)))
    expect_true(all(is.finite(o$sm$models$distal$parameters$ses)))
  }
  two <- suppressMessages(add_covariates(fit, x, n_steps = 2))
  expect_true(all(is.finite(two$sm$parameters$V_robust)))
})

test_that("threshold items with groups: the step-one curvature at the maximum equals the differenced route", {
  # Ordered items with 10% of answers missing, a threshold tied across the
  # groups, one held equal across items and one fixed. The curvature taken at
  # the maximum in the finish's packing and carried over by the Jacobian
  # (.step1_hessian_at_stationary()) is the curvature differenced from the
  # gradient in the step-one packing.
  set.seed(52)
  n   <- 600
  g   <- sample(2, n, TRUE)
  k   <- vapply(g, function(gg) sample(2, 1, prob = if (gg == 1) c(.55, .45) else c(.45, .55)), 1L)
  tau <- list(rbind(c(-1, 0, 1), c(-1.5, -.5, .5), c(-.5, .5, 1.5), c(-1, 0, 1.2)),
              rbind(c(.5, 1.5, 2.5), c(0, 1, 2), c(-.5, .5, 2.5), c(.8, 1.6, 2.4)))
  X <- sapply(1:4, function(j) vapply(seq_len(n), function(i) {
    cp <- plogis(tau[[k[i]]][j, ] + c(0, .3)[g[i]])
    sample(4, 1, prob = diff(c(0, cp, 1)))
  }, 1L))
  X[matrix(runif(n * 4) < .1, n)] <- NA
  colnames(X) <- paste0("u", 1:4)
  g <- factor(g)
  tab <- data.frame(parameter = "threshold", item = c("u1", "u1", "u2", "u3"),
                    category = c(1, 1, 2, 3), class = c(1, 1, 2, 1),
                    group = c("1", "2", NA, "2"), value = c(NA, NA, NA, 1),
                    label = c("t", "t", "s", NA))
  ns  <- asNamespace("mixtureEM")
  got <- NULL
  orig <- ns$.step1_grad_hessian
  fit <- with_mocked_bindings(
    .step1_grad_hessian = function(model_state, X, par, Xh, wh, prior_on, obj) {
      H <- orig(model_state, X, par, Xh, wh, prior_on, obj)
      got <<- list(ms = model_state, par = par, Xh = Xh, wh = wh, H = H); H },
    suppressWarnings(suppressMessages(fit_mixture(
      X, 2, "categorical", group = g, constraints = tab, n_init = 4,
      random_state = 2, bayes_constants = list(latent = 0, categorical = 0)))),
    .env = ns)
  expect_false(is.null(got$H))
  ms <- got$ms; Yh <- ms$step1_Y
  sync <- function(st) { st$sm <- st$step1_sm; st }
  ms$sm <- NULL; ms$frozen <- NULL
  ms  <- sync(.step1_unpack(ms, got$par))
  lay <- .qn_mixture_layout(ms, Yh)
  q_of <- function(v) .qn_mixture_layout(sync(.step1_unpack(ms, v)), Yh)$par
  p  <- length(got$par)
  J0 <- vapply(seq_len(p), function(j) {
    h <- 1e-6 * max(1, abs(got$par[j])); a <- b <- got$par
    a[j] <- a[j] + h; b[j] <- b[j] - h
    (q_of(a) - q_of(b)) / (2 * h)
  }, numeric(length(lay$par)))
  Hs <- .step1_hessian_at_stationary(ms, lay, got$Xh, got$wh, FALSE, NULL, J0, p, Yh)
  expect_false(is.null(Hs))
  expect_lt(max(abs(Hs - got$H)) / max(abs(got$H)), 1e-5)
})


test_that("rows naming groups: the search tries other class orders within groups, and says when they differ", {
  # Poisson items, three classes in three groups. The tie of y3 and y4 in
  # class 3 of group 2 suits another class of that group better, and the tie
  # of y1 across the groups' class 2 then prefers other orders in groups 1
  # and 3: the best maximum (-9582.7556, which a 1000-start search reaches)
  # has its classes ordered differently by group, 5.7 units above the
  # maximum whose classes line up.
  set.seed(13)
  n <- 1500; K <- 3; G <- 3
  R <- rbind(c(.3, .5, 1, .4), c(2, 2.5, .6, 3), c(4, .5, 3, 1.2))
  g <- sample(G, n, TRUE)
  pk <- c(.45, .35, .2)
  k <- vapply(g, function(gg) sample(K, 1, prob = pk[c(gg:K, seq_len(gg - 1))][seq_len(K)]), 1L)
  X <- sapply(1:4, function(j) rpois(n, R[k, j] * c(1, 1.2, .85)[g]))
  colnames(X) <- paste0("y", 1:4)
  tab <- data.frame(parameter = "rate", item = c("y1", "y1", "y1", "y3", "y4", "y2"),
                    class = c(2, 2, 2, 3, 3, 1), group = c("1", "2", "3", "2", "2", "3"),
                    value = c(NA, NA, NA, NA, NA, .5),
                    label = c("r1", "r1", "r1", "r2", "r2", NA))
  f <- suppressWarnings(suppressMessages(fit_mixture(X, K, "count",
    group = factor(g), n_steps = 1, constraints = tab, n_init = 5,
    random_state = 1, n_cores = 1,
    bayes_constants = list(latent = 0, categorical = 0, poisson = 0, variances = 0))))
  expect_lt(abs(as.numeric(logLik(f)) + 9582.7556), 1e-3)
  ord <- mixtureEM:::.group_class_order(f)
  expect_false(is.null(ord))
  expect_output(print(f), "class numbers do not name the same class")

  # Every order up to four classes, every exchange of two beyond.
  expect_length(mixtureEM:::.group_cons_orders(3), 5L)
  expect_length(mixtureEM:::.group_cons_orders(4), 23L)
  expect_length(mixtureEM:::.group_cons_orders(5), 10L)
})
