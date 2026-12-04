# ==============================================================================
# The three published tables in data/: leading_crowd, house_building,
# abortion_attitudes
# ==============================================================================
#
# Each dataset is rebuilt from a printed table (or, for abortion_attitudes,
# from the survey files and checked against the printed table). These tests
# pin the totals and the coding, and refit the two cheapest published models
# with the priors off: Hagenaars (1988), Table 1 (L2 249.50, X2 251.17, df 6)
# and Table 4 (L2 45.37, df 4).

g2_of <- function(d, ll) {
  n <- table(do.call(paste, d))
  2 * (sum(n * log(n / sum(n))) - ll)
}

test_that("the tables have the published totals and coding", {
  expect_identical(dim(leading_crowd), c(3398L, 4L))
  expect_identical(dim(house_building), c(1185L, 4L))
  expect_identical(dim(abortion_attitudes), c(2762L, 4L))
  for (d in list(leading_crowd, house_building))
    expect_true(all(vapply(d, function(v) all(v %in% 0:1), logical(1))))
  expect_identical(as.vector(table(abortion_attitudes$year)), c(1373L, 1389L))
  expect_identical(sort(unique(abortion_attitudes$premarital)), 1:4)
  expect_identical(sort(unique(abortion_attitudes$abortion)), 1:3)
  # two cells of the printed tables: Coleman's "yes" to every item is the
  # printed (1, 2, 1, 2) cell; house building's all-"no" cell is the last
  expect_equal(sum(rowSums(leading_crowd == 1) == 4), 182)
  expect_equal(sum(rowSums(house_building) == 0), 283)
})

test_that("Coleman: one class variable reproduces the published misfit", {
  m <- fit_mixture(leading_crowd, n_classes = 2, measurement = "binary",
                   bayes_constants = list(categorical = 0, latent = 0),
                   n_init = 5, random_state = 1, n_cores = 1, verbose = FALSE,
                   se = "hessian")
  a <- absolute_fit(m)
  expect_lt(abs(a$g2 - 249.50), 0.005)
  expect_lt(abs(a$x2 - 251.17), 0.005)
  expect_equal(a$df, 6)
})

test_that("house building: two class variables reproduce the published fit", {
  h <- fit_joint_classes(house_building[c("open_nov70", "open_dec70")],
                         house_building[c("coins_nov70", "coins_dec70")],
                         bayes_constants = list(categorical = 0), smoothing = 0,
                         n_init = 5, random_state = 1, n_cores = 1,
                         standard_errors = FALSE)
  expect_lt(abs(g2_of(house_building, h$metrics$ll) - 45.37), 0.005)
  expect_equal(16 - 1 - h$n_params, 4)
})

# The three tables from Hagenaars & McCutcheon (2002): stouffer_toby,
# life_satisfaction, abortion_1982. Published fits: Goodman (2002) Table 5a
# (L2 = X2 = 2.72, df 6), Langeheine & van de Pol (2002) Table 3 (L2 414.1,
# df 28, equal response probabilities at every wave), McCutcheon (2002)
# Table 8 (L2 182.13, df 6).

test_that("the 2002 tables have the published totals and coding", {
  expect_identical(dim(stouffer_toby), c(648L, 5L))
  expect_identical(as.vector(table(stouffer_toby$version)), rep(216L, 3))
  expect_identical(dim(life_satisfaction), c(5147L, 6L))
  expect_identical(as.vector(table(life_satisfaction$sex)), c(2426L, 2721L))
  expect_identical(dim(abortion_1982), c(1659L, 4L))
  for (d in list(stouffer_toby[1:4], life_satisfaction[1:5], abortion_1982))
    expect_true(all(vapply(d, function(v) all(v %in% 0:1), logical(1))))
  ego <- stouffer_toby[stouffer_toby$version == "ego", 1:4]
  expect_equal(sum(rowSums(ego) == 0), 42)
  expect_equal(sum(rowSums(life_satisfaction[1:5]) == 5), 1066)
  expect_equal(sum(rowSums(abortion_1982) == 4), 567)
})

test_that("the 2002 tables reproduce a published fit each", {
  plain <- list(categorical = 0, latent = 0)
  fit <- function(X, K, ...) fit_mixture(X, n_classes = K, measurement = "binary",
    bayes_constants = plain, n_init = 5, random_state = 1, n_cores = 1,
    verbose = FALSE, ...)
  a <- absolute_fit(fit(stouffer_toby[stouffer_toby$version == "ego", 1:4], 2))
  expect_lt(abs(a$g2 - 2.72), 0.005)
  expect_lt(abs(a$x2 - 2.72), 0.005)
  expect_equal(a$df, 6)
  waves <- paste0("satisfied_", 1:5)
  tie <- data.frame(parameter = "probability", item = rep(waves, 2),
                    class = rep(1:2, each = 5), label = rep(c("a", "b"), each = 5))
  s <- absolute_fit(fit(life_satisfaction[waves], 2, constraints = tie))
  expect_lt(abs(s$g2 - 414.06), 0.005)
  expect_equal(s$df, 28)
  g <- absolute_fit(fit(abortion_1982, 2))
  expect_lt(abs(g$g2 - 182.13), 0.005)
  expect_equal(g$df, 6)
})

test_that("back_pain and political_action have the published totals and fits", {
  expect_identical(dim(back_pain), c(527L, 5L))
  expect_equal(unname(round(100 * colMeans(back_pain), 1)),
               c(42.1, 38.3, 30.2, 77.6, 71.5))
  expect_identical(dim(political_action), c(1437L, 5L))
  expect_identical(sort(unique(political_action$ideologue)), 0:1)
  for (v in c("responsiveness", "repression", "protest", "participation"))
    expect_identical(sort(unique(political_action[[v]])), 1:3)
  # Formann & Kohlmann (2002), Table 4: three classes L2 14.78 / X2 13.14;
  # three located classes, middle score estimated, 26.94 / 22.37 on 18 df
  plain <- list(categorical = 0, latent = 0)
  b3 <- fit_mixture(back_pain, n_classes = 3, measurement = "binary",
                    bayes_constants = plain, n_init = 10, random_state = 1,
                    n_cores = 1, verbose = FALSE)
  a <- absolute_fit(b3)
  expect_lt(abs(a$g2 - 14.78), 0.005)
  expect_lt(abs(a$x2 - 13.14), 0.005)
  bl <- fit_mixture(back_pain, n_classes = 3, measurement = "binary",
                    located = TRUE, class_scores = "estimated",
                    bayes_constants = plain, n_init = 10, random_state = 1,
                    n_cores = 1, verbose = FALSE)
  a <- absolute_fit(bl)
  expect_lt(abs(a$g2 - 26.94), 0.005)
  expect_lt(abs(a$x2 - 22.37), 0.005)
  expect_equal(a$df, 18)
})
