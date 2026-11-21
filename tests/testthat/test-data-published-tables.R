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
