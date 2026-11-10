# The occasion marker stripped from wide column names to get the item names
# (.strip_occasion_marker(), R/longitudinal_data.R).

test_that("an occasion marker is stripped only when every item carries it", {
  s <- .strip_occasion_marker
  expect_identical(s(c("drug_t1", "alc_t1"), c("drug_t2", "alc_t2")),
                   c("drug", "alc"))
  expect_identical(s(c("dep.1", "anx.1"), c("dep.2", "anx.2")), c("dep", "anx"))
  # The marker before the item: "t1_i1" is item "i1" at occasion 1, never
  # item "t1" (its trailing "_i1" looks like a marker on its own).
  expect_identical(s(c("t1_i1", "t1_i2", "t1_i3"), c("t2_i1", "t2_i2", "t2_i3")),
                   c("i1", "i2", "i3"))
  expect_identical(s(c("w1.dep", "w1.anx"), c("w2.dep", "w2.anx")), c("dep", "anx"))
  # No separator, or no consistent marker: the names stay whole.
  expect_identical(s(c("u11", "u12"), c("u21", "u22")), c("u11", "u12"))
  expect_identical(s(c("dep_2001", "anx_2001"), c("dep_2002", "anx_2002")),
                   c("dep_2001", "anx_2001"))
  # Without a second occasion to check against, the suffix rule alone.
  expect_identical(s(c("drug_t1", "alc_t1")), c("drug", "alc"))
})

test_that("fit_lta() reads t1_i1 as item i1, so predictors_items can name it", {
  X <- matrix(rbinom(60 * 6, 1, 0.5), 60, 6)
  colnames(X) <- c("t1_i1", "t1_i2", "t1_i3", "t2_i1", "t2_i2", "t2_i3")
  prep <- .prepare_longitudinal(X, times = 2)
  expect_identical(prep$item_names, c("i1", "i2", "i3"))
})
