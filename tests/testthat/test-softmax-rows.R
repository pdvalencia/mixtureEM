test_that("softmax_rows() needs no row-maximum shift inside its clamp", {
  # The textbook softmax subtracts each row's maximum before exponentiating so
  # that exp() cannot overflow. softmax_rows() clamps its logits to +-50
  # first, where exp() is finite and nonzero, and skips the shift. The two
  # are the same function, so they agree to the rounding of the arithmetic.
  shifted <- function(L, clamp = 50) {
    L <- pmax(pmin(L, clamp), -clamp)
    e <- exp(L - apply(L, 1, max))
    e / rowSums(e)
  }
  set.seed(11)
  for (K in c(2, 3, 5, 20)) {
    L <- matrix(rnorm(400 * K, sd = 8), 400, K)
    L[1, ] <- 50; L[2, ] <- -50                     # every cell at the clamp
    L[3, ] <- c(80, rep(-80, K - 1))                # past it, both ways
    P <- softmax_rows(L)
    expect_equal(P, shifted(L), tolerance = 1e-14)
    expect_equal(rowSums(P), rep(1, 400), tolerance = 1e-14)
    # The floor the LTA tables used to apply never binds: the smallest
    # probability the clamp allows is exp(-100) / K.
    expect_gt(min(P), 1e-300)
  }
  # A missing logit gives a missing row, as before.
  L <- matrix(c(1, NA, 0, 2, 3, 1), 2, 3)
  expect_true(all(is.na(softmax_rows(L)[2, ])))
  expect_equal(softmax_rows(L)[1, ], shifted(L[1, , drop = FALSE])[1, ],
               tolerance = 1e-14)
})
