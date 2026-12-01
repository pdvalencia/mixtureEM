# R cuts a condition message at getOption("warning.length"), 1000 bytes by
# default, and RStudio shows the cut text, so a warning whose remedy comes last
# loses it. The variance warnings of growth and factor mixture fits name what
# happened and the remedy and leave the explanation to ?variance_warnings;
# these pin them short at their longest inputs.

long_lines <- function(n) sprintf(
  "class %d is closing along ANX@T5 - 0.82 DEP@T5 + 0.31 HOS@T5 - 0.27 ANX@T4, where its spread is 0.01%% of the data's, and had not converged",
  seq_len(n))

test_that("the collapsed-class warning stays short at its longest", {
  for (all in c(FALSE, TRUE)) {
    m <- .gmm_boundary_message(long_lines(6), NULL, all_degenerate = all)
    expect_lte(nchar(m, "bytes"), 400)
    expect_match(m, "and 5 more in fit$growth$boundary", fixed = TRUE)
    expect_match(m, "?variance_warnings", fixed = TRUE)
  }
  m <- .gmm_boundary_message("class 1 sits on a single value of ANX@T5 (100% of the class at 1)",
                             list(psi_equal = FALSE, theta_equal = FALSE),
                             all_degenerate = TRUE)
  expect_lte(nchar(m, "bytes"), 300)
  expect_match(m, "^Class 1 sits")
  expect_match(m, "n_init", fixed = TRUE)
  expect_match(m, "psi = \"equal\"", fixed = TRUE)
})

test_that("the residual-variance and covariance warnings stay short at their longest", {
  cols <- sprintf("a_long_outcome_name_%02d@T%d in class %d", 1:12, 1:12, 1:12)
  for (items in c(FALSE, TRUE)) {
    m <- .sn_theta_negative_message(cols, -seq(0.001, 0.012, by = 0.001), items)
    expect_lte(nchar(m, "bytes"), 450)
    expect_match(m, "value = 0", fixed = TRUE)
    expect_match(m, "and 10 more", fixed = TRUE)
  }
  m <- .sn_theta_negative_message("ANX@T5", -0.007)
  expect_lte(nchar(m, "bytes"), 350)
  mm <- structured_normal_model(4, .lcga_design(0:4, 1), psi = "variances")
  mm$parameters$psi <- rep(list(diag(c(0.5, -0.0123))), 4)
  m <- .gmm_inadmissible_message(
    c(sprintf("in class %d the linear variance is -0.0123", 1:4),
      long_lines(4)), mm)
  expect_lte(nchar(m, "bytes"), 600)
  expect_match(m, "random_effects = \"intercept\"", fixed = TRUE)
  m <- .gmm_theta_inadmissible_message(long_lines(5))
  expect_lte(nchar(m, "bytes"), 600)
  expect_match(m, "and 3 more", fixed = TRUE)
})
