# ==============================================================================
# S3 Multiparameter Wald Omnibus Test
# ==============================================================================

#' Bootstrap Wald Omnibus Test for a Covariate
#'
#' @description
#' Does this covariate predict class membership at all, judged by the
#' bootstrap? The same joint test as [analytical_wald_test()], with the
#' variance taken from the replicates of [bootstrap_covariates()] instead of
#' a formula: the null hypothesis is that the covariate has no effect on
#' membership in any class relative to the reference class.
#'
#' The bootstrap rests on no large-sample variance approximation and carries
#' the step-1 variability that the analytical estimators approximate (see
#' [covariate_se]), so it is worth the wait in small samples or when classes
#' overlap substantially. Hypotheses other than "this covariate has no
#' effect", such as equal coefficients across classes or any linear
#' constraint, are tested by [wald_test()].
#'
#' @param boot_results A list returned by [bootstrap_covariates()].
#' @param term_name The name of the covariate to test. It is matched as a
#'   regular expression against the coefficient names
#'   (`colnames(boot_results$orig_betas)`), so every column whose name
#'   contains it is tested: `"age"` also picks up `"age_sq"`. Anchor it
#'   (`"^age$"`) to test one column.
#' @param assume_independence If `TRUE` (the default), the statistic uses
#'   only the bootstrap variances, treating the coefficients as uncorrelated.
#'   If `FALSE`, it uses the full bootstrap covariance matrix, which accounts
#'   for their correlation but needs more replications to be stable.
#'
#' @return A single-row data frame with columns `Covariate`, `Wald_Chi2`,
#'   `df`, and `p_value`.
#'
#' @examples
#' \dontrun{
#' set.seed(1)
#' X <- matrix(rbinom(500, 1, 0.5), nrow = 100)
#' Z <- matrix(rnorm(100), nrow = 100)
#' colnames(Z) <- "age"
#' fit <- fit_mixture(X, n_classes = 3, measurement = "binary",
#'                    predictors = Z, n_init = 5)
#' boot <- bootstrap_covariates(fit, X, Z, n_reps = 50)
#' wald_omnibus_test(boot, term_name = "age")
#'
#' # The full covariance matrix (needs more replications in practice)
#' wald_omnibus_test(boot, term_name = "age", assume_independence = FALSE)
#' }
#'
#' @export
wald_omnibus_test <- function(boot_results, term_name, assume_independence = TRUE) {

  col_names <- colnames(boot_results$orig_betas)
  target_cols <- grep(term_name, col_names)

  if (length(target_cols) == 0) stop("Term not found in model parameters.")

  K <- nrow(boot_results$orig_betas)

  row_sums <- rowSums(abs(boot_results$orig_betas[, target_cols, drop=FALSE]))
  ref_idx <- which(row_sums == 0)[1]
  test_classes <- setdiff(1:K, ref_idx)

  beta_matrix <- boot_results$orig_betas[test_classes, target_cols, drop = FALSE]
  beta_hat <- as.vector(beta_matrix)

  n_reps <- dim(boot_results$boot_betas)[1]
  boot_mat <- matrix(NA, nrow = n_reps, ncol = length(beta_hat))

  col_idx <- 1
  for (v in target_cols) {
    for (c in test_classes) {
      boot_mat[, col_idx] <- boot_results$boot_betas[, c, v]
      col_idx <- col_idx + 1
    }
  }

  Sigma <- cov(boot_mat)

  if (assume_independence) {
    # diag(scalar) in R creates an identity matrix of that size, not a 1x1 matrix.
    # When K=2 there is only one test class so Sigma is 1x1 and diag(Sigma) is a
    # plain scalar. Passing nrow explicitly forces the correct dimensions always.
    inv_Sigma <- diag(1 / diag(Sigma), nrow = length(beta_hat))
  } else {
    inv_Sigma <- .pinv_scaled(Sigma)
  }

  W_stat <- as.numeric(t(beta_hat) %*% inv_Sigma %*% beta_hat)
  df <- length(beta_hat)
  p_val <- pchisq(W_stat, df = df, lower.tail = FALSE)

  result <- data.frame(
    Covariate = term_name,
    Wald_Chi2 = round(W_stat, 3),
    df        = df,
    p_value   = p_val
  )
  class(result) <- c("mixture_wald", "data.frame")
  result$Method <- "Bootstrap"
  return(result)
}
