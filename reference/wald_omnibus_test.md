# Bootstrap Wald Omnibus Test for a Covariate

Does this covariate predict class membership at all, judged by the
bootstrap? The same joint test as
[`analytical_wald_test()`](https://pdvalencia.github.io/mixtureEM/reference/analytical_wald_test.md),
with the variance taken from the replicates of
[`bootstrap_covariates()`](https://pdvalencia.github.io/mixtureEM/reference/bootstrap_covariates.md)
instead of a formula: the null hypothesis is that the covariate has no
effect on membership in any class relative to the reference class.

The bootstrap rests on no large-sample variance approximation and
carries the step-1 variability that the analytical estimators
approximate (see
[covariate_se](https://pdvalencia.github.io/mixtureEM/reference/covariate_se.md)),
so it is worth the wait in small samples or when classes overlap
substantially. Hypotheses other than "this covariate has no effect",
such as equal coefficients across classes or any linear constraint, are
tested by
[`wald_test()`](https://pdvalencia.github.io/mixtureEM/reference/wald_test.md).

## Usage

``` r
wald_omnibus_test(boot_results, term_name, assume_independence = TRUE)
```

## Arguments

- boot_results:

  A list returned by
  [`bootstrap_covariates()`](https://pdvalencia.github.io/mixtureEM/reference/bootstrap_covariates.md).

- term_name:

  The name of the covariate to test. It is matched as a regular
  expression against the coefficient names
  (`colnames(boot_results$orig_betas)`), so every column whose name
  contains it is tested: `"age"` also picks up `"age_sq"`. Anchor it
  (`"^age$"`) to test one column.

- assume_independence:

  If `TRUE` (the default), the statistic uses only the bootstrap
  variances, treating the coefficients as uncorrelated. If `FALSE`, it
  uses the full bootstrap covariance matrix, which accounts for their
  correlation but needs more replications to be stable.

## Value

A single-row data frame with columns `Covariate`, `Wald_Chi2`, `df`, and
`p_value`.

## Examples

``` r
if (FALSE) { # \dontrun{
set.seed(1)
X <- matrix(rbinom(500, 1, 0.5), nrow = 100)
Z <- matrix(rnorm(100), nrow = 100)
colnames(Z) <- "age"
fit <- fit_mixture(X, n_classes = 3, measurement = "binary",
                   predictors = Z, n_init = 5)
boot <- bootstrap_covariates(fit, X, Z, n_reps = 50)
wald_omnibus_test(boot, term_name = "age")

# The full covariance matrix (needs more replications in practice)
wald_omnibus_test(boot, term_name = "age", assume_independence = FALSE)
} # }
```
