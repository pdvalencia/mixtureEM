# Analytical Wald Test for a Single Covariate

Does this covariate predict class membership at all? This test answers
with one Wald chi-squared statistic for all of the covariate's
coefficients at once: the null hypothesis is that it has no effect on
membership in any class relative to the reference class. The degrees of
freedom are (classes - 1) x (the covariate's columns).

The test uses the variance the model was fitted with (see
[covariate_se](https://pdvalencia.github.io/mixtureEM/reference/covariate_se.md))
and names it in the `Method` column. For small samples or heavily
overlapping classes,
[`wald_omnibus_test()`](https://pdvalencia.github.io/mixtureEM/reference/wald_omnibus_test.md)
runs the same test on bootstrapped standard errors from
[`bootstrap_covariates()`](https://pdvalencia.github.io/mixtureEM/reference/bootstrap_covariates.md).
To test any other hypothesis about the coefficients, such as two classes
sharing a coefficient or a coefficient taking a stated value, use
[`wald_test()`](https://pdvalencia.github.io/mixtureEM/reference/wald_test.md);
with every one of this covariate's coefficients set to zero it gives
this same statistic.

A caveat for any Wald test of a strong effect: under the Hauck-Donner
phenomenon a coefficient large enough to nearly separate a class drives
the Wald statistic back towards zero. A non-significant test standing
beside large coefficients is therefore a warning, not a green light; a
likelihood-ratio or bootstrap test settles it.

## Usage

``` r
analytical_wald_test(model, term_name, ref_class = 1)
```

## Arguments

- model:

  A fitted model with class predictors, from
  [`fit_mixture()`](https://pdvalencia.github.io/mixtureEM/reference/fit_mixture.md)`(predictors = )`
  or
  [`add_covariates()`](https://pdvalencia.github.io/mixtureEM/reference/add_covariates.md).

- term_name:

  The name of the covariate to test, as supplied to the model. For a
  factor this is the variable, not one of its dummy columns: naming a
  three-level `Marital` tests both of its contrasts jointly, which is
  the point of the test. Naming a single column (`"Marital.Single"`)
  tests that column alone.

- ref_class:

  The reference class. Default `1`.

## Value

A single-row data frame with columns `Covariate`, `Wald_Chi2`, `df`,
`p_value`, and `Method`, the name of the variance estimator behind the
statistic.

## Examples

``` r
set.seed(1)
X <- matrix(rbinom(500, 1, 0.5), nrow = 100)
Z <- matrix(rnorm(100), nrow = 100)
colnames(Z) <- "age"
fit <- fit_mixture(X, n_classes = 3, measurement = "binary",
                   predictors = Z, n_init = 5)
#> Using 3-step estimation (set `n_steps` to override).
#> Using 'ML' bias correction (set `correction` to override).
analytical_wald_test(fit, term_name = "age")
#> =========================================================
#>                  WALD TEST (COVARIATE)                   
#> =========================================================
#>   Covariate : age
#>   Method    : Bakk-Oberski-Vermunt corrected (robust step 3, hessian step 1)
#> ---------------------------------------------------------
#>   Wald χ²(2) = 0.955,  p = 0.620
#> =========================================================
```
