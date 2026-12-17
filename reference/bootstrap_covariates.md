# Bootstrap Standard Errors for Covariate Model Parameters

Standard errors and p-values for the effects of class predictors, from
the nonparametric bootstrap rather than a formula. Each replicate draws
cases with replacement, refits the model, and matches its classes to the
original model's, so that "class 2" means the same class in every
replicate. Use it in small samples, when classes overlap heavily, or as
a check on the analytical standard errors of
[covariate_se](https://pdvalencia.github.io/mixtureEM/reference/covariate_se.md).
The result goes to
[`confint.mixture_model()`](https://pdvalencia.github.io/mixtureEM/reference/confint.mixture_model.md)
and
[`wald_omnibus_test()`](https://pdvalencia.github.io/mixtureEM/reference/wald_omnibus_test.md).

## Usage

``` r
bootstrap_covariates(
  model_state,
  X,
  Y,
  n_reps = 100,
  n_cores = .default_n_cores(),
  random_state = 123,
  ref_class = 1
)
```

## Arguments

- model_state:

  A fitted model with class predictors, from
  [`fit_mixture()`](https://pdvalencia.github.io/mixtureEM/reference/fit_mixture.md)`(predictors = )`.

- X:

  The indicator matrix the model was fitted to.

- Y:

  The predictor matrix the model was fitted to.

- n_reps:

  Number of bootstrap replications. Default `100`; a few hundred or more
  for intervals you will report.

- n_cores:

  Number of processes to spread the replicates over. Default `1`
  (sequential), or `options(mixtureEM.n_cores = )` where that is set; a
  value given here overrides the option.

- random_state:

  Seed for reproducibility. Default `123`.

- ref_class:

  The class the coefficients are measured against. Use the same
  `ref_class` in later calls to
  [`confint.mixture_model()`](https://pdvalencia.github.io/mixtureEM/reference/confint.mixture_model.md)
  and
  [`wald_omnibus_test()`](https://pdvalencia.github.io/mixtureEM/reference/wald_omnibus_test.md).
  Default `1`.

## Value

A named list with four elements:

- `standard_errors` K x D numeric matrix of bootstrap standard errors
  (one row per class, one column per predictor).

- `p_values` K x D numeric matrix of two-sided p-values.

- `boot_betas` 3-D array of shape `(n_reps, K, D)` containing aligned,
  reference-centered bootstrap beta estimates. Required by
  [`wald_omnibus_test()`](https://pdvalencia.github.io/mixtureEM/reference/wald_omnibus_test.md).

- `orig_betas` K x D matrix of the original model's beta coefficients,
  centered on `ref_class`.

## Examples

``` r
if (FALSE) { # \dontrun{
set.seed(1)
X <- matrix(rbinom(500, 1, 0.5), nrow = 100)
Z <- matrix(rnorm(100), nrow = 100)
colnames(Z) <- "age"
fit <- fit_mixture(X, n_classes = 2, measurement = "binary",
                   predictors = Z, n_init = 5)
boot <- bootstrap_covariates(fit, X, Z, n_reps = 50)
boot$p_values
confint(fit, boot_results = boot)
} # }
```
