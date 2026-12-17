# Log-likelihood of a fitted model

The log-likelihood the printout reports, with its number of free
parameters, so that [`stats::AIC()`](https://rdrr.io/r/stats/AIC.html)
and [`stats::BIC()`](https://rdrr.io/r/stats/AIC.html) give the printed
values. On a stepwise fit (two or three steps: a fit with `predictors`,
`outcome` or `group` and no `n_steps = 1`, and every
[`add_covariates()`](https://pdvalencia.github.io/mixtureEM/reference/add_covariates.md)
or
[`add_outcome()`](https://pdvalencia.github.io/mixtureEM/reference/add_outcome.md)
result) that is the measurement model's (step 1), the number to compare
across numbers of classes. The structural model's own log-likelihood, a
pseudo-likelihood conditional on step 1, is `step = 3`.

## Usage

``` r
# S3 method for class 'mixture_model'
logLik(object, step = 1, ...)

# S3 method for class 'lta_model'
logLik(object, step = 1, ...)
```

## Arguments

- object:

  A fit from
  [`fit_mixture()`](https://pdvalencia.github.io/mixtureEM/reference/fit_mixture.md)
  or
  [`fit_lta()`](https://pdvalencia.github.io/mixtureEM/reference/fit_lta.md)
  (and the functions built on them).

- step:

  `1` (the default) for the measurement model on a stepwise fit, `3` for
  the structural model's pseudo-likelihood. On a one-step fit the two
  are the same.

- ...:

  Unused.

## Value

An object of class `"logLik"` with attributes `df` and `nobs`.
