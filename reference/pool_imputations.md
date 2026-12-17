# Pool Analyses of Multiply Imputed Data

Combines a list of fits, one per completed (imputed) data set, into one
set of estimates, standard errors and tests by Rubin's rules: the pooled
estimate is the average of the estimates, and its variance adds the
average within-imputation variance to the variance between the
imputations' estimates. Use it when predictors of class membership (or
of the classes' outcome) have missing values that you have filled in
several times, for example with the mice package.

## Usage

``` r
pool_imputations(fits, ref_class = NULL)
```

## Arguments

- fits:

  A list of fitted models, one per imputed data set, all of the same
  model:
  [`add_covariates()`](https://pdvalencia.github.io/mixtureEM/reference/add_covariates.md)
  fits (or fits made with `predictors`), whose class regressions are
  pooled, or
  [`add_outcome()`](https://pdvalencia.github.io/mixtureEM/reference/add_outcome.md)
  fits with one continuous outcome, whose class means are pooled.

- ref_class:

  For class regressions, the class the coefficients are contrasted with.
  `NULL` (the default) takes the first fit's reference class.

## Value

An object of class `"mixture_pool"`: `estimates`, a data frame with one
row per coefficient (`term`, `estimate`, `se`, `statistic`, `df`,
`p_value`, `fmi`, the fraction of missing information, and `riv`, the
relative increase in variance due to the missing values), `vcov`, the
pooled covariance matrix, `m`, the number of imputations, and `what`.
[`coef()`](https://rdrr.io/r/stats/coef.html) and
[`vcov()`](https://rdrr.io/r/stats/vcov.html) return the pooled
estimates and covariance.

## Details

**Which workflow.** When the missing predictor enters only the analysis
after the classes are formed (the usual case: the classes come from the
items, and the predictor is added with
[`add_covariates()`](https://pdvalencia.github.io/mixtureEM/reference/add_covariates.md)),
fit the class model once, impute the predictor M times, run
[`add_covariates()`](https://pdvalencia.github.io/mixtureEM/reference/add_covariates.md)
on each completed data set with that same class model, and pool. The
imputation model must include each case's
[`bch_weights()`](https://pdvalencia.github.io/mixtureEM/reference/bch_weights.md)
(or, with `correction = "ML"`, its posterior class probabilities), so
that the imputed values keep their relation to the classes: an
imputation model that ignores the classes fills in values unrelated to
them and pulls every effect towards zero (Asparouhov & Muthen, 2021,
sec. 11.1). Include the other predictors and anything else related to
the missing one.

When the predictor is part of the class model itself (a one-step fit,
`fit_mixture(predictors = , n_steps = 1)`), impute first, from the
items, the predictors and the outcome if there is one, then fit the
model on each completed data set and pool its class regression (sec.
11.3). The classes must then mean the same thing in every fit: fit every
one after the first with `refine_from` set to the first fit, which keeps
the classes in the same order. `pool_imputations()` compares the fits'
class assignments and stops if two of them number the classes
differently. A missing outcome can be imputed the same way and its class
means pooled from
[`add_outcome()`](https://pdvalencia.github.io/mixtureEM/reference/add_outcome.md)
fits on one class model.

Full-information maximum likelihood is an alternative that needs no
imputation (`missing_predictors = "fiml"` in
[`add_covariates()`](https://pdvalencia.github.io/mixtureEM/reference/add_covariates.md)).

## References

Asparouhov, T., & Muthen, B. (2021). Auxiliary variables in mixture
modeling: Using the BCH method in Mplus to estimate a distal outcome
model and an arbitrary secondary model. *Mplus Web Notes*, No. 21,
version 11.

Rubin, D. B. (1987). *Multiple imputation for nonresponse in surveys*.
Wiley.

Barnard, J., & Rubin, D. B. (1999). Small-sample degrees of freedom with
multiple imputation. *Biometrika*, 86(4), 948-955.

## See also

[`bch_weights()`](https://pdvalencia.github.io/mixtureEM/reference/bch_weights.md),
[`add_covariates()`](https://pdvalencia.github.io/mixtureEM/reference/add_covariates.md),
[`add_outcome()`](https://pdvalencia.github.io/mixtureEM/reference/add_outcome.md).

## Examples

``` r
set.seed(1)
n <- 300
cls <- rbinom(n, 1, 0.5)
X <- matrix(rbinom(n * 5, 1, ifelse(cls == 1, 0.8, 0.2)), n)
x <- rnorm(n, cls)
x[sample(n, 60)] <- NA
fit <- fit_mixture(X, n_classes = 2, measurement = "binary", n_init = 5)
# Five crude imputations, for illustration only: draw from the observed
# values within each likely class. Use a real imputation model in practice.
modal <- max.col(exp(fit$log_resp))
imps <- lapply(1:5, function(m) {
  xm <- x
  for (k in 1:2) {
    miss <- is.na(x) & modal == k
    xm[miss] <- sample(x[!is.na(x) & modal == k], sum(miss), TRUE)
  }
  xm
})
fits <- lapply(imps, function(xm)
  add_covariates(fit, data.frame(x = xm), correction = "ML"))
pool_imputations(fits)
#> Pooled over 5 imputations (Rubin's rules)
#> Class regression, log odds against Class 2
#>                Term Estimate    SE     t  df      p  FMI
#>  Class 1: Intercept    0.620 0.259  2.39 267  0.017 0.04
#>          Class 1: x   -1.128 0.225 -5.02  46 < .001 0.29
#> FMI: fraction of missing information; df: Barnard & Rubin (1999).
```
