# Score new cases at a fitted model's estimates

Asks how well a fitted model describes cases it was **not** fitted to.
Every parameter stays where the estimation sample put it; the new cases
are only scored. A model that fits its own sample through that sample's
accidents scores worse on fresh data than one that captured structure
the two samples share, which is the logic of cross-validation for latent
class models (Collins & Lanza, 2010, sec. 4.3.4): fit on half A, score
half B, and compare competing models on B.

## Usage

``` r
holdout_fit(object, newdata, group = NULL)
```

## Arguments

- object:

  A model fitted by
  [`fit_mixture()`](https://pdvalencia.github.io/mixtureEM/reference/fit_mixture.md),
  [`fit_rmlca()`](https://pdvalencia.github.io/mixtureEM/reference/fit_rmlca.md),
  [`fit_gmm()`](https://pdvalencia.github.io/mixtureEM/reference/fit_gmm.md),
  [`fit_lcga()`](https://pdvalencia.github.io/mixtureEM/reference/fit_lcga.md)
  or
  [`fit_lta()`](https://pdvalencia.github.io/mixtureEM/reference/fit_lta.md).
  The fits
  [`predict()`](https://pdvalencia.github.io/mixtureEM/reference/predict.mixture_model.md)
  refuses are refused here too.

- newdata:

  A data frame or matrix of the cases to score, laid out as for
  [`predict()`](https://pdvalencia.github.io/mixtureEM/reference/predict.mixture_model.md).

- group:

  For a multiple-group model, the new cases' groups, as in
  [`predict()`](https://pdvalencia.github.io/mixtureEM/reference/predict.mixture_model.md).

## Value

An object of class `holdout_fit`: `loglik` (the summed log-likelihood),
`n` (cases scored), `n_dropped`, `ll_case` (one value per row of
`newdata`, `NA` where not scored) and, where defined, `g2`, `x2`,
`cressie_read`, `dissimilarity` and `n_patterns`; otherwise those are
`NA` and `why_no_patterns` says why.

## Details

**Log-likelihood.** Each case contributes the log of its probability
under the fitted model, summed over classes, exactly the quantity the
fit maximised on its own sample. Higher (closer to zero) is better;
compare it across models scored on the *same* held-out cases. Scoring
the estimation sample itself returns the fit's own log-likelihood.

**Pattern statistics.** For a model whose indicators are all categorical
or counts, and whose class probabilities do not depend on a predictor or
a group, the held-out cases also form a table of response patterns, and
the function returns its \\L^2\\, \\X^2\\, Cressie-Read (\\\lambda =
2/3\\) and dissimilarity index against the model's expected counts. They
are read as distances for comparing models, not as tests: the estimates
were not fitted to this table, so no degrees of freedom are subtracted
and no p-value is given.

**Missing values.** A missing answer drops out of the case's likelihood,
as in the fit. For the pattern statistics, cases are grouped by which
items they answered, and each group is compared with the model's
distribution of those items alone; the \\X^2\\ and dissimilarity terms
of the patterns no case in a group gave are added in, as
[`absolute_fit()`](https://pdvalencia.github.io/mixtureEM/reference/absolute_fit.md)
does. A case missing every indicator is not scored.

**Matching the new data.** `newdata` is lined up with the model exactly
as
[`predict()`](https://pdvalencia.github.io/mixtureEM/reference/predict.mixture_model.md)
does: indicators by name, factor levels as at fit time, predictors and
groups where the model has them. Sampling weights are not applied to the
new cases.

## References

Collins, L. M., & Lanza, S. T. (2010). *Latent class and latent
transition analysis: With applications in the social, behavioral, and
health sciences*. Wiley.
[doi:10.1002/9780470567333](https://doi.org/10.1002/9780470567333)

## See also

[`cross_validate()`](https://pdvalencia.github.io/mixtureEM/reference/cross_validate.md)
for the k-fold and double forms,
[`absolute_fit()`](https://pdvalencia.github.io/mixtureEM/reference/absolute_fit.md)
for the same statistics on the estimation sample.

## Examples

``` r
set.seed(1)
X <- matrix(rbinom(1200, 1, rep(c(0.2, 0.8), each = 600)), ncol = 6,
            dimnames = list(NULL, paste0("u", 1:6)))
half <- rep(1:2, 100)
fit2 <- fit_mixture(X[half == 1, ], n_classes = 2, measurement = "binary")
fit3 <- fit_mixture(X[half == 1, ], n_classes = 3, measurement = "binary")
holdout_fit(fit2, X[half == 2, ])
#> Held-out scoring at the fitted estimates
#> ---------------------------------------------------------
#> Cases scored   : 100
#> Log-likelihood : -292.490
#> L2 / X2        : 48.097 / 75.313
#> Cressie-Read   : 54.940
#> Dissimilarity  : 0.190
#> Patterns       : 28
#> ---------------------------------------------------------
holdout_fit(fit3, X[half == 2, ])$loglik
#> [1] -294.9738
```
