# Random-intercept loadings

How strongly each indicator reflects the random intercept of a
`random_intercept = "continuous"`
[`fit_lta()`](https://pdvalencia.github.io/mixtureEM/reference/fit_lta.md)
model. The larger the loading, the more of that item's answers is a
stable difference between people rather than the status they are in at
the time. Loadings are on the item's logit scale and the same at every
occasion. The factor's sign is arbitrary; it is fixed by making the
largest loading positive.

## Usage

``` r
random_intercept_loadings(fit)
```

## Arguments

- fit:

  A model fitted by
  [`fit_lta()`](https://pdvalencia.github.io/mixtureEM/reference/fit_lta.md)
  with `random_intercept = "continuous"`.

## Value

A data frame with one row per indicator: `item`, `loading`, `se` (`NA`
when the fit was run with `se = FALSE`) and `z`.

## See also

[`random_intercept_scores()`](https://pdvalencia.github.io/mixtureEM/reference/random_intercept_scores.md)
for the per-case factor scores.
