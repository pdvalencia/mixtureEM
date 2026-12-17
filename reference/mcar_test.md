# Test Whether Data Are Missing Completely at Random

Could the missing answers be missing purely by chance? `mcar_test()`
tests whether the pattern of missing values could plausibly be unrelated
to the data (missing completely at random, MCAR), rather than depending
on it. This is a question about the missingness itself, separate from
whether the fitted model fits, and one a reviewer sometimes wants
answered on its own.
[`absolute_fit()`](https://pdvalencia.github.io/mixtureEM/reference/absolute_fit.md)
already assesses the model under the weaker missing-at-random (MAR)
assumption.

The test compares the observed response frequencies, partitioned by
which items each case answered, against a saturated model fit to that
same partition. It does not depend on the mixture model fitting well:
the statistic is the difference between
[`absolute_fit()`](https://pdvalencia.github.io/mixtureEM/reference/absolute_fit.md)'s
statistic under MCAR and its statistic under MAR, so the model's own
log-likelihood cancels out of it, and what remains is a statement about
the missingness pattern, not about the number of classes.

## Usage

``` r
mcar_test(object)
```

## Arguments

- object:

  A model fitted by
  [`fit_mixture()`](https://pdvalencia.github.io/mixtureEM/reference/fit_mixture.md),
  with categorical indicators and at least one missing value.

## Value

An object of class `mcar_test`, printed as a short report: a list with
`stat`, `df` and `p_value`. `NULL` (with a message) when the data are
complete, since there is then nothing to test.

## Reading the result

A small `p_value` says the missingness is **not** missing completely at
random – whether a value is missing depends on the data in some way.
That is a common and often unsurprising finding (people who skip a
question about drug use are not a random subset of respondents), and it
does **not** by itself mean the weaker, more common missing-at-random
assumption fails too; nothing here tests that. It also says nothing
about whether the mixture model itself fits; that question belongs to
[`absolute_fit()`](https://pdvalencia.github.io/mixtureEM/reference/absolute_fit.md).

## See also

[`absolute_fit()`](https://pdvalencia.github.io/mixtureEM/reference/absolute_fit.md),
whose missing-data branch this function reuses.

## Examples

``` r
set.seed(1)
X <- matrix(rbinom(600, 1, 0.5), ncol = 6)
X[sample(length(X), 30)] <- NA
fit <- fit_mixture(X, n_classes = 2, measurement = "binary")
mcar_test(fit)
#> =========================================================
#>                MISSING COMPLETELY AT RANDOM              
#> =========================================================
#> Chi-square: 109.1950   df: 246   p-value: 1.0000
#> =========================================================
```
