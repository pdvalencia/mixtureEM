# Profile-of-profiles table of a higher-order latent class model

The probability of each type of each dimension given each profile, the
table that says what a profile is made of, in long form.

## Usage

``` r
profile_table(fit)
```

## Arguments

- fit:

  A
  [`fit_higher_order()`](https://pdvalencia.github.io/mixtureEM/reference/fit_higher_order.md)
  fit.

## Value

A data frame with columns `dimension`, `type`, `profile` and
`probability`, plus `profile_size`. When the fit has standard errors
(`se = TRUE`, the default), `se` and `profile_size_se` give them.
