# Latent Status Prevalences by Occasion

How common each latent status is at each occasion: the share of the
sample in each status, one row per occasion.

## Usage

``` r
status_prevalences(object, type = c("model", "posterior"), class = NULL)
```

## Arguments

- object:

  An object returned by
  [`fit_lta()`](https://pdvalencia.github.io/mixtureEM/reference/fit_lta.md).

- type:

  `"model"` (the default) gives the shares the fitted model implies: the
  first-occasion prevalences carried forward through the transition
  tables. `"posterior"` averages each case's posterior status
  probabilities instead.

- class:

  Optional latent class, for a model fitted with `n_classes` \> 1 or
  `mover_stayer = TRUE`. Without it the result is the whole sample.

## Value

An occasions-by-statuses matrix whose rows sum to one.

## See also

[`transition_patterns()`](https://pdvalencia.github.io/mixtureEM/reference/transition_patterns.md)
for the whole sequence of statuses at once, rather than one occasion at
a time.

## Examples

``` r
items <- ecls_reading[1:300, -1]   # five reading skills at four occasions
fit <- fit_lta(items, n_statuses = 3, times = 4, measurement = "binary",
               n_init = 3, random_state = 1)
status_prevalences(fit)
#>     Status 1  Status 2   Status 3
#> T1 0.6912495 0.2913505 0.01739996
#> T2 0.2055904 0.6574411 0.13696846
#> T3 0.1309262 0.6768968 0.19217700
#> T4 0.0205638 0.1406759 0.83876033
status_prevalences(fit, type = "posterior")
#>      Status 1  Status 2   Status 3
#> T1 0.69244258 0.2912106 0.01634685
#> T2 0.20516463 0.6585215 0.13631391
#> T3 0.13025151 0.6780420 0.19170648
#> T4 0.01952124 0.1400337 0.84044508
```
