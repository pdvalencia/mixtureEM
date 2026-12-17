# Summarise a Fitted Latent Transition Model

Prints the structural part of a
[`fit_lta()`](https://pdvalencia.github.io/mixtureEM/reference/fit_lta.md)
model: the class sizes when there are several classes, the status
prevalences at the first occasion, the transition tables, any transition
estimated at zero, and the entropy at each occasion, with standard
errors where they were computed. For what the statuses mean use
[`measurement_summary()`](https://pdvalencia.github.io/mixtureEM/reference/measurement_summary.md);
for covariate effects,
[`lta_covariate_summary()`](https://pdvalencia.github.io/mixtureEM/reference/lta_covariate_summary.md).

## Usage

``` r
# S3 method for class 'lta_model'
summary(object, digits = 3, ...)
```

## Arguments

- object:

  An object returned by
  [`fit_lta()`](https://pdvalencia.github.io/mixtureEM/reference/fit_lta.md).

- digits:

  Number of digits to print.

- ...:

  Ignored.

## Value

`object`, invisibly.

## Examples

``` r
items <- ecls_reading[1:300, -1]   # five reading skills at four occasions
fit <- fit_lta(items, n_statuses = 3, times = 4, measurement = "binary",
               n_init = 3, random_state = 1)
summary(fit)
#> 
#> =========================================================
#>      LATENT TRANSITION MODEL - STRUCTURAL PARAMETERS
#> =========================================================
#>   Best solution  : found by 3 of 3 starts
#> 
#> INITIAL LATENT STATUS PREVALENCES (delta)
#>    Status Prevalence    SE
#>  Status 1      0.691 0.032
#>  Status 2      0.291 0.031
#>  Status 3      0.017 0.009
#> 
#> TRANSITION PROBABILITIES (tau)
#> Rows: status at the earlier occasion. Columns: status at the later one.
#> 
#>   T1 -> T2
#>           to
#> from       Status 1 Status 2 Status 3
#>   Status 1    0.296    0.697    0.006
#>   Status 2    0.001    0.601    0.398
#>   Status 3    0.021    0.022    0.957
#> 
#>   T2 -> T3
#>           to
#> from       Status 1 Status 2 Status 3
#>   Status 1    0.609    0.389    0.002
#>   Status 2    0.008    0.907    0.084
#>   Status 3    0.003    0.003    0.994
#> 
#>   T3 -> T4
#>           to
#> from       Status 1 Status 2 Status 3
#>   Status 1    0.056    0.669    0.275
#>   Status 2    0.018    0.078    0.904
#>   Status 3    0.006    0.002    0.992
#> 
#>   Standard errors of the transition probabilities
#>                Status 1 Status 2 Status 3
#> tau(1)[from 1]    0.036    0.036    0.006
#> tau(1)[from 2]    0.004    0.061    0.061
#> tau(1)[from 3]    0.063    0.064    0.090
#> tau(2)[from 1]    0.085    0.085    0.007
#> tau(2)[from 2]    0.008    0.034    0.033
#> tau(2)[from 3]    0.008    0.009    0.012
#> tau(3)[from 1]    0.047    0.116    0.109
#> tau(3)[from 2]    0.011    0.025    0.027
#> tau(3)[from 3]    0.016    0.006    0.017
#> 
#> RELATIVE ENTROPY BY OCCASION
#>  Occasion Entropy
#>        T1   0.887
#>        T2   0.895
#>        T3   0.870
#>        T4   0.916
#> See ?fit_lta for how this differs from print(model)'s headline entropy.
#> 
#> =========================================================
```
