# Test Whether Latent Status Shares Change Between Occasions

Did the share of the sample in each status change between occasions?
After a latent transition model, the share of the sample in each status
at each occasion is a smooth function of the initial-status and
transition parameters. `prevalence_change()` gives the change in each
status's share between two occasions, with a standard error, a
confidence interval and a z test, and a Wald test of whether any share
changed at all. With `to = "all"` it compares every later occasion with
`from` at once: the test of marginal homogeneity at the latent level
(Hagenaars, 1986).

## Usage

``` r
prevalence_change(fit, from = 1, to = NULL, class = NULL, level = 0.95)
```

## Arguments

- fit:

  An object returned by
  [`fit_lta()`](https://pdvalencia.github.io/mixtureEM/reference/fit_lta.md)
  with standard errors.

- from, to:

  Occasions to compare, by number or label. `to` defaults to the last
  occasion; `to = "all"` compares every other occasion with `from`.

- class:

  Optional latent class, for a model fitted with `n_classes` \> 1 or
  `mover_stayer = TRUE`: that class's chain instead of the whole
  sample's.

- level:

  Confidence level of the intervals. Default `0.95`.

## Value

A data frame of class `"prevalence_change"`, one row per status and
later occasion: `occasion`, `status`, `share_from`, `share_to`,
`change`, `se`, `lower`, `upper`, `z`, `p`. The Wald test is the
`"test"` attribute, a list with `statistic`, `df` and `p_value`.

## Details

The shares are those
[`status_prevalences()`](https://pdvalencia.github.io/mixtureEM/reference/status_prevalences.md)
reports (`type = "model"`): the initial-status distribution carried
through the transition matrices, averaged over the cases' covariate
values in a model with predictors and over the latent classes in a
mixture. Their covariance comes from the fit's own covariance matrix by
the delta method, the gradient taken by central differences, so a
two-step or three-step fit carries its own step-one correction into the
test and a robust or survey covariance its own sandwich. The Wald
statistic uses the first `K - 1` changes of each comparison: the shares
add to one, so the last change is minus the sum of the others and adds
nothing.

A change in "status 2's share" means something only if status 2 is the
same status at both occasions, so the function needs the item parameters
held equal across occasions. It refuses a fit with
`measurement_invariance = "none"` and says which items or statuses are
free under partial invariance. It also refuses a fit with a different
number of statuses at each occasion.

## References

Hagenaars, J. A. (1986). Symmetry, quasi-symmetry, and marginal
homogeneity on the latent level. *Social Science Research*, *15*(1),
1-20.
[doi:10.1016/0049-089X(86)90001-6](https://doi.org/10.1016/0049-089X%2886%2990001-6)

Collins, L. M., & Lanza, S. T. (2010). *Latent class and latent
transition analysis*. Wiley, ch. 5 (measurement invariance across
occasions).

## See also

[`status_prevalences()`](https://pdvalencia.github.io/mixtureEM/reference/status_prevalences.md),
[`transition_matrix()`](https://pdvalencia.github.io/mixtureEM/reference/transition_matrix.md),
[`derived_estimates()`](https://pdvalencia.github.io/mixtureEM/reference/derived_estimates.md).

## Examples

``` r
# \donttest{
set.seed(1)
n <- 600
s1 <- sample(1:2, n, TRUE, c(0.6, 0.4))
s2 <- ifelse(runif(n) < 0.8, s1, 3L - s1)
s2[s1 == 1 & runif(n) < 0.15] <- 2L
items <- function(s) sapply(1:4, function(j)
  rbinom(n, 1, ifelse(s == 1, 0.85, 0.15)))
Y <- cbind(items(s1), items(s2))
fit <- fit_lta(Y, n_statuses = 2, times = 2, measurement = "binary",
               n_init = 5, random_state = 1)
prevalence_change(fit)
#> Change in status shares from T1
#>   Status 1: 61.2% at T1, 48.6% at T2, change -12.6 points (95% CI -17.6 to -7.7), p < 0.001
#>   Status 2: 38.8% at T1, 51.4% at T2, change 12.6 points (95% CI 7.7 to 17.6), p < 0.001
#> Any change: Wald chi-square 25.05 on 1 df, p < 0.001
#> Standard errors: Observed information, by the delta method.
# }
```
