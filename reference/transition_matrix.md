# Transition Probability Matrices

Who moves where between occasions. Each row is a status at one occasion,
and it gives the probability that the people in it are in each status at
the next occasion. Rows sum to one; the diagonal is the probability of
staying put.

There is one table per pair of adjacent occasions, or a single table
when the transitions are held equal over time (`transition_invariance`
in
[`fit_lta()`](https://pdvalencia.github.io/mixtureEM/reference/fit_lta.md)).
With several latent classes (`n_classes` \> 1 or `mover_stayer = TRUE`)
each class has its own tables, and `class` picks one out.

When covariates predict the transitions, every case has its own table.
The one returned is their average, each case weighted by its chance of
being in the row's status, so a row describes the people in that status.

## Usage

``` r
transition_matrix(object, occasion = NULL, class = NULL)
```

## Arguments

- object:

  An object returned by
  [`fit_lta()`](https://pdvalencia.github.io/mixtureEM/reference/fit_lta.md).

- occasion:

  Optional index of a single transition (1 for the move from occasion 1
  to occasion 2, and so on). Omit to get them all.

- class:

  Optional latent class, for a model fitted with `n_classes` \> 1 or
  `mover_stayer = TRUE`. Omit to get every class.

## Value

A matrix (rows the earlier status, columns the later one), or a named
list of them when `occasion` is omitted and each pair of occasions has
its own table. With several classes and no `class`, a list of those by
class.

## See also

[`transition_patterns()`](https://pdvalencia.github.io/mixtureEM/reference/transition_patterns.md)
for the whole sequence of statuses at once, rather than one pair of
occasions at a time.

## Examples

``` r
items <- ecls_reading[1:300, -1]   # five reading skills at four occasions
fit <- fit_lta(items, n_statuses = 3, times = 4, measurement = "binary",
               n_init = 3, random_state = 1)
transition_matrix(fit)               # one table per pair of occasions
#> $`T1 -> T2`
#>           to
#> from         Status 1   Status 2    Status 3
#>   Status 1 0.29630177 0.69738820 0.006310039
#>   Status 2 0.00138228 0.60064223 0.397975493
#>   Status 3 0.02122196 0.02151833 0.957259709
#> 
#> $`T2 -> T3`
#>           to
#> from          Status 1    Status 2    Status 3
#>   Status 1 0.608686149 0.389097070 0.002216781
#>   Status 2 0.008219138 0.907320699 0.084460164
#>   Status 3 0.002792935 0.002863747 0.994343318
#> 
#> $`T3 -> T4`
#>           to
#> from          Status 1   Status 2  Status 3
#>   Status 1 0.056088057 0.66867744 0.2752345
#>   Status 2 0.017773739 0.07793884 0.9042874
#>   Status 3 0.006189191 0.00193531 0.9918755
#> 
transition_matrix(fit, occasion = 1)  # just the move from T1 to T2
#>           to
#> from         Status 1   Status 2    Status 3
#>   Status 1 0.29630177 0.69738820 0.006310039
#>   Status 2 0.00138228 0.60064223 0.397975493
#>   Status 3 0.02122196 0.02151833 0.957259709
```
