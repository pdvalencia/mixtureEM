# Joint Latent-Status Pattern Table

Which whole sequences of statuses are common: one row per possible
sequence across every occasion, with the count and proportion of cases
following it.
[`transition_matrix()`](https://pdvalencia.github.io/mixtureEM/reference/transition_matrix.md)
and
[`status_prevalences()`](https://pdvalencia.github.io/mixtureEM/reference/status_prevalences.md)
look at one or two occasions at a time; this table shows the full paths,
such as how many people move up once and stay there.

## Usage

``` r
transition_patterns(
  object,
  type = c("model", "posterior", "modal"),
  class = NULL
)
```

## Arguments

- object:

  An object returned by
  [`fit_lta()`](https://pdvalencia.github.io/mixtureEM/reference/fit_lta.md).

- type:

  Where the counts come from. `"model"` (the default) gives the shares
  the fitted model implies. `"posterior"` adds up each case's posterior
  probability of every path. `"modal"` counts each case's single most
  likely path. See "Which type".

- class:

  Optional latent class, for a model fitted with `n_classes` \> 1.
  Applies only to `type = "model"`; ignored otherwise.

## Value

A data frame with one integer column per occasion, named from the
model's time labels, then `count` and `proportion`.

## Which type

`"model"` carries the first-occasion prevalences forward through the
transition tables. With `n_classes` \> 1 it sums over the classes,
weighted by their sizes, unless `class` picks one.

`"posterior"` is exact, but it has to list every path for every case, so
it is slower. It is not available with `n_classes` \> 1; use `"modal"`
there.

`"modal"` counts the most likely whole path of each case, from
`class_assignments(object, "viterbi")`. That is not the same as counting
each occasion's most likely status separately: the separate counts can
put cases on a path the model itself gives zero probability (see
[`class_assignments()`](https://pdvalencia.github.io/mixtureEM/reference/class_assignments.md)).
For the more usual per-occasion table, use
`table(class_assignments(object, "modal"))`.

## Size limit

The table has one row for each of the \\K^T\\ possible sequences (`K`
statuses, `T` occasions), whatever `type` is asked for, and it is
refused above 10,000 rows. For a larger model, use
[`transition_matrix()`](https://pdvalencia.github.io/mixtureEM/reference/transition_matrix.md)
or
[`status_prevalences()`](https://pdvalencia.github.io/mixtureEM/reference/status_prevalences.md),
or decode each case's own path with
`class_assignments(object, "viterbi")`, which has one row per case.

## See also

[`transition_matrix()`](https://pdvalencia.github.io/mixtureEM/reference/transition_matrix.md),
[`status_prevalences()`](https://pdvalencia.github.io/mixtureEM/reference/status_prevalences.md).

## Examples

``` r
items <- ecls_reading[1:300, -1]   # five reading skills at four occasions
fit <- fit_lta(items, n_statuses = 3, times = 4, measurement = "binary",
               n_init = 3, random_state = 1)
pat <- transition_patterns(fit)
head(pat[order(-pat$proportion), ])   # the most common paths
#>    T1 T2 T3 T4     count proportion
#> 15  1  2  2  3 118.65827 0.39552755
#> 42  2  2  2  3  43.07450 0.14358166
#> 54  2  3  3  3  34.30733 0.11435776
#> 2   1  1  1  2  25.00924 0.08336412
#> 6   1  1  2  3  21.61996 0.07206652
#> 18  1  2  3  3  12.11546 0.04038485
```
