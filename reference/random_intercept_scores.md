# Random-intercept factor scores

Each case's position on the random intercept of a
[`fit_lta()`](https://pdvalencia.github.io/mixtureEM/reference/fit_lta.md)
model: the stable, person-level tendency to endorse the items, which the
model keeps apart from the statuses.

## Usage

``` r
random_intercept_scores(fit)
```

## Arguments

- fit:

  A model fitted by
  [`fit_lta()`](https://pdvalencia.github.io/mixtureEM/reference/fit_lta.md)
  with `random_intercept` not `"none"`.

## Value

A data frame with one row per case in the fitted data:

- `map_class`, the node (intercept class or quadrature point) the case
  most probably sits at, and `node1_posterior`, `node2_posterior`, ...,
  the case's probability for every node.

- With `random_intercept = "continuous"`, where the nodes are points on
  one scale, also `mean_score` (the posterior mean, the usual factor
  score) and `map_score` (the value of the most probable node).

- With `predictors_random_intercept`, also `predicted_mean`, the factor
  mean the covariates predict for the case (`x_i'beta`), beside its
  posterior `mean_score`.
