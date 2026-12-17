# BCH Weights of a Fitted Class Model

The weights the BCH three-step method gives each case for each class
(Bolck, Croon & Hagenaars, 2004; Vermunt, 2010): the case's posterior
class probabilities (or its modal class) corrected by the inverse of the
table of classification errors, so that a weighted analysis of the cases
recovers relations with the true classes. Some weights are negative;
that is the correction, not an error.

## Usage

``` r
bch_weights(fit, assignment = c("proportional", "modal"))
```

## Arguments

- fit:

  A fitted class model from
  [`fit_mixture()`](https://pdvalencia.github.io/mixtureEM/reference/fit_mixture.md).

- assignment:

  `"proportional"` (the default, as in
  [`add_outcome()`](https://pdvalencia.github.io/mixtureEM/reference/add_outcome.md))
  classifies each case by its posterior probabilities, `"modal"` by its
  most likely class.

## Value

An n x K matrix, one row per analysed case (the rows of `fit$log_resp`)
and one column per class, each row summing to the case's weight (1
without sampling weights).

## Details

Their main use outside
[`add_outcome()`](https://pdvalencia.github.io/mixtureEM/reference/add_outcome.md)
and
[`add_covariates()`](https://pdvalencia.github.io/mixtureEM/reference/add_covariates.md),
which form them internally, is as variables in an imputation model for a
missing predictor or outcome: carried there, they keep the imputed
values related to the classes as the observed ones are (see
[`pool_imputations()`](https://pdvalencia.github.io/mixtureEM/reference/pool_imputations.md)).

## References

Bolck, A., Croon, M., & Hagenaars, J. (2004). Estimating latent
structure models with categorical variables: One-step versus three-step
estimators. *Political Analysis*, 12(1), 3-27.

Vermunt, J. K. (2010). Latent class modeling with covariates: Two
improved three-step approaches. *Political Analysis*, 18(4), 450-469.

## Examples

``` r
set.seed(1)
X <- matrix(rbinom(500, 1, 0.5), nrow = 100)
fit <- fit_mixture(X, n_classes = 2, measurement = "binary", n_init = 3)
head(bch_weights(fit))
#>         Class 1    Class 2
#> [1,]  1.6047676 -0.6047676
#> [2,]  1.2198447 -0.2198447
#> [3,] -0.6265255  1.6265255
#> [4,]  0.1809511  0.8190489
#> [5,]  1.4816407 -0.4816407
#> [6,] -0.3322453  1.3322453
```
