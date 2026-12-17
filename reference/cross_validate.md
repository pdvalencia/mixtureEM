# Cross-validate a fitted model by refitting it on folds of its data

Splits the estimation sample into folds, refits the same model on all
but one fold, scores the left-out fold at those estimates with
[`holdout_fit()`](https://pdvalencia.github.io/mixtureEM/reference/holdout_fit.md),
and sums the scores over the folds. Every case is scored exactly once,
by a model that never saw it, so the total is an honest out-of-sample
log-likelihood; compare it across numbers of classes (or other
specifications) fitted to the same data, higher being better.

## Usage

``` r
cross_validate(object, folds = 5, n_init = 20, random_state = 1, n_cores = 1)
```

## Arguments

- object:

  A model fitted by
  [`fit_mixture()`](https://pdvalencia.github.io/mixtureEM/reference/fit_mixture.md),
  [`fit_rmlca()`](https://pdvalencia.github.io/mixtureEM/reference/fit_rmlca.md),
  [`fit_gmm()`](https://pdvalencia.github.io/mixtureEM/reference/fit_gmm.md)
  or
  [`fit_lcga()`](https://pdvalencia.github.io/mixtureEM/reference/fit_lcga.md),
  carrying its data.

- folds:

  The number of folds for a random split, or a vector with one fold
  label per case of the estimation sample.

- n_init:

  Random starts for each refit. Default `20`.

- random_state:

  Seed for the random split and the refits' starts. Default `1`.

- n_cores:

  Number of processes to spread each refit's starts over. Default `1`.

## Value

An object of class `cross_validation`: `folds`, a data frame with one
row per fold (`fold`, `n_train`, `n_test`, `loglik`, and `g2` where the
pattern table is defined); `loglik`, the sum over folds; `fold_id`, the
label of each case; and `fits`, the refitted models.

## Details

**Double cross-validation** (Collins & Lanza, 2010, sec. 4.3.4) is the
two-fold case: give `folds` a two-valued vector marking halves A and B,
and the result carries A's estimates scored on B and B's scored on A,
one row each.

**What is refitted.** The same model, at the same number of classes,
with the same measurement specification and prior strengths, fitted
afresh from `n_init` random starts on each training set. Models that
cannot be rebuilt from their own object this way are refused with the
reason: multiple-group fits, class predictors fitted in one step, direct
effects on items, residual covariances or factors, survey designs and
weights, and latent transition models. For those, split the data
yourself, fit each part and use
[`holdout_fit()`](https://pdvalencia.github.io/mixtureEM/reference/holdout_fit.md).

## References

Collins, L. M., & Lanza, S. T. (2010). *Latent class and latent
transition analysis: With applications in the social, behavioral, and
health sciences*. Wiley.
[doi:10.1002/9780470567333](https://doi.org/10.1002/9780470567333)

## See also

[`holdout_fit()`](https://pdvalencia.github.io/mixtureEM/reference/holdout_fit.md).

## Examples

``` r
set.seed(1)
X <- matrix(rbinom(1200, 1, rep(c(0.2, 0.8), each = 600)), ncol = 6)
fit <- fit_mixture(X, n_classes = 2, measurement = "binary")
cross_validate(fit, folds = 2, n_init = 5)
#> Cross-validation, 2 folds, 2 classes
#> ---------------------------------------------------------
#>  fold n_train n_test   loglik     g2
#>     1     100    100 -325.641 63.183
#>     2     100    100 -287.871 61.816
#> ---------------------------------------------------------
#> Held-out log-likelihood, summed: -613.512
```
