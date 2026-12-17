# Types or a continuum? Unrestricted against located classes

Are the classes of a latent class model different kinds of people, or
points along one dimension? `types_or_continuum()` refits the model with
the same number of classes as a located model
(`fit_mixture(located = TRUE)`): the classes at fixed scores on one
dimension, each indicator with one intercept and one slope on that
score. The located model is the unrestricted one under linear
restrictions, so the two are compared by a likelihood-ratio test and by
BIC (McCutcheon 2002; Lindsay, Clogg & Grego 1991).

## Usage

``` r
types_or_continuum(fit, located = NULL, class_scores = NULL, ...)
```

## Arguments

- fit:

  An unrestricted model from
  [`fit_mixture()`](https://pdvalencia.github.io/mixtureEM/reference/fit_mixture.md),
  measurement only.

- located:

  Optional: the located fit to compare with. By default it is fitted
  here from `fit`'s own call with `located = TRUE`.

- class_scores:

  Passed to the located refit (see
  [`fit_mixture()`](https://pdvalencia.github.io/mixtureEM/reference/fit_mixture.md)).

- ...:

  Further arguments for the located refit (e.g. `constraints`,
  `n_init`).

## Value

An object of class `types_or_continuum`: a list with the two fits, the
comparison table (`table`), the test (`lr`, `df`, `p_value`) and a
one-line `verdict`.

## Details

A significant test (and a lower BIC for the unrestricted model) says the
class profiles differ in ways one dimension cannot carry: the classes
are types. A test that does not reject (and a lower BIC for the located
model) says one dimension is enough: the classes are points on a
continuum, from low to high, and a single score summarises them. With
two classes and one slope per item the two models are the same model,
and there is nothing to test.

## References

McCutcheon, A. L. (2002). Basic concepts and procedures in single- and
multiple-group latent class analysis. In J. A. Hagenaars & A. L.
McCutcheon (Eds.), *Applied Latent Class Analysis* (pp. 56-88).
Cambridge University Press.

Lindsay, B., Clogg, C. C., & Grego, J. (1991). Semiparametric estimation
in the Rasch model and related exponential response models, including a
simple latent class model for item analysis. *Journal of the American
Statistical Association*, 86, 96-107.

## See also

[`vignette("types_or_continuum")`](https://pdvalencia.github.io/mixtureEM/articles/types_or_continuum.md)
for three worked examples and how to read the printout.

## Examples

``` r
# \donttest{
set.seed(1)
g <- sample(c(-1, 0, 1), 400, TRUE)
X <- sapply(c(-1, -0.5, 0, 0.5, 1), function(a) rbinom(400, 1, plogis(a + 2 * g)))
fit <- fit_mixture(X, n_classes = 3, measurement = "binary", n_init = 5)
types_or_continuum(fit)
#> =========================================================
#>   TYPES OR A CONTINUUM?  (3 classes)
#> =========================================================
#>   Model                           LL  Npar        BIC
#>   unrestricted (types)     -1181.911    17    2465.68
#>   located (continuum)      -1185.900    12    2443.70
#> 
#>   Likelihood-ratio test: 7.98 on 5 df, p = 0.157
#>   Located classes: score -1 holds 34%; score  0 holds 33%; score  1 holds 33%
#> 
#>   A continuum: one dimension carries the classes, from low to high.
#> =========================================================
# }
```
