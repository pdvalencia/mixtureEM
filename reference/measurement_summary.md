# Print Measurement Model Parameters

Shows how each class answers the items: the item-response probabilities
for categorical items, the means for continuous ones, the rates for
counts, class by class, beside each item's sample value. Mixed-type
models get one table per type.

For a growth model
([`fit_gmm()`](https://pdvalencia.github.io/mixtureEM/reference/fit_gmm.md)
or
[`fit_lcga()`](https://pdvalencia.github.io/mixtureEM/reference/fit_lcga.md))
the table holds the growth-factor means, their variances and
covariances, the residual variances and the fitted trajectory. A
parameter held equal across classes is repeated once per class rather
than reported once, so the table can be joined to anything else indexed
by class; the printed heading states the constraint.

## Usage

``` r
# S3 method for class 'gmm'
measurement_summary(object, ...)

# S3 method for class 'lcga'
measurement_summary(object, ...)

# S3 method for class 'joint_classes'
measurement_summary(object, ...)

measurement_summary(object, ...)

# Default S3 method
measurement_summary(object, scale = c("probability", "logit", "effect"), ...)
```

## Arguments

- object:

  A fitted model from
  [`fit_mixture()`](https://pdvalencia.github.io/mixtureEM/reference/fit_mixture.md)
  (or
  [`fit_gmm()`](https://pdvalencia.github.io/mixtureEM/reference/fit_gmm.md),
  [`fit_lcga()`](https://pdvalencia.github.io/mixtureEM/reference/fit_lcga.md),
  [`fit_joint_classes()`](https://pdvalencia.github.io/mixtureEM/reference/fit_joint_classes.md)).

- ...:

  Passed to methods.

- scale:

  For categorical items, the scale of the reported parameters:
  `"probability"` (default), `"logit"` or `"effect"` (binary items
  only). Ignored for means and rates. See "Other scales for categorical
  items" below.

## Value

Invisibly, a data frame in long format with one row per item, response
category (polytomous items only, `NA` otherwise), and class: columns
`block` (the type's table in a mixed model, `NA` otherwise), `parameter`
(`"probability"`, `"mean"`, or `"rate"`; for a growth model
`"growth_mean"`, `"growth_variance"`, `"growth_covariance"`,
`"growth_regression"`, `"residual_variance"` or `"fitted"`), `item`,
`category`, `class`, `estimate`, and `overall`. The same numbers are
printed as formatted tables.

`overall` is the observed marginal for the item — the weighted sample
proportion beside a probability, the weighted sample mean beside a mean
or a rate — repeated down the class rows so the frame stays joinable on
`class`. It is what makes a conditional number readable: a class
endorsing an item at .62 is unremarkable when the sample sits at .60 and
is most of what defines the class when the sample sits at .12. It is
`NA`, and the printed column is dropped, for a fit that does not store
its raw indicators or whose item parameters cannot be matched to them by
name.

## Other scales for categorical items

`scale = "logit"` reports
[`qlogis()`](https://rdrr.io/r/stats/Logistic.html) of the probability
table. `scale = "effect"` reports its effect-coded form, an item
intercept plus one deviation per class with the deviations summing to
zero, for readers who think in log-linear terms. `"effect"` is for
binary items only: a polytomous item's effect coding is a modelling
choice (ordinal with fixed scores, one class effect per class, or
nominal, one per category) that the package does not make for you, so a
polytomous item is refused with an error rather than guessed at. The
`overall` column is dropped on both scales, since the observed
proportion has no meaningful transform there.

## Examples

``` r
set.seed(1)
X <- matrix(rbinom(500, 1, 0.5), nrow = 100)
fit <- fit_mixture(X, n_classes = 2, measurement = "binary")
measurement_summary(fit)
#> =========================================================
#>              MEASUREMENT MODEL PARAMETERS                
#> =========================================================
#> 
#> CATEGORICAL PROBABILITIES
#> Indicator            | Overall | Class 1 | Class 2
#> -------------------------------------------------- 
#> Item_1               |   0.480 |   0.253 |   0.799
#> Item_2               |   0.540 |   0.574 |   0.492
#> Item_3               |   0.380 |   0.270 |   0.534
#> Item_4               |   0.430 |   0.495 |   0.339
#> Item_5               |   0.470 |   0.516 |   0.405
#> =========================================================
params <- measurement_summary(fit)   # reuse the table programmatically
#> =========================================================
#>              MEASUREMENT MODEL PARAMETERS                
#> =========================================================
#> 
#> CATEGORICAL PROBABILITIES
#> Indicator            | Overall | Class 1 | Class 2
#> -------------------------------------------------- 
#> Item_1               |   0.480 |   0.253 |   0.799
#> Item_2               |   0.540 |   0.574 |   0.492
#> Item_3               |   0.380 |   0.270 |   0.534
#> Item_4               |   0.430 |   0.495 |   0.339
#> Item_5               |   0.470 |   0.516 |   0.405
#> =========================================================
```
