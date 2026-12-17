# Methods for latent transition models with residual associations

A model fitted by
[`fit_lta()`](https://pdvalencia.github.io/mixtureEM/reference/fit_lta.md)
or
[`fit_rmlca()`](https://pdvalencia.github.io/mixtureEM/reference/fit_rmlca.md)
with `residual_associations` has class `"lta_assoc"` and its own
methods: [`print()`](https://rdrr.io/r/base/print.html) and
[`summary()`](https://rdrr.io/r/base/summary.html),
[`logLik()`](https://rdrr.io/r/stats/logLik.html) (and through it
[`AIC()`](https://rdrr.io/r/stats/AIC.html) and
[`BIC()`](https://rdrr.io/r/stats/AIC.html)),
[`vcov()`](https://rdrr.io/r/stats/vcov.html),
[`coef()`](https://rdrr.io/r/stats/coef.html) and
[`predict()`](https://rdrr.io/r/stats/predict.html).
[`predict()`](https://rdrr.io/r/stats/predict.html) returns each case's
posterior status probabilities by occasion (`type = "posterior"`) or the
most probable status at each occasion (`type = "status"`).

## Usage

``` r
# S3 method for class 'joint_assoc'
print(x, digits = 3, ...)

# S3 method for class 'joint_assoc'
summary(object, digits = 3, ...)

# S3 method for class 'lta_assoc'
print(x, digits = 3, ...)

# S3 method for class 'lta_assoc'
summary(object, digits = 3, ...)

# S3 method for class 'lta_assoc'
logLik(object, ...)

# S3 method for class 'lta_assoc'
vcov(object, ...)

# S3 method for class 'lta_assoc'
coef(object, ...)

# S3 method for class 'lta_assoc'
predict(object, newdata = NULL, type = c("posterior", "status"), ...)
```

## Arguments

- digits:

  Number of digits to print.

- ...:

  Ignored.

- object, x:

  A model fitted by
  [`fit_lta()`](https://pdvalencia.github.io/mixtureEM/reference/fit_lta.md)
  or
  [`fit_rmlca()`](https://pdvalencia.github.io/mixtureEM/reference/fit_rmlca.md)
  with `residual_associations`.

- newdata:

  Must be `NULL`: predictions are for the fitted cases.

- type:

  For [`predict()`](https://rdrr.io/r/stats/predict.html): `"posterior"`
  or `"status"`.

## Value

[`print()`](https://rdrr.io/r/base/print.html) and
[`summary()`](https://rdrr.io/r/base/summary.html) return `x` invisibly;
[`logLik()`](https://rdrr.io/r/stats/logLik.html) a `"logLik"` object;
[`vcov()`](https://rdrr.io/r/stats/vcov.html) the covariance matrix of
the free parameters (logits for the probabilities, the association
coefficients as they are); [`coef()`](https://rdrr.io/r/stats/coef.html)
those parameters; [`predict()`](https://rdrr.io/r/stats/predict.html) a
list of case-by-status matrices, one per occasion, or a case-by-occasion
matrix of statuses.

## Details

[`fit_joint_classes()`](https://pdvalencia.github.io/mixtureEM/reference/fit_joint_classes.md)
with `residual_associations` returns a `"joint_assoc"` object, which
inherits these and reads as two class variables:
[`print()`](https://rdrr.io/r/base/print.html) shows the joint class
probabilities and the links,
[`summary()`](https://rdrr.io/r/base/summary.html) adds P(y \| x) and
each variable's item probabilities, and
[`predict()`](https://rdrr.io/r/stats/predict.html) returns the `x` and
`y` posteriors.
