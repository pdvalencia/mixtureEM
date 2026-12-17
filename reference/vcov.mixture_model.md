# Covariance Matrix of the Class-Membership Coefficients

The covariance matrix of the class-prediction coefficients (the
multinomial-logit coefficients of the predictors), so that
`sqrt(diag(vcov(fit)))` gives their standard errors, for reporting or
for pooling estimates. It is the log-scale companion of
[`confint()`](https://pdvalencia.github.io/mixtureEM/reference/confint.mixture_model.md),
which reports intervals on the odds-ratio scale.

The matrix is the one of the `se` setting the model was fitted with (see
[covariate_se](https://pdvalencia.github.io/mixtureEM/reference/covariate_se.md)),
and the `method` attribute names it, exactly as
[`confint()`](https://rdrr.io/r/stats/confint.html) reports it.

## Usage

``` r
# S3 method for class 'mixture_model'
vcov(object, ...)

# S3 method for class 'joint_classes'
vcov(object, ...)

# S3 method for class 'lta_model'
vcov(object, ...)
```

## Arguments

- object:

  A fitted model with class predictors, from
  [`fit_mixture()`](https://pdvalencia.github.io/mixtureEM/reference/fit_mixture.md)`(predictors = )`
  or
  [`add_covariates()`](https://pdvalencia.github.io/mixtureEM/reference/add_covariates.md),
  a latent transition model with covariates, or a
  [`fit_joint_classes()`](https://pdvalencia.github.io/mixtureEM/reference/fit_joint_classes.md)
  model.

- ...:

  Currently unused. Present for S3 method compatibility.

## Value

A square numeric matrix over the free coefficients, of dimension
`(K - 1) * D` where `K` is the number of classes and `D` the number of
predictors including the intercept. Rows and columns are named
`"Class k:predictor"`. The estimator's name is carried in the `method`
attribute and the reference class in `ref_class`.

## Which contrast these are variances of

One class is pinned at zero to identify the model, and the free
coefficients are the other `K - 1` classes relative to **that** class.
Which class it is depends on the fit, because the classes are reordered
by size after estimation, so it is reported in the `ref_class` attribute
rather than fixed. This is not necessarily the same contrast as
[`coef()`](https://rdrr.io/r/stats/coef.html)'s and
[`confint()`](https://rdrr.io/r/stats/confint.html)'s `ref_class`
argument, which defaults to class 1: pair these standard errors with
`coef(fit, exponentiate = FALSE, ref_class = attr(vcov(fit), "ref_class"))`,
whose non-reference rows are then exactly the coefficients they belong
to.

For a latent transition model with covariates the matrix covers the
covariate coefficients
[`lta_covariate_summary()`](https://pdvalencia.github.io/mixtureEM/reference/lta_covariate_summary.md)
prints, labelled `"Initial Status k:term"`,
`"Transition to Status k:term"` (or `"Transition m to Status k:term"`
when the transitions differ by occasion, with `"from Status j"` when the
effects differ by origin) and `"Random intercept:term"`; a coefficient
whose standard error that summary prints as `NA` has `NA` variances. For
a
[`fit_joint_classes()`](https://pdvalencia.github.io/mixtureEM/reference/fit_joint_classes.md)
model it covers the rows of
[`joint_coefficients()`](https://pdvalencia.github.io/mixtureEM/reference/joint_coefficients.md).
In both, the attribute `method` names the estimator.

## See also

[`coef`](https://pdvalencia.github.io/mixtureEM/reference/coef.mixture_model.md),
whose `exponentiate = FALSE` gives the coefficients these are the
variances of, and
[`confint`](https://pdvalencia.github.io/mixtureEM/reference/confint.mixture_model.md).

## Examples

``` r
set.seed(1)
X <- matrix(rbinom(500, 1, 0.5), nrow = 100)
Z <- matrix(rnorm(100), nrow = 100)
colnames(Z) <- "age"
fit <- fit_mixture(X, n_classes = 2, measurement = "binary",
                   predictors = Z, n_init = 5)
#> Using 3-step estimation (set `n_steps` to override).
#> Using 'ML' bias correction (set `correction` to override).
sqrt(diag(vcov(fit)))
#> Class 1:Intercept       Class 1:age 
#>          1.404701          0.645780 
```
