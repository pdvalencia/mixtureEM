# Confidence Intervals for Odds Ratios in a Mixture Model

How much does each predictor change the odds of being in one class
rather than the reference class, and how sure is that? This gives the
odds ratios of the class-prediction coefficients with confidence
intervals, from the variance the model was fitted with (the `se`
argument; see
[covariate_se](https://pdvalencia.github.io/mixtureEM/reference/covariate_se.md)).
The estimator is named in the printed output and in the `method`
attribute of the result. Bootstrapped standard errors from
[`bootstrap_covariates()`](https://pdvalencia.github.io/mixtureEM/reference/bootstrap_covariates.md)
can be supplied instead, which is worth doing in small samples, when
classes overlap heavily, or as a check on the analytical intervals.

## Usage

``` r
# S3 method for class 'mixture_model'
confint(
  object,
  parm = NULL,
  level = 0.95,
  boot_results = NULL,
  ref_class = 1,
  ...
)

# S3 method for class 'joint_classes'
confint(object, parm = NULL, level = 0.95, ...)

# S3 method for class 'lta_model'
confint(object, parm = NULL, level = 0.95, ...)
```

## Arguments

- object:

  A fitted model with class predictors, from
  [`fit_mixture()`](https://pdvalencia.github.io/mixtureEM/reference/fit_mixture.md)`(predictors = )`
  or
  [`add_covariates()`](https://pdvalencia.github.io/mixtureEM/reference/add_covariates.md),
  or a model described under Value.

- parm:

  A specification of which parameters are to be given confidence
  intervals. Currently ignored (intervals are returned for all covariate
  parameters).

- level:

  Numeric. The confidence level. Default is `0.95`.

- boot_results:

  Optional. A list returned by
  [`bootstrap_covariates`](https://pdvalencia.github.io/mixtureEM/reference/bootstrap_covariates.md).
  When provided, bootstrapped standard errors are used. When `NULL`
  (default), the analytical variance stored on the fitted model is used.

- ref_class:

  Integer. The reference latent class. Odds ratios for all other classes
  are expressed relative to this class. Default is `1`.

- ...:

  Currently unused. Present for S3 method compatibility.

## Value

A named list with one data frame per predictor variable (including the
intercept). Each data frame has columns `OR` (odds ratio), `Lower`, and
`Upper` (confidence bounds), with one row per latent class. Values are
returned at full precision and rounded only for display, so
`log(confint(fit)$age$OR)` recovers the log-odds coefficient exactly.

For a latent transition model from
[`fit_lta()`](https://pdvalencia.github.io/mixtureEM/reference/fit_lta.md)
with covariates, and for a
[`fit_joint_classes()`](https://pdvalencia.github.io/mixtureEM/reference/fit_joint_classes.md)
model, the result is instead one data frame with a row per coefficient:
`parameter` (the label of
[`vcov()`](https://pdvalencia.github.io/mixtureEM/reference/vcov.mixture_model.md)
and
[`wald_test()`](https://pdvalencia.github.io/mixtureEM/reference/wald_test.md)),
`estimate` and `se` (logit scale), `lower`, `upper`, and the odds ratio
`OR` with `OR_lower` and `OR_upper`. There `parm` selects rows by label
or position, and the covariance is the one the model was fitted with
(`$se$method`).

## See also

[`coef`](https://pdvalencia.github.io/mixtureEM/reference/coef.mixture_model.md)
for the coefficients themselves, on either scale, and
[`vcov`](https://pdvalencia.github.io/mixtureEM/reference/vcov.mixture_model.md)
for their covariance matrix.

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

# Intervals from the variance the model was fitted with
confint(fit)
#> =========================================================
#>         CONFIDENCE INTERVALS FOR ODDS RATIOS             
#> =========================================================
#> Reference Class : 1
#> Level           : 95%   Method: Bakk-Oberski-Vermunt corrected (robust step 3, hessian step 1)
#> ---------------------------------------------------------
#>                          OR    Lower    Upper
#> 
#> Intercept
#>   Class 1 (Ref)       1.000        -        -
#>   Class 2             0.739    0.047   11.596
#> 
#> age
#>   Class 1 (Ref)       1.000        -        -
#>   Class 2             0.339    0.096    1.203
#> =========================================================

if (FALSE) { # \dontrun{
# Bootstrapped intervals
boot <- bootstrap_covariates(fit, X, Z, n_reps = 200)
confint(fit, boot_results = boot)
} # }
```
