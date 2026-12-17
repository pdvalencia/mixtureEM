# Growth Mixture Parameter Estimates with Standard Errors

The estimates of a growth model, one row per parameter and class, each
with a standard error, a z statistic and a two-sided p-value. For a
[`fit_gmm()`](https://pdvalencia.github.io/mixtureEM/reference/fit_gmm.md)
fit: the growth-factor means (intercepts, with `growth_predictors`), the
growth-factor regressions, variances and covariances, the residual
variances, the fitted trajectory and the class-size logits. For a
[`fit_lcga()`](https://pdvalencia.github.io/mixtureEM/reference/fit_lcga.md)
fit: each class's growth coefficients on the link scale (logits for
`"binomial"`, log rates for the count families), the residual variance
(`"gaussian"` only), the fitted trajectory on the response scale and the
class-size logits.

Parameters held equal across classes are repeated in each class they are
shared by, with the same standard error, as in
[`measurement_summary()`](https://pdvalencia.github.io/mixtureEM/reference/measurement_summary.md).

## Usage

``` r
growth_estimates(fit, se = c("robust", "hessian", "opg"))
```

## Arguments

- fit:

  A model returned by
  [`fit_gmm()`](https://pdvalencia.github.io/mixtureEM/reference/fit_gmm.md)
  or
  [`fit_lcga()`](https://pdvalencia.github.io/mixtureEM/reference/fit_lcga.md).

- se:

  Which standard errors: `"robust"` (the default), `"hessian"` or
  `"opg"`. See "Which standard errors".

## Value

A data frame with one row per parameter and class: `parameter`
(`"growth_mean"`, `"growth_regression"`, `"growth_variance"`,
`"growth_covariance"`, `"residual_variance"`, `"fitted"`,
`"class_logit"`, `"class_regression"` for `predictors` fitted in one
step, or, for an `outcome` fitted in one step, `"outcome_mean"` and
`"outcome_variance"` (continuous) or `"outcome_logit"` (categorical)),
`item`, `class`, `estimate`, `se`, `z` and `p_value`. The covariance
matrix of the reported parameters is attached as the attribute `"vcov"`.

## Which standard errors

The standard errors come from the fitted model's own log-likelihood and
are carried to the reported scale by the delta method. Three estimators
are offered:

- `"robust"` (the default) is the sandwich \\H^{-1} B H^{-1}\\, where
  \\H\\ is the observed information and \\B\\ the sum over cases of the
  outer product of each case's score (White, 1982). It stays valid when
  the within-class normal model is only approximately right, which for a
  growth mixture is the usual situation: the classes are partly a device
  for describing a non-normal spread of trajectories (Bauer & Curran,
  2003).

- `"hessian"` is \\H^{-1}\\, the textbook maximum-likelihood variance
  when the model is correct.

- `"opg"` is \\B^{-1}\\, which estimates the same quantity as
  `"hessian"` from first derivatives alone.

When the model is right the three agree in large samples; a marked gap
between `"robust"` and the other two is a sign of misspecification. With
`weights` every case's contribution is weighted, and with `cluster` the
scores are summed within clusters before \\B\\ is formed. `"hessian"`
assumes simple random sampling, so under a survey design (unequal
sampling weights, strata or clusters) it is replaced by the design-based
`"robust"`, with a message.

## Priors and estimates at a boundary

The estimates maximise the log-likelihood plus the prior that keeps them
off the edge of the parameter space (`bayes_constants` in
[`fit_gmm()`](https://pdvalencia.github.io/mixtureEM/reference/fit_gmm.md)
and
[`fit_lcga()`](https://pdvalencia.github.io/mixtureEM/reference/fit_lcga.md)),
so the standard errors include the prior's curvature, as in
[`measurement_estimates()`](https://pdvalencia.github.io/mixtureEM/reference/measurement_estimates.md),
and `"robust"` reduces to `"hessian"` when the model holds. Where the
likelihood alone is nearly flat, as in a binary trajectory class whose
probabilities sit close to 0 or 1, this is what keeps the standard
errors finite. With `bayes_constants = 0` they are the textbook
likelihood estimators.

A growth-factor covariance with a negative variance (see `psi` in
[`fit_gmm()`](https://pdvalencia.github.io/mixtureEM/reference/fit_gmm.md))
still gets standard errors; the point is a maximum of the likelihood
like any other. A probability estimated at 0 or 1 is held where it
stopped: its standard error is `NA`, it enters a Wald test as a
constant, and the other standard errors are computed without it. Where a
parameter is not identified by the data, the standard errors are `NA`
and a warning says so.

## Class sizes, predictors and outcomes

The class-size logits are \\\log(\pi_k / \pi_K)\\, so the last class is
the reference. When `predictors` are fitted in one step (`n_steps = 1`),
the class regression takes their place: for each class \\k \< K\\ and
each term, the coefficient of \\\log(\pi_k(x) / \pi_K(x))\\. Any other
reference is a difference of these rows, and its standard error follows
from the attached covariance matrix.

A categorical `outcome` fitted in one step is reported as each class's
log-odds of every category against the lowest one, with the categories
numbered from 1 in increasing order (item `"outcome=2"` is the
second-lowest value); for a binary outcome that is the class's logit of
the higher value. Under `n_steps = 3` the standard errors here are those
of the step-1 model, where the growth parameters are estimated, and the
structural model is reported by the function that fitted it.

## References

White, H. (1982). Maximum likelihood estimation of misspecified models.
*Econometrica*, *50*(1), 1-25.
[doi:10.2307/1912526](https://doi.org/10.2307/1912526)

Louis, T. A. (1982). Finding the observed information matrix when using
the EM algorithm. *Journal of the Royal Statistical Society: Series B*,
*44*(2), 226-233.
[doi:10.1111/j.2517-6161.1982.tb01203.x](https://doi.org/10.1111/j.2517-6161.1982.tb01203.x)

Bauer, D. J., & Curran, P. J. (2003). Distributional assumptions of
growth mixture models: Implications for overextraction of latent
trajectory classes. *Psychological Methods*, *8*(3), 338-363.
[doi:10.1037/1082-989X.8.3.338](https://doi.org/10.1037/1082-989X.8.3.338)

## See also

[`fit_gmm()`](https://pdvalencia.github.io/mixtureEM/reference/fit_gmm.md),
[`fit_lcga()`](https://pdvalencia.github.io/mixtureEM/reference/fit_lcga.md),
[`measurement_summary()`](https://pdvalencia.github.io/mixtureEM/reference/measurement_summary.md).

## Examples

``` r
# \donttest{
set.seed(1)
n <- 400
cls <- rbinom(n, 1, 0.5)
icept <- ifelse(cls == 1, 3, 1) + rnorm(n, 0, 1)
slope <- ifelse(cls == 1, 1.0, 0.2) + rnorm(n, 0, 0.4)
y <- outer(icept, rep(1, 4)) + outer(slope, 0:3) + matrix(rnorm(n * 4, 0, 0.7), n, 4)
fit <- fit_gmm(y, times = 4, n_classes = 2, family = "gaussian",
               n_init = 10, random_state = 1)
est <- growth_estimates(fit)
est[est$parameter == "growth_mean", ]   # each class's intercept and slope
#>     parameter      item class  estimate         se         z       p_value
#> 1 growth_mean intercept     1 1.0172518 0.11680230  8.709176  3.060919e-18
#> 2 growth_mean intercept     2 2.9508743 0.13854361 21.299245 1.153665e-100
#> 3 growth_mean    linear     1 0.1798130 0.05280159  3.405446  6.605599e-04
#> 4 growth_mean    linear     2 0.9978022 0.05352489 18.641837  1.471010e-77
# }
```
