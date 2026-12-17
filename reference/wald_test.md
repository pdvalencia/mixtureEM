# Wald Test of Linear Constraints on Model Parameters

Tests a set of linear equality constraints on the estimated parameters
of a fitted model – for example, that a growth-factor mean is the same
in three classes – without refitting the model under the constraints.
The constraints name parameters by label; the labels are those of
[`growth_estimates()`](https://pdvalencia.github.io/mixtureEM/reference/growth_estimates.md)
for a growth model and those of
[`vcov()`](https://pdvalencia.github.io/mixtureEM/reference/vcov.mixture_model.md)
for a model with class predictors (see Details).

## Usage

``` r
wald_test(fit, constraints, rhs = 0, se = c("robust", "hessian", "opg"))
```

## Arguments

- fit:

  A model from
  [`fit_gmm()`](https://pdvalencia.github.io/mixtureEM/reference/fit_gmm.md),
  [`fit_lcga()`](https://pdvalencia.github.io/mixtureEM/reference/fit_lcga.md)
  or
  [`fit_joint_classes()`](https://pdvalencia.github.io/mixtureEM/reference/fit_joint_classes.md)
  (labels as in
  [`joint_coefficients()`](https://pdvalencia.github.io/mixtureEM/reference/joint_coefficients.md)),
  a
  [`fit_lta()`](https://pdvalencia.github.io/mixtureEM/reference/fit_lta.md)
  model with covariates, or a
  [`fit_mixture()`](https://pdvalencia.github.io/mixtureEM/reference/fit_mixture.md)
  model (its class-regression coefficients when it has class predictors,
  its item parameters otherwise).

- constraints:

  A list or matrix of constraints. See Details.

- rhs:

  Numeric, the right-hand side \\r\\: one value per constraint, or a
  single value recycled. Default `0`.

- se:

  For growth models and item parameters, which covariance estimator to
  use: `"robust"` (default), `"hessian"` or `"opg"`, as in
  [`growth_estimates()`](https://pdvalencia.github.io/mixtureEM/reference/growth_estimates.md)
  and
  [`measurement_estimates()`](https://pdvalencia.github.io/mixtureEM/reference/measurement_estimates.md).
  Ignored for models with class predictors, whose covariance is the one
  the model was fitted with (see
  [`vcov()`](https://pdvalencia.github.io/mixtureEM/reference/vcov.mixture_model.md)).

## Value

A one-row data frame of class `mixture_wald` with columns `Wald_Chi2`,
`df`, `p_value` and `Method`, the name of the covariance estimator
behind the statistic.

## Details

Writing the constraints as \\R\theta = r\\, the statistic is \$\$W =
(R\hat\theta - r)^\top (R \hat V R^\top)^{-1} (R\hat\theta - r),\$\$
referred to a chi-squared distribution with as many degrees of freedom
as there are constraints (Wald, 1943). \\\hat V\\ is the estimated
covariance matrix of the parameters.

**Labels.** For a
[`fit_gmm()`](https://pdvalencia.github.io/mixtureEM/reference/fit_gmm.md)
or
[`fit_lcga()`](https://pdvalencia.github.io/mixtureEM/reference/fit_lcga.md)
fit, every row of `growth_estimates(fit)` is one parameter, labelled
`"<parameter>[<item>, <class>]"`: `"growth_mean[intercept, 1]"`,
`"growth_variance[linear, 2]"`, `"residual_variance[t1, 1]"`, and so on.
A parameter constrained equal across classes appears once per class with
the same value, and equating two of its copies is not a constraint at
all. For a mixture model with class predictors the labels are the names
of `vcov(fit)`, `"Class k:predictor"`, which are the multinomial-logit
coefficients relative to the class reported in its `ref_class`
attribute. For a latent transition model with covariates they are the
names of
[`vcov()`](https://pdvalencia.github.io/mixtureEM/reference/vcov.mixture_model.md)
too (`"Initial Status k:term"`, `"Transition to Status k:term"`, ...).

For any other
[`fit_mixture()`](https://pdvalencia.github.io/mixtureEM/reference/fit_mixture.md)
model – a latent class or latent profile model, mixed items, no class
predictors – the parameters are the item parameters of
[`measurement_estimates()`](https://pdvalencia.github.io/mixtureEM/reference/measurement_estimates.md),
on the scale it reports them (a probability, a mean, a variance, a
rate), labelled `"<parameter>[<item>, <class>]"`: `"mean[y1, 2]"`,
`"probability[y4, 1]"`, `"rate[y2, 3]"`, with the category before the
class for a polytomous item (`"probability[y3, 2, 1]"`). So "is item
y1's mean the same in classes 1 and 2?" is
`wald_test(fit, list(c("mean[y1, 1]", "mean[y1, 2]")))`. A binary item's
probability and a count's rate are offered on a second scale as well,
the one the model is linear in: `"logit[y4, 1]"` and
`"log_rate[y2, 3]"`. Equality of two probabilities is the same
hypothesis as equality of their logits, but the Wald statistic is not
invariant to the scale, so in a finite sample the two differ; the logit
and log-rate scales are where such tests are usually stated (and where
the estimates are closer to normal), the probability scale is where a
difference in probabilities is read. For a mean or a variance there is
one scale. A parameter at the edge of its range – a probability at 0 or
1 – has no standard error (see
[`measurement_estimates()`](https://pdvalencia.github.io/mixtureEM/reference/measurement_estimates.md)),
and a constraint involving one is refused.

**Constraints.** Either a list, each element one constraint:

- a pair of labels, `c("a", "b")`, meaning `a - b = 0`;

- a named numeric vector of weights, `c(a = 1, b = -2)`, meaning
  `a - 2 b = rhs`;

or a numeric matrix with one row per constraint whose column names are
labels. Three classes are equal on a parameter when two pairwise
equalities hold, so `list(c("a1", "a2"), c("a2", "a3"))` has 2 degrees
of freedom; a third equality, `c("a1", "a3")`, would add nothing and is
refused as redundant.

**Which test to use.** `wald_test()` answers "are these parameters equal
(or equal to these values)?" for any parameters of the model.
[`analytical_wald_test()`](https://pdvalencia.github.io/mixtureEM/reference/analytical_wald_test.md)
answers the narrower and common question "does this covariate affect
class membership at all?", and needs only the covariate's name; on a
model with class predictors it is the same statistic as `wald_test()`
with every one of that covariate's coefficients set to zero.
[`wald_omnibus_test()`](https://pdvalencia.github.io/mixtureEM/reference/wald_omnibus_test.md)
answers the same question from bootstrapped standard errors, for samples
too small to trust the analytical ones.

Like any Wald test, this one assumes the estimates are near-normal,
which fails near the edge of the parameter space: a variance close to
zero, or a class with very few cases. A likelihood-ratio test of the
constrained model against the free one settles those cases.

## References

Wald, A. (1943). Tests of statistical hypotheses concerning several
parameters when the number of observations is large. *Transactions of
the American Mathematical Society*, *54*(3), 426-482.
[doi:10.1090/S0002-9947-1943-0012401-3](https://doi.org/10.1090/S0002-9947-1943-0012401-3)

## See also

[`growth_estimates()`](https://pdvalencia.github.io/mixtureEM/reference/growth_estimates.md)
for the labels and estimates of a growth model,
[`analytical_wald_test()`](https://pdvalencia.github.io/mixtureEM/reference/analytical_wald_test.md),
[`wald_omnibus_test()`](https://pdvalencia.github.io/mixtureEM/reference/wald_omnibus_test.md).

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
# Do the two classes share their mean slope?
wald_test(fit, list(c("growth_mean[linear, 1]", "growth_mean[linear, 2]")))
#> =========================================================
#>                 WALD TEST (CONSTRAINTS)                  
#> =========================================================
#>   Method    : Sandwich (robust)
#> ---------------------------------------------------------
#>   Wald χ²(1) = 109.120,  p < .001
#> =========================================================
# }
```
