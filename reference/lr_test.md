# Likelihood-Ratio Test for Two Nested Models

Does freeing some parameters buy a significantly better fit? `lr_test()`
compares a restricted model with a fuller one that contains it, by the
likelihood-ratio difference test, \\-2(\ell_0 - \ell_1)\\ on \\P_1 -
P_0\\ degrees of freedom. It accepts any pair of fits from
[`fit_mixture()`](https://pdvalencia.github.io/mixtureEM/reference/fit_mixture.md),
[`fit_rmlca()`](https://pdvalencia.github.io/mixtureEM/reference/fit_rmlca.md)
or
[`fit_lta()`](https://pdvalencia.github.io/mixtureEM/reference/fit_lta.md)
(and from
[`fit_joint_classes()`](https://pdvalencia.github.io/mixtureEM/reference/fit_joint_classes.md)
and
[`link_models()`](https://pdvalencia.github.io/mixtureEM/reference/link_models.md)).

It is not a test of the number of classes: two models with different
numbers of classes are not nested in the way this test needs. Use
[`blrt()`](https://pdvalencia.github.io/mixtureEM/reference/blrt.md) for
that.

## Usage

``` r
lr_test(restricted, full, scaled = c("auto", "yes", "no"))
```

## Arguments

- restricted:

  The more constrained model (fewer parameters).

- full:

  The less constrained model.

- scaled:

  Whether to apply the scaling correction for weights or survey designs:
  `"auto"` (the default) applies it exactly where it is required, under
  sampling weights or a complex survey design; `"yes"` applies it to an
  unweighted pair as well; `"no"` suppresses it even under weights. See
  "Survey weights and the scaled test".

## Value

A list of class `"lr_test"`, printed as a short report: `statistic` (the
likelihood-ratio statistic, scaled when `scaled` is `TRUE`), `df`,
`p_value`, `ll_restricted` and `ll_full`, `params_restricted` and
`params_full`, `scaled` (whether the correction was applied),
`statistic_raw` (the unscaled statistic) and `scaling_factor` (the
correction's divisor, `NA` when not applied).

## Details

The models must be nested and fitted to the same data. That is not
checked beyond the parameter counts and sample size, so it remains the
analyst's responsibility.

## Questions it answers

- **Measurement invariance across groups** (Collins & Lanza, 2010, sec.
  5.8): fit
  [`fit_mixture()`](https://pdvalencia.github.io/mixtureEM/reference/fit_mixture.md)
  with `group_effects = "prevalence"` and with `"both"`, and compare.
  This is a cross-sectional test.

- **Equal prevalences across groups** (sec. 5.11): compare
  `group_effects = "none"` against `"prevalence"`.

- **Measurement invariance across time** (sec. 7.11): fit
  [`fit_lta()`](https://pdvalencia.github.io/mixtureEM/reference/fit_lta.md)
  with `measurement_invariance = "full"` and `"none"` and compare.

- **The same question before any transitions are modelled**: the
  configural against the invariant measurement model, with the occasions
  unlinked, which is how a three-step analysis settles invariance before
  step 3 (Nylund-Gibson, Arch & Carter, 2026). A three-step fit's
  `$step1` is exactly that model, so fit
  [`fit_lta()`](https://pdvalencia.github.io/mixtureEM/reference/fit_lta.md)
  with `n_steps = 3` and `measurement_invariance = "full"` and `"none"`,
  and test `lr_test(fit_full$step1, fit_none$step1)`. With `"none"` the
  step-1 model is one free latent class model per occasion; with
  `"full"` the item probabilities are shared, so the degrees of freedom
  are the item parameters freed at every occasion after the first.

- **A time-homogeneous transition matrix** (sec. 7.14): fit
  [`fit_lta()`](https://pdvalencia.github.io/mixtureEM/reference/fit_lta.md)
  with `transition_invariance = "full"` and `"none"`.

- **Whether two latent class variables are associated** (Hagenaars,
  1993): fit
  [`fit_joint_classes()`](https://pdvalencia.github.io/mixtureEM/reference/fit_joint_classes.md)
  with `association = "none"` and `"free"`. Whether a covariate
  moderates that association: the same model with the covariate acting
  on `y` in common and by `x` class (`y_effects`).

- **Whether two separately fitted classifications are related**: link
  the same models with
  [`link_models()`](https://pdvalencia.github.io/mixtureEM/reference/link_models.md)
  twice, with `association = "none"` and `"free"`, and test the pair.
  Two links are tested only when they were built from the same models
  with the same weights and design; a link is never tested beside
  another kind of fit.

## Stepwise fits

A three-step fit (`fit_lta(n_steps = 3)`) reports the log-likelihood of
its third step, which models the assigned statuses rather than the
items, so it is refused beside a one- or two-step fit. Two three-step
fits are tested only when their third steps saw the same data: the same
assigned statuses and the same classification-error matrices.

A two-step fit (`n_steps = 2`, or
[`add_covariates()`](https://pdvalencia.github.io/mixtureEM/reference/add_covariates.md)
with `n_steps = 2`) holds the measurement model at its step-1 estimate,
and its log-likelihood is the joint one at that fixed block. Two such
fits are tested when they share the measurement model: two structural
models built on the same step-1 fit, or a class-predictor model beside
that step-1 fit itself, which is the model with every predictor's
coefficient at zero. A pair that does not share the measurement model is
refused.

## When the fuller model fits worse

Because `full` strictly nests `restricted`, its log-likelihood can never
be genuinely lower. If it comes out that way here, the `full` model's
random-start search landed on a worse local optimum than the
`restricted` model's did, not a real result. A warning is issued in that
case; refitting `full` with a larger `n_init` is the usual fix. The
other cause is a `restricted` fit on a degenerate solution (a class
variance near zero) that outscores the full model without describing the
data better: compare the fitted variances of the two models.

A fit whose class variance has collapsed (it carries the degeneracy
warning of
[`fit_mixture()`](https://pdvalencia.github.io/mixtureEM/reference/fit_mixture.md),
or a growth model's boundary flag) is also warned about: its
log-likelihood is a spike in the likelihood rather than fit to the data,
so the test means nothing in either direction. Refit it with one of the
remedies that warning names, and apply the same remedy to both models,
since a test between fits estimated under different constraints is not a
test of anything.

## Survey weights and the scaled test

Under sampling weights or a complex survey design the log-likelihoods
are pseudo-log-likelihoods, and their difference is not chi-squared on
its own. The test then divides it by the Satorra-Bentler/Asparouhov
scaling factor for the difference of the two models, which
`scaled = "auto"` does whenever either fit needs it. `scaled = "yes"`
applies the same correction to an unweighted pair, which gives the
robust difference test that goes with sandwich standard errors. A
negative scaled statistic means the correction has failed for that pair;
report `statistic_raw` instead.

## References

Collins, L. M., & Lanza, S. T. (2010). *Latent Class and Latent
Transition Analysis: With Applications in the Social, Behavioral, and
Health Sciences*. Wiley.

Hagenaars, J. A. (1993). *Loglinear Models with Latent Variables*. Sage.

Nylund-Gibson, K., Arch, D. A. N., & Carter, D. (2026). Latent
transition analysis with auxiliary variables: A demonstration of the ML
3-step and BCH in Mplus. *The Quantitative Methods for Psychology*,
*22*(1).
[doi:10.20982/tqmp.22.1.p001](https://doi.org/10.20982/tqmp.22.1.p001)

## Examples

``` r
# Do the chances of moving between reading statuses change over time?
# Fit the transitions free at each pair of occasions, and held equal.
items <- ecls_reading[1:300, -1]   # column 1 is `poverty`, not an item
free <- fit_lta(items, n_statuses = 2, times = 4, measurement = "binary",
                n_init = 3, random_state = 1)
same <- fit_lta(items, n_statuses = 2, times = 4, measurement = "binary",
                transition_invariance = "full", n_init = 3,
                random_state = 1)
lr_test(same, free)   # a small p-value says the transitions change
#> 
#> Likelihood-ratio test for nested models
#> ---------------------------------------------------------
#>   Restricted : LL =   -2273.7072   parameters = 13
#>   Full       : LL =   -2194.7677   parameters = 17
#>   -2 x diff  : 157.8789   df = 4   p = < 1e-16
#>   The restriction is rejected: the full model fits significantly better.
#> 
```
