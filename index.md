# mixtureEM

[![Lifecycle:
experimental](https://img.shields.io/badge/lifecycle-experimental-orange.svg)](https://lifecycle.r-lib.org/articles/stages.html#experimental)
[![R-CMD-check](https://github.com/pdvalencia/mixtureEM/actions/workflows/R-CMD-check.yaml/badge.svg)](https://github.com/pdvalencia/mixtureEM/actions/workflows/R-CMD-check.yaml)

Latent class and latent profile analysis for applied researchers.

You already suspect your data holds distinct subgroups — different ways
people respond to a workplace survey, different patterns of health-risk
behavior, different trajectories through an intervention. You know these
hidden subgroups exist; you just need a principled way to coax them out
of the data rather than guessing at cutpoints. **mixtureEM** does that
(Collins & Lanza, 2010), and describes the groups it finds in plain,
reusable output.

- If you have ever run an LCA, assigned everyone to their most likely
  class, and then run ANOVAs or chi-squares on the labels, this package
  exists for you. The step that is easiest to get wrong — relating
  classes to external variables — is the one mixtureEM automates
  correctly, using the bias-adjusted three-step estimators from the
  methodological literature (Bakk et al., 2014; Vermunt, 2010).
- If you have never run an LCA, this package exists for you too. Every
  step ships with a sensible default, and the output reads like the
  table you would put in a paper, so you do not need the estimation
  theory memorized to get correct answers out.

------------------------------------------------------------------------

## Installation

You can install the development version from GitHub using the
[pak](https://pak.r-lib.org/) package:

``` r

# install.packages("pak")
pak::pkg_install("pdvalencia/mixtureEM")
```

------------------------------------------------------------------------

## Quick start

A complete analysis takes three steps: decide how many classes to keep,
fit the model and describe the classes it finds, and relate those
classes to the variables you actually care about. All three use the
bundled `ventura_leon` data — 16 yes/no infidelity items from 400 young
adults (run
[`?ventura_leon`](https://pdvalencia.github.io/mixtureEM/reference/ventura_leon.md)
for dataset details).

**Step 1: How many classes fit best?**

[`compare_mixtures()`](https://pdvalencia.github.io/mixtureEM/reference/compare_mixtures.md)
fits a range of class counts and reports the information criteria and
diagnostics side by side. At the package’s default twenty random
restarts per class count, six models is real work, so it is shown here
rather than run on every render of this page — the [`class_enumeration`
vignette](https://pdvalencia.github.io/mixtureEM/articles/class_enumeration.html)
walks through reading its output in detail on another dataset:

``` r

library(mixtureEM)
data(ventura_leon)
compare_mixtures(ventura_leon[, 7:22], measurement = "binary", k_range = 1:6)
```

**Step 2: Fit the model and describe the classes.**

Four classes turn out to be the interpretable choice here:

``` r

library(mixtureEM)

items <- ventura_leon[, 7:22]   # the 16 infidelity items
fit <- fit_mixture(items, n_classes = 4, measurement = "binary",
                   n_init = 20, random_state = 1)
class_sizes(fit)
#>   class proportion n_expected n_modal
#> 1     1  0.4277194  171.08777     173
#> 2     2  0.2698367  107.93469     106
#> 3     3  0.1581287   63.25147      63
#> 4     4  0.1443152   57.72607      58
```

``` r

plot(fit, class_labels = c("Fidelity", "Affective interest",
                           "Infidelity", "Sexual desire"))
```

![Item-response probabilities for the four fitted classes across the 16
infidelity items, one line per
class.](reference/figures/README-example-plot-1.png)

**Step 3: Relate the classes to covariates.**

Who ends up in which class?
[`add_covariates()`](https://pdvalencia.github.io/mixtureEM/reference/add_covariates.md)
applies the bias-adjusted three-step correction (Bakk et al., 2014;
Vermunt, 2010) automatically, so the classes you just interpreted do not
shift under you:

``` r

fit_cov <- add_covariates(fit, ~ sex + age, data = ventura_leon)
summary(fit_cov)
#> =========================================================
#>              STRUCTURAL MODEL SUMMARY                    
#> =========================================================
#>   Best solution  : found by 18 of 20 starts
#> Step 1 n           : 400 (complete)
#> Step 3 n           : 400 (complete)
#> (What these counts mean: ?missing_data)
#> 
#> CATEGORICAL LATENT VARIABLE REGRESSION (CLASS PREDICTORS)
#> Reference Class: 1
#> Standard errors: Bakk-Oberski-Vermunt corrected (robust step 3, hessian step 1)
#> ---------------------------------------------------------
#>                               OR         [95% CI]         P-Value
#> 
#> Class 2 ON
#>   Intercept                1.179  [    0.236,     5.891]     0.841
#>   sex.Female               2.641  [    1.106,     6.306]     0.029
#>   age                      0.942  [    0.885,     1.003]     0.061
#> 
#> Class 3 ON
#>   Intercept                0.315  [    0.104,     0.949]     0.040
#>   sex.Female               0.342  [    0.183,     0.640]    < .001
#>   age                      1.033  [    0.997,     1.071]     0.072
#> 
#> Class 4 ON
#>   Intercept                0.247  [    0.078,     0.777]     0.017
#>   sex.Female               0.655  [    0.331,     1.297]     0.225
#>   age                      1.024  [    0.985,     1.064]     0.225
#> 
#> OMNIBUS TEST PER COVARIATE (effect across all classes)
#> ---------------------------------------------------------
#>                          Wald Chi2   df  P-Value
#>   sex                       23.165    3    < .001
#>   age                        9.764    3     0.021
#>   Note: a non-significant test beside large coefficients can be the
#>         Hauck-Donner effect; confirm with wald_omnibus_test().
#> =========================================================
```

> Reading the full item-response table and describing classes by a
> distal outcome are each one function call away too. The
> [`ventura_leon` worked
> example](https://pdvalencia.github.io/mixtureEM/articles/ventura_leon.html)
> walks through all of it on this exact fit.

------------------------------------------------------------------------

## What it covers

| Analysis | Function | Worked example |
|----|----|----|
| Latent class analysis (binary / categorical / count items) | [`fit_mixture()`](https://pdvalencia.github.io/mixtureEM/reference/fit_mixture.md) | [`ventura_leon`](https://pdvalencia.github.io/mixtureEM/articles/ventura_leon.html) |
| Latent profile analysis (continuous items), class enumeration, covariates and distal outcomes | [`fit_mixture()`](https://pdvalencia.github.io/mixtureEM/reference/fit_mixture.md) | [`liang_park_lpa`](https://pdvalencia.github.io/mixtureEM/articles/liang_park_lpa.html) |
| Multiple-group LCA: do the classes mean the same thing in every group before comparing their prevalences? | `fit_mixture(group = )` | [`multiple_group_lca`](https://pdvalencia.github.io/mixtureEM/articles/multiple_group_lca.html) |
| Choosing the number of classes (ICs, BLRT, fit diagnostics) | [`compare_mixtures()`](https://pdvalencia.github.io/mixtureEM/reference/compare_mixtures.md), [`blrt()`](https://pdvalencia.github.io/mixtureEM/reference/blrt.md) | [`class_enumeration`](https://pdvalencia.github.io/mixtureEM/articles/class_enumeration.html) |
| Writing a hypothesis into the model: fixed values, equal parameters and mirrored error rates, tested against the unrestricted model | `fit_mixture(constraints = )`, [`lr_test()`](https://pdvalencia.github.io/mixtureEM/reference/lr_test.md) | [`confirmatory_lca`](https://pdvalencia.github.io/mixtureEM/articles/confirmatory_lca.html) |
| Types or a continuum? Located classes that sit on one dimension, against classes free to differ in kind | `fit_mixture(located = TRUE)` | [`types_or_continuum`](https://pdvalencia.github.io/mixtureEM/articles/types_or_continuum.html) |
| When two items agree more than their class explains: finding residual associations and modelling them | [`bivariate_residuals()`](https://pdvalencia.github.io/mixtureEM/reference/bivariate_residuals.md), `fit_mixture(residual_associations = )` | [`residual_associations`](https://pdvalencia.github.io/mixtureEM/articles/residual_associations.html) |
| Predictors of class membership (3-step ML) | [`add_covariates()`](https://pdvalencia.github.io/mixtureEM/reference/add_covariates.md) | [`ventura_leon`](https://pdvalencia.github.io/mixtureEM/articles/ventura_leon.html) |
| Distal outcomes (BCH / ML), alone or together with class predictors; class-specific slopes and which classes differ | [`add_outcome()`](https://pdvalencia.github.io/mixtureEM/reference/add_outcome.md), [`outcome_contrasts()`](https://pdvalencia.github.io/mixtureEM/reference/outcome_contrasts.md) | [`liang_park_lpa`](https://pdvalencia.github.io/mixtureEM/articles/liang_park_lpa.html) |
| Items that work differently for different people (DIF): a covariate acting on the items as well as on the classes | `fit_mixture(predictors_items = )` | [`?fit_mixture`](https://pdvalencia.github.io/mixtureEM/reference/fit_mixture.md) |
| Repeated-measures LCA: trajectory classes over time, e.g. “Stable Low”, “Escalating”, “Persistent” | [`fit_rmlca()`](https://pdvalencia.github.io/mixtureEM/reference/fit_rmlca.md) | [`rmlca`](https://pdvalencia.github.io/mixtureEM/articles/rmlca.html) |
| Latent transition analysis, mover-stayer models: if a child has low alphabet knowledge in the fall, what is the probability they are reading words by spring? | [`fit_lta()`](https://pdvalencia.github.io/mixtureEM/reference/fit_lta.md) | [`lta`](https://pdvalencia.github.io/mixtureEM/articles/lta.html) |
| Stepwise LTA (two-step, three-step ML or BCH): covariates on the statuses and the transitions, a distal outcome after the last occasion | `fit_lta(n_steps = )` | [`lta`](https://pdvalencia.github.io/mixtureEM/articles/lta.html) |
| Random-intercept LTA: how much of that stability is a stable trait rather than a stage? | `fit_lta(random_intercept = )` | [`rilta`](https://pdvalencia.github.io/mixtureEM/articles/rilta.html) |
| Latent class growth analysis, growth mixture models, for a continuous or binary outcome or for several outcomes at once | [`fit_lcga()`](https://pdvalencia.github.io/mixtureEM/reference/fit_lcga.md), [`fit_gmm()`](https://pdvalencia.github.io/mixtureEM/reference/fit_gmm.md) | [`growth_mixture`](https://pdvalencia.github.io/mixtureEM/articles/growth_mixture.html) |
| Trajectory classes of a count outcome: Poisson, zero-inflated Poisson or negative binomial, and how to choose among them | `fit_lcga(family = )` | [`count_trajectories`](https://pdvalencia.github.io/mixtureEM/articles/count_trajectories.html) |
| Two latent class variables in one model: are two typologies linked, and does a covariate change the link? One step or two | [`fit_joint_classes()`](https://pdvalencia.github.io/mixtureEM/reference/fit_joint_classes.md) | [`joint_classes`](https://pdvalencia.github.io/mixtureEM/articles/joint_classes.html) |
| Profiles of profiles: types found in several domains, then grouped into overall profiles | [`fit_higher_order()`](https://pdvalencia.github.io/mixtureEM/reference/fit_higher_order.md) | [`higher_order`](https://pdvalencia.github.io/mixtureEM/articles/higher_order.html) |
| Mixture regression on long data: classes that differ in how an outcome depends on its predictors, for expectations, events and distal outcomes | [`fit_mixture_regression()`](https://pdvalencia.github.io/mixtureEM/reference/fit_mixture_regression.md) | [`mixture_regression`](https://pdvalencia.github.io/mixtureEM/articles/mixture_regression.html) |
| Linking two different mixture models by the three-step, e.g. early classes predicting later growth classes | [`link_models()`](https://pdvalencia.github.io/mixtureEM/reference/link_models.md) | [`?link_models`](https://pdvalencia.github.io/mixtureEM/reference/link_models.md) |
| Complex survey designs (weights, strata, clusters) | every model | [`survey_lca`](https://pdvalencia.github.io/mixtureEM/articles/survey_lca.html) |
| Growth-model standard errors and tests of equality constraints | [`growth_estimates()`](https://pdvalencia.github.io/mixtureEM/reference/growth_estimates.md), [`wald_test()`](https://pdvalencia.github.io/mixtureEM/reference/wald_test.md) | [`growth_mixture`](https://pdvalencia.github.io/mixtureEM/articles/growth_mixture.html) |
| After the fit: classifying new cases, simulating from the model, merging classes into clusters, class separation | [`predict()`](https://rdrr.io/r/stats/predict.html), [`simulate()`](https://rdrr.io/r/stats/simulate.html), [`merge_classes()`](https://pdvalencia.github.io/mixtureEM/reference/merge_classes.md), [`classification_diagnostics()`](https://pdvalencia.github.io/mixtureEM/reference/classification_diagnostics.md) | [`?predict.mixture_model`](https://pdvalencia.github.io/mixtureEM/reference/predict.mixture_model.md) |
| What the package estimates and why: several maxima and the restarts, the default priors, when it warns, missing data | every model | [`estimation`](https://pdvalencia.github.io/mixtureEM/articles/estimation.html) |
| Writing it up: a methods paragraph, the GRoLTS checklist, measurement standard errors | [`report_methods()`](https://pdvalencia.github.io/mixtureEM/reference/report_methods.md), [`grolts_report()`](https://pdvalencia.github.io/mixtureEM/reference/grolts_report.md), [`measurement_estimates()`](https://pdvalencia.github.io/mixtureEM/reference/measurement_estimates.md) | [`reporting`](https://pdvalencia.github.io/mixtureEM/articles/reporting.html) |

Also included: mixed measurement models (binary + continuous + count
indicators in one model), full-information missing-data handling
everywhere, absolute and local fit diagnostics
([`absolute_fit()`](https://pdvalencia.github.io/mixtureEM/reference/absolute_fit.md),
[`bivariate_residuals()`](https://pdvalencia.github.io/mixtureEM/reference/bivariate_residuals.md)),
classification diagnostics, and standard errors that account for the
classes being estimated rather than observed
([`?covariate_se`](https://pdvalencia.github.io/mixtureEM/reference/covariate_se.md)).

------------------------------------------------------------------------

## Design principles

- **Conceptual workflow.** Choose a model, *then* examine covariates and
  outcomes on that fitted model — `add_covariates(fit, ...)` and
  `add_outcome(fit, ...)` never re-estimate the classes you already
  inspected.
- **Guards against the classify-and-analyze trap.** The most common
  mistake in mixture modeling — one you may already have made without
  realizing it — is assigning each case to its most likely class and
  then running an ordinary ANOVA or chi-square on the labels. That
  ignores classification uncertainty and biases results toward the null.
  Stepwise analyses apply the recommended bias correction and
  uncertainty-aware standard errors unless you say otherwise; where a
  default has a literature, the default follows it.
- **Takes your survey design seriously.** Large surveys are rarely a
  simple random sample. When your data carries sampling weights, strata,
  and clusters, mixtureEM accounts for them — it will not just pretend
  your complex survey is a simple random sample.
- **Readable output, reusable numbers.** Summaries print as formatted
  tables *and* return tidy data frames, not deeply nested lists of
  matrices you have to pick apart by hand.
- **No dependency stack.** Built using base R only, meaning it installs
  cleanly anywhere R does.

------------------------------------------------------------------------

## Citation

If you use mixtureEM in published research, please cite it as:

> Valencia, P. D. (2026). mixtureEM: Latent class and profile analysis
> via mixture modelling (Version 0.7.1.9000) \[R package\].
> <https://github.com/pdvalencia/mixtureEM>

`citation("mixtureEM")` gives the same reference, and a BibTeX entry.

## Acknowledgements

**mixtureEM** draws strong inspiration from the Python package
[**StepMix**](https://github.com/Labo-Lacourse/stepmix), which pioneered
open-source, bias-adjusted multi-step estimation of generalised mixture
models with external variables. If you make use of these methods, please
also consider citing the StepMix paper:

> Morin, S., Legault, R., Laliberte, F., Bakk, Z., Giguère, C.-E., de la
> Sablonnière, R., & Lacourse, E. (2025). StepMix: A Python package for
> pseudo-likelihood estimation of generalised mixture models with
> external variables. *Journal of Statistical Software*, *113*(8), 1–39.
> <https://doi.org/10.18637/jss.v113.i08>

## References

Bakk, Z., Oberski, D. L., & Vermunt, J. K. (2014). Relating latent class
assignments to external variables: Standard errors for correct
inference. *Political Analysis*, *22*(4), 520–540.
<https://doi.org/10.1093/pan/mpu003>

Collins, L. M., & Lanza, S. T. (2010). *Latent class and latent
transition analysis: With applications in the social, behavioral, and
health sciences*. Wiley.

Vermunt, J. K. (2010). Latent class modeling with covariates: Two
improved three-step approaches. *Political Analysis*, *18*(4), 450–469.
<https://doi.org/10.1093/pan/mpq025>
