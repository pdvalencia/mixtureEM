# Standard Errors for Covariate Effects in Stepwise Models

How sure can you be of a predictor's effect on class membership when the
classes were estimated first? This page explains the three choices of
the `se` argument of
[`fit_mixture()`](https://pdvalencia.github.io/mixtureEM/reference/fit_mixture.md),
[`add_covariates()`](https://pdvalencia.github.io/mixtureEM/reference/add_covariates.md)
and
[`add_outcome()`](https://pdvalencia.github.io/mixtureEM/reference/add_outcome.md),
and which one to report.

In a stepwise analysis the classes come from step 1 and the predictor
(or outcome) model is fitted afterwards, with the classes held still.
Those classes are estimates, not observed facts. Standard errors that
treat them as known are too small, and the confidence intervals too
narrow. The default, `se = "corrected"`, adds the uncertainty carried
over from step 1.

## Which setting to use

- `"corrected"` (default):

  Sampling variability of the last step plus the uncertainty carried
  over from step 1 (Bakk, Oberski & Vermunt, 2014; Bakk & Kuha, 2018).
  Report this one.

- `"robust"`:

  The last step's sandwich only: the analysis treats the classes from
  step 1 as given. Use it when that is the analysis being reported. Its
  intervals are narrower because it leaves out step 1's uncertainty, not
  because it is more precise.

- `"hessian"`:

  The last step's observed information alone. Not recommended for a
  three-step fit: proportional assignment gives each case one weighted
  record per class (Vermunt, 2010), and only a sandwich accounts for
  that. On a fit with a survey design it is replaced by `"robust"`, with
  a message.

[`summary()`](https://rdrr.io/r/base/summary.html),
[`confint.mixture_model()`](https://pdvalencia.github.io/mixtureEM/reference/confint.mixture_model.md)
and
[`analytical_wald_test()`](https://pdvalencia.github.io/mixtureEM/reference/analytical_wald_test.md)
all print the name of the estimator behind the numbers they show.

## How much it matters

Almost everything depends on how well separated the classes are. A
250-replication coverage study on the design of Bakk et al. (2014)
(`data-raw/covariate_se_simulation.R` in the package sources) gives the
coverage of a nominal 95 percent interval, ranged over six covariate
coefficients:

|                     |                |           |            |               |
|---------------------|----------------|-----------|------------|---------------|
| **design**          | **entropy R2** | **naive** | **robust** | **corrected** |
| n = 500, rho = .80  | .64            | .54 - .88 | .83 - .98  | .92 - .98     |
| n = 500, rho = .90  | .88            | .87 - .94 | .94 - .98  | .94 - .98     |
| n = 2000, rho = .90 | .88            | .87 - .95 | .94 - .97  | .94 - .97     |

The naive column treats each case's class as known (the curvature of the
complete-data likelihood), the mistake the other two avoid. With poorly
separated classes the correction is the difference between an interval
that covers and one that does not, and it matters most for the largest
effects. Once entropy R-squared reaches about .90, the corrected and
robust intervals agree to the third decimal, in line with Bakk et al.'s
finding that with n above 2000 and entropy over .90 no correction is
needed.

One caveat no standard error can fix: at low separation the three-step
*point* estimates are themselves biased, because step 1 underestimates
the classification error (Bakk et al., 2014, discussion). Treat a
covariate coefficient from a model with entropy below about .60 with
suspicion, however wide its interval.

## Three-step formulas

Write \\H_3\\ for the Hessian of the step-3 log-likelihood, \\M\\ for
the outer product of the case-level scores (summed within primary
sampling units and strata when a survey design is attached), and \\H_p\\
for the prior's share of \\H_3\\ (see "The priors" below).

- `"corrected"`:

  The first-order corrected estimator of Bakk et al. (2014, eq. 17),
  \\D_3^\* = D_3 + J D_1 J'\\. \\D_3\\ is the sandwich below, \\D_1\\
  the sampling variance of the step-1 estimates, and \\J = (-H_3)^{-1}
  \partial^2 L_3 / \partial\theta_3 \partial\theta_1'\\ how the step-3
  estimates move when the step-1 estimates move. This is the estimator
  their simulation recommends; the second-order form of their eq. 18
  adds a term that vanishes in large samples.

- `"robust"`:

  \\D_3 = (-H_3)^{-1} (M - H_p) (-H_3)^{-1}\\.

- `"hessian"`:

  \\(-H_3)^{-1}\\.

Under a survey design or sampling weights, step 1 is a pseudo-likelihood
fit just as step 3 is, so \\D_1\\ is step 1's own design sandwich rather
than its inverse information, which would treat every case as an
independent draw.

With `correction = "BCH"` there is no classification table: step 3 is
fitted to the BCH-weighted log-likelihood. `"corrected"` is then that
fit's sandwich, clustered on the case, plus \\J D_1 J'\\, with step 1
reaching step 3 through the BCH weights. `"robust"` and `"hessian"` both
report the case-clustered sandwich alone, because the Hessian of the
weighted fit counts each case fully in every class and is too narrow.
BCH is not recommended for covariates.

Under modal assignment the derivative in \\J\\ holds each case's
assigned class fixed and moves only the classification table built from
it.

## Two-step formulas

A two-step fit (`n_steps = 2`) has no assigned classes and no
classification table: the structural parameters maximise the full
log-likelihood with the measurement parameters held at their step-1
estimate. The three `se` settings select among the
pseudo-maximum-likelihood estimators of Gong and Samaniego (1981), as
written for this case by Bakk and Kuha (2018, eq. 5):

- `"corrected"`:

  \\V = V_2 + V_1\\, where \\V_2 = I\_{22}^{-1}\\ is the inverse
  observed information in the structural parameters and \\V_1 =
  I\_{22}^{-1} I\_{12}' \Sigma\_{11} I\_{12} I\_{22}^{-1}\\ carries the
  sampling variance \\\Sigma\_{11}\\ of the step-1 estimates through the
  cross-information \\I\_{12}\\.

- `"robust"`:

  The sandwich \\V_2 (M - H_p) V_2\\, without the step-1 term.

- `"hessian"`:

  \\V_2\\ alone: what an analysis that treats the step-1 estimate as
  known would report.

The same three settings apply to a class regression and to a distal
outcome. With a distal outcome the step-1 class sizes are not
re-estimated, so their uncertainty is carried over along with that of
the item parameters. Under a survey design or sampling weights,
`"corrected"` measures each step by its own design sandwich.

The step-1 term is not small when the classes are poorly separated. Bakk
and Kuha (2018, Table 2) put the step-2-only standard error at 40 to 60
percent of the whole at entropy R-squared near 0.36, 73 to 88 percent
near 0.65 and 98 to 99 percent near 0.90, with the step-2-only 95
percent intervals covering 77 to 86 percent at the lowest separation.

## The priors

The class regression is fitted with the Dirichlet prior
`bayes_constants$latent` (\\\alpha / K\\ pseudo-cases per class, spread
over the covariate patterns), and step 1 with its own priors. Every
variance on this page is that penalised objective's: the prior's
curvature enters \\H_3\\, \\J\\ and \\D_1\\, and is taken out of the
sandwich's middle once as \\H_p\\. The prior's share shrinks like
\\1/n\\: in a simulation from a fitted three-class model it changed no
coverage at n = 300 or more, and at n = 150 it brought the standard
errors closer to the actual spread of the estimates. With
`bayes_constants = list(latent = 0)` the variances are those of the
plain likelihood.

## When the step-1 term is not available

- With `n_steps = 1` nothing is held fixed: the measurement and
  structural parameters are estimated together, and their standard
  errors come from the whole model's observed information (a sandwich
  under `se = "robust"` or a survey design). There is no step-1 term to
  add.

- The step-1 term needs a measurement model this package can put on an
  unconstrained scale. Binary, polytomous, continuous, count and mixed
  indicators qualify, alone, in time blocks, by group or with item DIF,
  and so do growth models
  ([`fit_gmm()`](https://pdvalencia.github.io/mixtureEM/reference/fit_gmm.md),
  [`fit_lcga()`](https://pdvalencia.github.io/mixtureEM/reference/fit_lcga.md)).
  Where it is not available, `"corrected"` reports the uncorrected
  variance with a warning, and the printed estimator name says so.

## References

Bakk, Z., Oberski, D. L., & Vermunt, J. K. (2014). Relating latent class
assignments to external variables: Standard errors for correct
inference. *Political Analysis*, *22*(4), 520-540.
[doi:10.1093/pan/mpu003](https://doi.org/10.1093/pan/mpu003)

Vermunt, J. K. (2010). Latent class modeling with covariates: Two
improved three-step approaches. *Political Analysis*, *18*(4), 450-469.

Gong, G., & Samaniego, F. J. (1981). Pseudo maximum likelihood
estimation: Theory and applications. *The Annals of Statistics*, *9*(4),
861-869.

Bakk, Z., & Kuha, J. (2018). Two-step estimation of models between
latent classes and external variables. *Psychometrika*, *83*(4),
871-892.
[doi:10.1007/s11336-017-9592-7](https://doi.org/10.1007/s11336-017-9592-7)

## See also

[`fit_mixture()`](https://pdvalencia.github.io/mixtureEM/reference/fit_mixture.md),
[`add_covariates()`](https://pdvalencia.github.io/mixtureEM/reference/add_covariates.md),
[`add_outcome()`](https://pdvalencia.github.io/mixtureEM/reference/add_outcome.md),
[`bootstrap_covariates()`](https://pdvalencia.github.io/mixtureEM/reference/bootstrap_covariates.md),
[`confint.mixture_model()`](https://pdvalencia.github.io/mixtureEM/reference/confint.mixture_model.md),
[`analytical_wald_test()`](https://pdvalencia.github.io/mixtureEM/reference/analytical_wald_test.md)
