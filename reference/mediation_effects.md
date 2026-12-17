# Direct and Indirect Effects of the Classes Through a Mediator

How much of the difference between two classes in an outcome runs
through a mediator? For a model fitted with
[`add_outcome()`](https://pdvalencia.github.io/mixtureEM/reference/add_outcome.md)`(mediators = )`,
this splits the difference that belonging to one class rather than
another makes to each distal outcome into the part carried by the
mediator (the indirect effect) and the rest (the direct effect), with
delta-method standard errors.

With `exposure`, for a model fitted with
[`add_outcome()`](https://pdvalencia.github.io/mixtureEM/reference/add_outcome.md)`(predictors = x, covariates = x)`,
the class is the mediator instead: the effect of `x` on each outcome is
split into the part that runs through changing which class people are in
and the part that does not.

## Usage

``` r
mediation_effects(
  fit,
  reference = 1,
  level = 0.95,
  scale = c("difference", "ratio", "odds_ratio"),
  covariates_at = c("means", "average"),
  structure = c("parallel", "serial"),
  exposure = NULL,
  values = NULL
)
```

## Arguments

- fit:

  A model returned by
  [`add_outcome()`](https://pdvalencia.github.io/mixtureEM/reference/add_outcome.md)
  with `mediators` (or with `predictors` and `covariates`, for
  `exposure`), or a fit from
  [`link_models()`](https://pdvalencia.github.io/mixtureEM/reference/link_models.md)
  of two models (see "A latent mediator and a latent outcome"). On a
  link the standard errors follow the link's own `se`.

- reference:

  The class the others are compared with. Default 1.

- level:

  Confidence level of the intervals. Default 0.95.

- scale:

  For a binary outcome: `"difference"` (default; risk differences),
  `"ratio"` (risk ratios) or `"odds_ratio"`. A continuous outcome's
  effects are always differences.

- covariates_at:

  `"means"` (default) evaluates the effects at the covariate means of
  the step-3 sample; `"average"` averages every case's effect over that
  sample. The two agree when the mediator and the outcome are
  continuous.

- structure:

  With several mediators, how the indirect effect is split: `"parallel"`
  (default), one part per mediator, or `"serial"`, one part per path
  along the chain in the order the mediators were given to
  [`add_outcome()`](https://pdvalencia.github.io/mixtureEM/reference/add_outcome.md).
  The fitted model is the same either way; see "Several mediators".

- exposure:

  For the class as the mediator: the name of the predictor of class
  membership whose effect the classes carry (it must also be a covariate
  of the outcome for a direct effect). Required on a
  [`link_models()`](https://pdvalencia.github.io/mixtureEM/reference/link_models.md)
  fit, where it names a covariate in `predictors_initial`. `reference`
  and `structure` do not apply. See "The class as the mediator".

- values:

  With `exposure`: its reference and target values, two numbers.
  Default: a binary exposure's two values, otherwise its mean and one
  standard deviation above it in the step-3 sample.

## Value

A data frame with one row per outcome, comparison and effect: `outcome`,
`comparison`, `effect`, `estimate`, `se`, `z`, `p`, `lower`, `upper`.
For a ratio, `z` and `p` test a ratio of 1 on the log scale.

## The five effects

Write \\\mu_j = a_j + g'\bar z\\ for the mean mediator in class \\j\\ at
the covariate means \\\bar z\\ of the step-3 sample, \\c_j\\ for the
outcome's intercept in class \\j\\ and \\b_j\\ for its slope on the
mediator (one value for every class unless
`mediator_slopes = "class_specific"`). Comparing class \\k\\ with the
reference class \\r\\, the counterfactual effects (Robins & Greenland,
1992; Pearl, 2001; VanderWeele, 2015) are, for a linear outcome and
mediator,

- TE:

  total effect, \\c_k - c_r + b_k\mu_k - b_r\mu_r\\;

- PNDE:

  pure natural direct effect, \\c_k - c_r + (b_k - b_r)\mu_r\\: the
  change if the class changed but the mediator stayed at the level
  typical of the reference class;

- TNIE:

  total natural indirect effect, \\b_k(\mu_k - \mu_r)\\: the change from
  moving the mediator alone, in class \\k\\;

- TNDE:

  total natural direct effect, \\c_k - c_r + (b_k - b_r)\mu_k\\;

- PNIE:

  pure natural indirect effect, \\b_r(\mu_k - \mu_r)\\.

TE = PNDE + TNIE = TNDE + PNIE. With one slope shared by the classes the
two direct effects are equal (\\c_k - c_r\\) and so are the two indirect
ones (\\b(a_k - a_r)\\), the familiar product of coefficients. With
class-specific slopes the class also changes how the mediator acts, and
the decomposition depends on which class's slope is used (Muthén &
Asparouhov, 2015). Because the model is linear, the effects at the
covariate means equal the effects averaged over the sample.

## A binary mediator or outcome

Every effect is a contrast of two counterfactual means, \\Q(k, r) =
E\[Y(k, M(r))\]\\: the mean outcome under class \\k\\'s outcome model
with the mediator distributed as in class \\r\\ (Pearl, 2001; Muthén,
2011; VanderWeele, 2015): \$\$Q(k, r) = \sum\_{m = 0, 1} P(M = m \mid r,
z)\\ E\[Y \mid k, m, z\]\$\$ for a binary mediator, and the same
integral over the normal mediator of class \\r\\ for a continuous one
(40-point Gauss-Hermite quadrature when the outcome is binary; exact
otherwise). For a binary outcome \\E\[Y \mid k, m, z\]\\ is a
probability. Then TE = Q(k,k) - Q(r,r), PNDE = Q(k,r) - Q(r,r), TNIE =
Q(k,k) - Q(k,r), TNDE = Q(k,k) - Q(r,k) and PNIE = Q(r,k) - Q(r,r); with
a linear mediator and outcome these are exactly the formulas above.

A binary outcome's effects are risk differences by default;
`scale = "ratio"` gives risk ratios and `"odds_ratio"` odds ratios,
which multiply (TE = PNDE x TNIE) rather than add (Hammerton et al.,
2024). Their intervals are formed on the log scale.

## Covariates, at their means or averaged

When anything is binary the model is not linear in the covariates, so
the effect at the covariate means (`covariates_at = "means"`, the
default) and the average of every case's effect
(`covariates_at = "average"`, over the step-3 sample, with its weights)
differ. The first is the effect for a case with average covariates; the
second is the effect in the population the sample represents.

## Several mediators

With continuous mediators \\M_1, \ldots, M_P\\ the five effects use all
the mediators at once (TNIE is the change from moving every mediator to
class \\k\\'s level, in class \\k\\), and the rows `IND(...)` split TNIE
into parts that add up to it, each with its own standard error. Both
splits below come from the same fitted model: they answer different
questions about it. Each part uses class \\k\\'s slopes, so the parts
add up to TNIE.

- `structure = "parallel"`:

  One part per mediator, \\b\_{kp}(\mu\_{pk} - \mu\_{pr})\\: the
  outcome's slope on that mediator times how far the class moves it.

- `structure = "serial"`:

  The mediators form a chain in the order given, each regressed on the
  earlier ones (\\M_2 = a^\*\_{2k} + h\_{21} M_1 + \ldots\\). A path
  such as class -\> \\M_1\\ -\> \\M_2\\ -\> Y contributes
  \\(a^\*\_{1k} - a^\*\_{1r})\\ h\_{21}\\ b\_{k2}\\, the product of the
  coefficients along it (Hayes, 2018), and the chain's slopes \\h\\ are
  printed with their standard errors.

A binary outcome's five effects are contrasts of Q(k, r) as above, where
its linear predictor \\b_k'M\\ is normal under class \\r\\'s mediators,
so Q(k, r) is one 40-point Gauss-Hermite integral. Its TNIE is not split
by mediator: through a logistic link the parts do not add up to it on
any scale. The serial slopes are still printed.

With a binary mediator \\B\\ among them, \\\mu\_{Bk}\\ is its
probability of 1 in class \\k\\ (at the covariate means, or averaged
over the sample), and Q(k, r) averages over \\B\\'s values under class
\\r\\, the continuous mediators normal given \\B\\. A continuous outcome
stays linear in the mediators, so `"parallel"` splits TNIE by mediator
as above, \\\mathrm{IND}(B) = b\_{kB}(\mu\_{Bk} - \mu\_{Br})\\ included.
`"serial"` takes one binary mediator at the head of the chain (list it
first in
[`add_outcome()`](https://pdvalencia.github.io/mixtureEM/reference/add_outcome.md)):
the path class -\> \\B\\ -\> \\M\\ -\> Y is \\(\mu\_{Bk} - \mu\_{Br})\\
h\\ b\_{kM}\\, with \\h\\ the slope of \\M\\ on \\B\\ within a class.
With two or more binary mediators only `"parallel"` applies: the second
one's probability moves with the first by an amount that differs between
classes, so the paths would not add up.

## The class as the mediator

With `exposure = "x"` the exposure is a variable `x` that predicts class
membership (`predictors`) and also enters the outcome model
(`covariates`, usually with `slopes = "class_specific"`), and the class
carries part of its effect: `x` moves people between classes, and the
classes differ in their outcomes. Write \\Q(a, b) = \sum_k P(k \mid
x_b)\\ E\[Y \mid k, x_a\]\\ for the mean outcome when the outcome model
is set at exposure value \\x_a\\ and the class sizes at \\x_b\\.
Comparing \\x_1\\ with \\x_0\\, TE = Q(1,1) - Q(0,0), PNDE = Q(1,0) -
Q(0,0) (the classes kept as they are at \\x_0\\), TNIE = Q(1,1) - Q(1,0)
(only the classes move), TNDE = Q(1,1) - Q(0,1) and PNIE = Q(0,1) -
Q(0,0) (Muthén & Asparouhov, 2015; VanderWeele, 2015). For a categorical
outcome \\E\[Y \mid k, x\]\\ is the probability of a category: the
second one for a binary outcome, each one otherwise. Other predictors
and covariates are held at their step-3 means
(`covariates_at = "means"`) or averaged over (`"average"`).

The causal reading needs the classes to be measured after the exposure.
With a randomised exposure and classes measured before it, the
class-specific slopes are the effects of interest instead (see "The
class as a mediator" in
[`add_outcome()`](https://pdvalencia.github.io/mixtureEM/reference/add_outcome.md)).

## A latent mediator and a latent outcome

For a fit from
[`link_models()`](https://pdvalencia.github.io/mixtureEM/reference/link_models.md)
of two models with a covariate `x` in both `predictors_initial` and
`predictors_transition`, the first model's classes are the mediator and
the second model's classes the outcome: `x` changes which class of the
first model people are in, which changes their chances of each class of
the second, and `x` can also act on the second directly. Write \\Q_j(a,
b) = \sum_m P(C_1 = m \mid x_b)\\ P(C_2 = j \mid C_1 = m, x_a)\\ for the
probability of class \\j\\ of the second model when its own regression
is set at \\x_a\\ and the first model's classes at \\x_b\\. The five
effects are the contrasts above, one set per class \\j\\, on the
probability scale (`scale = "ratio"` or `"odds_ratio"` for the others);
TNIE is the change in that probability from moving people between the
first model's classes alone. Because the probabilities of the second
model's classes sum to one, each effect sums to zero over them.

Without `x` in `predictors_transition` the model has no direct path and
the direct effects are zero. Other covariates are held at their step-3
means or averaged over the cases, with the link's weights. The link has
to be `association = "free"`; three or more linked models are not
covered.

## Standard errors and assumptions

The standard errors are the delta method on the step-3 covariance of
every path at once (the class sizes, the mediator's and the outcomes'
equations), so they carry the covariance between the class-to-mediator
and mediator-to-outcome paths and, under `se = "corrected"`, step 1's
uncertainty (see
[covariate_se](https://pdvalencia.github.io/mixtureEM/reference/covariate_se.md)).

The effects rest on the usual assumptions of mediation analysis: no
unmeasured confounding of the class-outcome, class-mediator and
mediator-outcome relations given the covariates. With a latent class as
the exposure the class is not randomised, so the covariates should
include what drives both the mediator and the outcome.

## References

Robins, J. M., & Greenland, S. (1992). Identifiability and
exchangeability for direct and indirect effects. *Epidemiology*, *3*(2),
143–155.
[doi:10.1097/00001648-199203000-00013](https://doi.org/10.1097/00001648-199203000-00013)

Pearl, J. (2001). Direct and indirect effects. In *Proceedings of the
Seventeenth Conference on Uncertainty in Artificial Intelligence* (pp.
411–420). Morgan Kaufmann.

VanderWeele, T. J. (2015). *Explanation in causal inference: Methods for
mediation and interaction*. Oxford University Press.

Muthén, B. (2011). Applications of causally defined direct and indirect
effects in mediation analysis using SEM in Mplus. Technical report.

Hammerton, G., Heron, J., Lewis, K., Tilling, K., & Vansteelandt, S.
(2024). Counterfactual mediation analysis with a latent class exposure.
*Multivariate Behavioral Research*, *59*(4), 818–840.
[doi:10.1080/00273171.2024.2335394](https://doi.org/10.1080/00273171.2024.2335394)

Hayes, A. F. (2018). *Introduction to mediation, moderation, and
conditional process analysis* (2nd ed.). Guilford Press.

Muthén, B., & Asparouhov, T. (2015). Causal effects in mediation
modeling: An introduction with applications to latent variables.
*Structural Equation Modeling*, *22*(1), 12–23.
[doi:10.1080/10705511.2014.935843](https://doi.org/10.1080/10705511.2014.935843)

## See also

[`add_outcome()`](https://pdvalencia.github.io/mixtureEM/reference/add_outcome.md)
(argument `mediators`),
[`link_models()`](https://pdvalencia.github.io/mixtureEM/reference/link_models.md).

## Examples

``` r
set.seed(2)
n  <- 400
cl <- rbinom(n, 1, 0.5) + 1
items <- sapply(1:5, function(j) rbinom(n, 1, c(0.8, 0.2)[cl]))
m  <- c(0, 1)[cl] + rnorm(n)
y  <- 0.3 * (cl == 2) + 0.5 * m + rnorm(n)
fit <- fit_mixture(items, n_classes = 2, measurement = "binary")
med <- add_outcome(fit, y, mediators = m)
#> Using 'BCH' bias correction (set `correction` to override).
mediation_effects(med)
#> Effects of class membership through m (counterfactual; covariates at their means)
#>  outcome   comparison effect estimate    se     z      p 95% lower 95% upper
#>        y Class 2 vs 1     TE    0.734 0.137 5.354 <1e-04     0.465     1.003
#>        y Class 2 vs 1   PNDE    0.302 0.134 2.259  0.024     0.040     0.564
#>        y Class 2 vs 1   TNIE    0.432 0.069 6.304 <1e-04     0.298     0.567
#>        y Class 2 vs 1   TNDE    0.302 0.134 2.259  0.024     0.040     0.564
#>        y Class 2 vs 1   PNIE    0.432 0.069 6.304 <1e-04     0.298     0.567
#> TE = PNDE + TNIE = TNDE + PNIE. See ?mediation_effects.
```
