# Examine a Distal Outcome on a Fitted Model

Asks whether the classes of a model you have already chosen differ on an
outcome: a mean, a proportion, or a regression of the outcome on
covariates within each class. The classes are taken exactly as fitted,
so adding the outcome cannot change them; the estimates are corrected
for the fact that class membership is never known for certain.

## Usage

``` r
add_outcome(
  fit,
  outcome,
  covariates = NULL,
  outcome_type = c("auto", "continuous", "categorical"),
  slopes = "pooled",
  predictors = NULL,
  variances = c("equal", "class_specific"),
  correction = c("auto", "BCH", "ML", "none"),
  n_steps = c(3, 2),
  se = c("corrected", "robust", "hessian"),
  assignment = c("proportional", "modal"),
  max_iter = 1000,
  data = NULL,
  missing_predictors = c("listwise", "mean", "fiml"),
  distal_on = NULL,
  mediators = NULL,
  mediator_slopes = c("pooled", "class_specific"),
  mediator_type = c("auto", "continuous", "binary"),
  confounders = NULL,
  causal = NULL,
  ...,
  steps = NULL
)
```

## Arguments

- fit:

  A fitted model without an outcome: from
  [`fit_mixture()`](https://pdvalencia.github.io/mixtureEM/reference/fit_mixture.md)
  (or
  [`fit_rmlca()`](https://pdvalencia.github.io/mixtureEM/reference/fit_rmlca.md),
  [`fit_lcga()`](https://pdvalencia.github.io/mixtureEM/reference/fit_lcga.md),
  [`fit_gmm()`](https://pdvalencia.github.io/mixtureEM/reference/fit_gmm.md)),
  or a mixture latent transition model from
  [`fit_lta()`](https://pdvalencia.github.io/mixtureEM/reference/fit_lta.md)
  (`n_classes >= 2` or `mover_stayer = TRUE`, fitted without `distal`);
  see `distal_on`.

- outcome:

  The distal outcome: a numeric vector (continuous) or a
  factor/character/integer vector (categorical), one value per case of
  the data the model was fitted to. A missing value is fine; see
  "Missing outcomes" below.

- covariates:

  Optional covariates that adjust the outcome.

- outcome_type:

  `"auto"` (default) infers the outcome's type from its values; set
  `"continuous"` or `"categorical"` to override.

- slopes:

  When `covariates` are given: `"pooled"` (default) estimates one slope
  per covariate, shared by every class; `"class_specific"` gives every
  covariate its own slope in each class. To let the classes differ on
  some covariates only, name them (`c("age", "sex")` or `~ age + sex`;
  continuous outcomes only). See "Class-specific slopes" below.

- predictors:

  Optional covariates that predict class membership, in any form
  [`add_covariates()`](https://pdvalencia.github.io/mixtureEM/reference/add_covariates.md)
  accepts. The class regression and the outcome are then estimated
  together, so the classes the outcome is compared across are each
  case's predicted ones rather than the overall class sizes. `outcome`
  may then name several outcomes. See "Predictors and outcome together"
  below.

- variances:

  For a continuous outcome: `"equal"` (default) estimates one variance
  shared by the classes; `"class_specific"` one per class. Keep the
  default when a class is small; compare the two by BIC when the classes
  may really differ in spread.

- correction:

  How the third step corrects for classification error: `"auto"`
  (default) uses `"BCH"` for a continuous outcome and `"ML"` for a
  categorical one (Bakk & Vermunt, 2016). `"none"` skips the correction.
  Three-step only.

- n_steps:

  `3` (default) classifies the cases and corrects for the error; `2`
  (Bakk & Kuha, 2018) instead holds the measurement model fixed and
  estimates the outcome model on the full likelihood, with no
  classification step. Both are valid; see "Two steps or three" below.

- se:

  How the standard errors are computed. `"corrected"` (default) also
  counts the uncertainty in the measurement model; `"robust"` is the
  sandwich estimator; `"hessian"` the inverse observed information. Keep
  the default unless you are reproducing a published analysis that used
  another. See "Standard errors" below.

- assignment:

  How each case is placed in a class before the correction:
  `"proportional"` (default) spreads it over the classes by its
  posterior probabilities; `"modal"` puts it wholly in its most likely
  class. Proportional was at least as accurate in every condition Bakk,
  Tekle and Vermunt (2013) simulated, and clearly better when the
  classes are poorly separated; use `"modal"` to reproduce an analysis
  that assigned that way.

- max_iter:

  Maximum iterations for the step-3 estimation.

- data:

  Optional data frame to take the variables from: `outcome` may then be
  a one-sided formula naming one column (`~ bmi`), and `covariates` a
  one-sided formula (interactions included, e.g. `~ age * sex`) or a
  vector of column names.

- missing_predictors:

  What to do with a case missing one of `covariates` or `predictors`:
  `"listwise"` (default) leaves it out of the step-3 model, and
  [`print()`](https://rdrr.io/r/base/print.html) says how many (see
  [missing_data](https://pdvalencia.github.io/mixtureEM/reference/missing_data.md));
  `"mean"` completes the missing value under the class-invariant
  Gaussian marginal of the covariates (for a single covariate, its
  mean); `"fiml"` keeps it, for `predictors` with `correction = "ML"`.
  See "Missing covariates" below.

- distal_on:

  For a latent transition model only, what the outcome is related to:
  `"last"` (the status at the last wave), `"chain"` (the type of change)
  or `"both"`. The default is `"chain"` for a mixture of chains and
  `"last"` otherwise. See "Outcomes on a latent transition model" below.

- mediators:

  The mediator, or mediators, through which the classes may act on
  `outcome`: a vector, a data frame or matrix of several, or a formula
  naming columns of `data`. The model is then class → mediator(s) →
  outcome, in one step-3 model. See "Mediation" below.

- mediator_slopes:

  With `mediators`: whether each outcome's slopes on the mediators are
  `"pooled"` (default; one slope shared by the classes) or
  `"class_specific"` (one per class: the class changes how the mediator
  acts as well as its level).
  [`summary()`](https://rdrr.io/r/base/summary.html) tests whether
  class-specific slopes are equal.

- mediator_type:

  With `mediators`: `"auto"` (default), `"continuous"` or `"binary"`.
  Under `"auto"` a variable with exactly two distinct values is binary
  and anything else numeric is continuous. See "Mediation" below.

- confounders:

  Variables that push people into a class and also move the outcome.
  Giving them turns the analysis into the average causal effect of class
  membership on the outcome. See "The class as a cause of the outcome"
  below.

- causal:

  With `confounders`, the estimator: `"ps_covariate"` (default),
  `"bray"` or `"class_ipw"`. See "The class as a cause of the outcome"
  below.

- ...:

  Currently unused.

- steps:

  Old name of `n_steps`; still accepted.

## Value

A `mixture_model` with the distal-outcome model attached. Use
[`summary()`](https://rdrr.io/r/base/summary.html) for class-specific
means or probabilities and their tests, and
[`outcome_contrasts()`](https://pdvalencia.github.io/mixtureEM/reference/outcome_contrasts.md)
for which classes differ from which, rather than whether any of them do.
With `confounders`, a `causal_outcome` object instead: `$ate` holds each
class's average effect against class 1 with its standard error, `$means`
the outcome's mean (or probability) had everyone been in each class, and
the diagnostics the estimate must be read with: `$overlap`, the range of
each class's propensity (a class some people can hardly be in makes the
effect an extrapolation), and `$balance`, each confounder's standardized
difference between the true classes before and after weighting.
`$propensity_fit` is the propensity model and `$weights` the weights.

## What the three steps are

Step 1 is the model you fitted, on the items alone. Step 2 assigns each
case to the classes, by default spreading it over them by its posterior
probabilities. Step 3 relates the assigned classes to the outcome and
corrects for the cases the assignment puts in the wrong class, so the
class means or probabilities are those of the true classes (Vermunt,
2010; Bakk, Tekle & Vermunt, 2013).

## Two steps or three

Both keep the classes the items define. The three-step classifies the
cases and corrects for the classification error. The two-step
(`n_steps = 2`, Bakk & Kuha, 2018) instead holds `fit`'s measurement
model and class sizes fixed and estimates the outcome model by
maximising the full likelihood, every case's class probabilities
recomputed under the joint model at each iteration: no classification
step, no correction. See `n_steps` in
[`fit_mixture()`](https://pdvalencia.github.io/mixtureEM/reference/fit_mixture.md).
Its standard errors carry step 1's uncertainty under `se = "corrected"`
(Bakk & Kuha, 2018), the class sizes included, with or without
`covariates`; `"hessian"` gives step 2's observed information alone and
`"robust"` its sandwich. `correction` is an error with `n_steps = 2`.

## Class-specific slopes

`slopes` may name some covariates (a character vector, or a one-sided
formula such as `~ loc1 + loc2`), which then get a slope per class while
the rest stay pooled: the class moderates those and only adjusts for the
others. That form is for continuous outcomes only. For a continuous
outcome, `"class_specific"` is the same model as naming every covariate,
and is fitted as one: its standard errors are the sandwich clustered on
the case, and
[`outcome_contrasts()`](https://pdvalencia.github.io/mixtureEM/reference/outcome_contrasts.md)
can compare its slopes. For a categorical outcome,
[`summary()`](https://rdrr.io/r/base/summary.html) tests, for each
covariate, whether its slopes are equal in every class (a Wald test over
all of the outcome's categories at once).

With a continuous outcome, `variances = "equal"` pools every case into
one variance (the residual variance, with `covariates`), the more stable
choice when a class is small; `"class_specific"` is the better
description when the classes really do differ in spread. The two can be
compared by their BIC on the same fit.

## Predictors and outcome together

With `predictors`, the class-membership regression and the outcome are
estimated together in one step-3 model: each case's contribution is
\\\sum_k P(k \mid z) f(y \mid k, x)\\ times the classification-error
term, so the class probabilities the outcome is related to are the
covariate-specific ones rather than the overall class sizes (Vermunt,
2010). Estimated separately, the outcomes and the predictors would each
answer a different question from different class probabilities;
estimated jointly, the paths from the predictors to the classes, from
the classes to each outcome, and from the covariates to each outcome are
adjusted for one another.

`outcome` may then name several distal outcomes (a data frame, or a
formula naming several columns of `data`); each is specified as it would
be on its own, and all share `covariates`. This works with
`correction = "ML"` (the default here) or `"BCH"`, and any `slopes`. The
same variable may be named both in `predictors` and in `covariates`; see
"The class as a mediator" below. `missing_predictors = "fiml"` applies
to `predictors` with `correction = "ML"`: the case is kept and its
contribution averaged over the values the missing predictor could take,
each class weighted by the case's outcome density, as in "Missing
predictors" in
[`add_covariates()`](https://pdvalencia.github.io/mixtureEM/reference/add_covariates.md);
a covariate of the outcome must then be complete.

## Standard errors

`se` governs the covariate part of the third step. `"hessian"` is
replaced by `"robust"`, with a message, on a fit with a survey design.

Under `correction = "BCH"`, every outcome, and a BCH model with
`predictors`, reports a sandwich clustered on the case whatever `se`
says, with `"corrected"` adding step 1's uncertainty. The expanded data
set carries one weighted record per class per case, so a case-clustered
sandwich is the only estimator that prices the information the
correction gives up. A BCH distal outcome fitted without `predictors`
takes the same step-1 term, as the one-block case of the same model.

Under ML with `predictors`, the standard errors are those of the joint
step-3 log-likelihood (`se = "hessian"` for the inverse observed
information, otherwise the sandwich); under BCH the model is fitted to
the BCH-weighted log-likelihood and its standard errors are the
case-clustered sandwich. With `predictors`, under either correction,
`"corrected"` adds the step-1 term of
[covariate_se](https://pdvalencia.github.io/mixtureEM/reference/covariate_se.md)
over the whole joint model, so the outcome blocks carry step 1's
uncertainty too; under BCH it enters through the BCH weights, which are
rebuilt from the moved posteriors, and is added to the case-clustered
sandwich. Under ML, a distal outcome fitted without `predictors`,
continuous or categorical, gets the inverse observed information of step
3 under `"hessian"`, its sandwich under `"robust"`, and the sandwich
plus the same step-1 term under `"corrected"`.
[`summary()`](https://rdrr.io/r/base/summary.html) names the estimator
used.

The step-1 term is first-order: with poorly separated classes (entropy
R-squared below about .70) and a few hundred cases, the corrected BCH
standard errors tend to run wide, by up to about 20% in simulation,
where the sandwich alone runs narrow by about as much; the excess
shrinks as the sample grows.

## Outcomes on a latent transition model

`distal_on` says what the outcome is related to. `"last"` is the status
at the last wave, and the default for a model with one chain of
statuses. It works for a model with a random intercept too, whose
statuses can only be read off the whole fitted model (the factor runs
through every wave), so `n_steps = 2`, BCH and ML all start from that
model's own posteriors (Asparouhov & Muthen, 2021, sec. 10). `"chain"`
(the default with `n_classes >= 2` or `mover_stayer = TRUE`) is the type
of change, the latent class above the chain of statuses (with
`mover_stayer = TRUE`, movers and stayers), so the outcome answers "do
people who change in this way do better or worse later?". `"both"` is
the type of change together with the state at the last wave, one mean
(or probability) per pair; a pair that few cases are likely to occupy
has a very uncertain mean.

The classes are those of `fit`, never moved by the outcome; each case's
chance of belonging to each class (or pair) is what the correction works
from, so everything on this page applies unchanged, `n_steps = 2`
included, and `se = "corrected"` carries the uncertainty of every
parameter of the transition model. `fit_lta(n_steps = 3, distal = )` is
the other route to the state at the last wave, from occasion-by-occasion
classifications.

With covariates or a group on the initial status or the transitions
(`"last"` only: a mixture takes neither), each case's chance of each
last status is its own, given its covariates; BCH and `n_steps = 2` work
from those, and an ML (or uncorrected) step 3, which re-estimates the
status sizes, regresses the last status on the same covariates beside
the outcome. A survey design (`weights`, `strata`, `cluster` on the
transition model) is carried as on any fit: the step-3 sandwiches read
it, and step 1's term is the model-based one. Covariates on the items
(`predictors_items`) are carried too: each case's chance of each last
status already allows for them, and step 1's term includes their slopes.

When the items separate the types of change poorly, the classes held
here can differ from the true ones and the difference is then pulled
towards zero; fitting the outcome in one step (`fit_lta(distal_on = )`)
estimates it better but can find a difference that is not there. "Which
to use" under `distal_on` in
[`fit_lta()`](https://pdvalencia.github.io/mixtureEM/reference/fit_lta.md)
has the simulation and the recommended check. Under ML a lone continuous
outcome's standard errors treat these classes as known (see "Standard
errors"), which on a transition model makes them much too narrow; prefer
BCH or `n_steps = 2`.

## The class as a cause of the outcome

`confounders` are the variables that push people into a class and also
move the outcome (a one-sided formula with `data`, a data frame, a
matrix or a vector; one row per case, no missing values). They turn the
question from "do the classes differ on the outcome?" into "how would
the outcome differ had everyone been in class t rather than class 1?",
the average causal effect of class membership. Each case's propensity,
its probability of each class given the confounders, comes from an
ML-corrected step 3 of class on the confounders with proportional
assignment, as
[`add_covariates()`](https://pdvalencia.github.io/mixtureEM/reference/add_covariates.md)
fits it.

`causal` picks the estimator. `"ps_covariate"` (the default) is
proportional BCH with the propensities, their squares and pairwise
products as covariates of the outcome, the effect averaged over the
sample (Lê, Clouth & Vermunt, 2025). `"bray"` is the generalized
propensity score weight of Bray, Dziak, Patrick and Lanza (2019), one
weight per case,
`1 / sum_t P(class t | confounders) P(class t | items)`, on modal BCH
weights. `"class_ipw"` puts a weight `1 / P(class t | confounders)` on
each case's BCH weight for class t (Lê et al., 2025); its intervals are
much wider and it can fail when a class is small. The weights multiply
the BCH weights after the classification error is corrected, never the
classification table itself.

The outcome is continuous or binary (the effect on the probability of
its second value). For a binary outcome `"ps_covariate"` fits a logit
with one pseudo-case per class (half of each value) so that sparse cells
cannot push a probability to 0 or 1; where a class's BCH-corrected share
of the second value leaves 0-1 it stops and points to
`outcome_type = "continuous"`, the linear probability model.

The default was chosen by simulation (18 conditions, 500 data sets
each): `"ps_covariate"` stayed within a few percent of the true effect
wherever the effect is the same for people with different confounders,
while `"bray"` shrank it 15-30% toward zero at ordinary class
separation; where the effect does differ with the confounders,
`"ps_covariate"` misses, and `"bray"` is the check. Standard errors are
the case-clustered sandwich with the BCH and propensity weights treated
as known, so they leave out step 1's and the propensity model's own
uncertainty and run slightly narrow. On a multiple-group fit, see "On a
multiple-group fit".

## Mediation

Each mediator may be continuous or binary; with several, at least one
must be continuous (the outcomes may be binary too), and `outcome` may
name several outcomes. With several mediators, their order is the order
of a serial chain in
[`mediation_effects()`](https://pdvalencia.github.io/mixtureEM/reference/mediation_effects.md)`(structure = "serial")`;
a binary mediator heads such a chain, so list it first. Under
`mediator_type = "auto"`, a mediator with exactly two distinct values (a
0/1 or two-valued number, a logical, or a two-level factor) is binary;
the outcomes follow the same rule unless `outcome_type` says otherwise
(`"categorical"` makes every outcome binary, `"continuous"` every one
continuous). A binary variable is coded 1 for its larger value, `TRUE`
or its second factor level.

With `variances = "class_specific"`, every class gets its own mediator
residual variance (with several mediators, their residual covariance
matrix) and its own outcomes' residual covariance matrix; the slopes
stay as `mediator_slopes` and `covariates` set them, estimated by
weighting each class by its own precision. Every mediator and outcome
must then be continuous, and
[`mediation_effects()`](https://pdvalencia.github.io/mixtureEM/reference/mediation_effects.md)
splits the indirect effect by mediator (`structure = "parallel"`) only.

With `mediators`, each class has its own mean mediator, and each outcome
its own intercept per class and a slope on the mediator: \$\$M = a_k +
g'z + e_M, \quad Y_j = c\_{jk} + b_j M + d_j'z + e_j,\$\$ with the
covariates `z` (`covariates`, which adjust the mediator and every
outcome, with slopes pooled across classes). The residual variances, and
the outcomes' residual covariances, are shared by the classes. Several
outcomes are modelled together with correlated residuals. Within a class
the mediator and the outcomes are jointly normal, so a case missing the
mediator but not the outcome, or the other way round, is kept and
contributes what it has (full-information maximum likelihood). The class
sizes, or the class regression on `predictors`, are estimated in the
same step 3, under `correction = "BCH"` (the default) or `"ML"`, so the
standard errors of every path, and of
[`mediation_effects()`](https://pdvalencia.github.io/mixtureEM/reference/mediation_effects.md)'s
direct and indirect effects, come from one covariance of the whole
model.

A binary mediator or outcome takes a logistic regression in place of the
linear one: \\\mathrm{logit}\\P(M = 1) = a_k + g'z\\ and
\\\mathrm{logit}\\P(Y_j = 1) = c\_{jk} + b_j M + d_j'z\\. The binary
outcomes are independent of each other and of the continuous ones given
the class, the mediator and the covariates; the continuous outcomes keep
their correlated residuals. A case missing the mediator is still kept: a
binary mediator is summed over its two values, and a continuous one is
integrated out, exactly for the continuous outcomes and by 40-point
Gauss-Hermite quadrature for the binary ones. The logits carry no prior.

**Several mediators.** Each continuous mediator has its own mean per
class and its own covariate slopes, the mediators' residuals are
correlated (one covariance matrix shared by the classes), and each
outcome has a slope on every mediator: \$\$M_p = a\_{pk} + g_p'z + e_p,
\quad Y_j = c\_{jk} + \sum_p b\_{jp} M_p + d_j'z + e_j.\$\$ Letting the
mediators' residuals correlate ("parallel" mediators) and letting each
mediator depend on the earlier ones ("serial" mediators, \\M_2 =
a^\*\_{2k} + h\_{21} M_1 + \ldots\\) are two ways of writing the same
model: both say that within a class the mediators are jointly normal
with class-specific means and a shared covariance matrix, and they have
the same fit. The choice only changes how
[`mediation_effects()`](https://pdvalencia.github.io/mixtureEM/reference/mediation_effects.md)
splits the indirect effect into paths (its `structure` argument).
Missing mediators and outcomes are handled by full-information maximum
likelihood as above. A binary outcome takes the logistic regression
above on all the mediators. A case missing some mediators is still kept:
they are integrated out over their normal distribution given what the
case has, exactly when it has no binary outcome and otherwise by
Gauss-Hermite quadrature (40, 15 or 8 points per missing mediator for
one, two or three of them; a case missing more than three with a binary
outcome is refused).

**A binary mediator among several.** Up to four binary mediators may sit
beside the continuous ones. Each takes a logistic regression on the
class, the covariates and the binary mediators listed before it, and
each continuous mediator is regressed on the binary ones as well:
\$\$\mathrm{logit}\\P(B = 1) = a\_{Bk} + g_B'z, \quad M_p = a\_{pk} +
g_p'z + h_p B + e_p,\$\$ with the slopes \\h\\ shared by the classes. A
binary and a continuous mediator are therefore free to be associated
within a class (no slope is fixed at zero), which plays the part the
correlated residuals play between continuous mediators; the continuous
mediators keep those. The binary mediators are taken first whatever
their order in `mediators`. A case missing a binary mediator is summed
over its two values, and a missing continuous one is integrated out as
above.

## Missing covariates

Under `"listwise"` a case missing a covariate of the outcome, or a class
predictor, is still part of step 1 and of the classification-error table
the correction inverts, and is left out of step 3 only; its class
probabilities stay those of the measurement model. For a covariate of
the outcome, deletion leaves the regression unbiased when whether the
covariate is missing depends on the covariate itself or on the class,
and completing it with the mean does not; when missingness is unrelated
to anything the two agree (Little, 1992). For class predictors see
"Missing predictors" in
[`add_covariates()`](https://pdvalencia.github.io/mixtureEM/reference/add_covariates.md).

## Missing outcomes

A case missing the outcome stays in step 1 and in the
classification-error table, and adds nothing to the outcome's estimates
(under `correction = "ML"` it still informs the class sizes). When
whether the outcome is missing is unrelated to anything, or depends only
on the class, every route is unbiased. When it depends on the indicators
themselves (people who gave certain answers tend to skip the outcome),
the stepwise routes drift once the classes are poorly separated, BCH and
ML in opposite directions: in simulations with two weakly separated
classes and 40% of the outcome missing that way, BCH moved both class
means down by about 0.12 standard deviations and ML moved them up by
0.04-0.08. The one-step model (`n_steps = 1`) uses the indicators and
the outcome together, stays unbiased there, and is the route to use, or
to compare with, when that kind of missingness is plausible.

## The class as a mediator

Naming one variable, say a treatment `x`, both in `predictors` and in
`covariates`, with `slopes = "class_specific"` (or `slopes = "x"`), fits
x → class → outcome together with a direct effect of x on the outcome
that differs by class: `x` moves people between classes (the class
regression), and within each class it has its own effect on the outcome
(the class-specific slopes). Every path is estimated in one step-3
model, so each is adjusted for the others, under ML or BCH (Bolck, Croon
& Hagenaars, 2004; Vermunt, 2010), for a continuous or categorical
outcome. [`summary()`](https://rdrr.io/r/base/summary.html) reports, for
the outcome, whether the effect of `x` differs by class;
[`outcome_contrasts()`](https://pdvalencia.github.io/mixtureEM/reference/outcome_contrasts.md)
with `term = "x"` compares the classes' slopes pair by pair for a
continuous outcome.

A common use is a randomised treatment and classes measured *before*
treatment: the class-specific slope is then the treatment's effect
within each class, answering "who benefits?", and the class regression
on the treatment should be near zero, which is a check on the
randomisation. If the classes are measured after treatment, the
treatment can change who is in which class, and the class becomes a
mediator; the class-specific slopes are then direct effects, and the
class regression is the treatment's effect on the mediator.
[`mediation_effects()`](https://pdvalencia.github.io/mixtureEM/reference/mediation_effects.md)`(exposure = "x")`
then splits the treatment's effect on the outcome into the part that
runs through the classes and the direct part.

## The outcome as a covariate of class membership

Lanza, Tan and Bray (2013) relate classes to a distal outcome
differently: the outcome enters the latent class model as a covariate
predicting class membership, and each class's outcome distribution is
then recovered from that model by Bayes' theorem. Its logistic link
between outcome and class is exactly right only when a continuous
outcome is normal with the same variance in every class. When the
classes differ in spread, its class means are biased, increasingly so as
the variances drift apart, and its interval coverage is low even when
they do not (Bakk & Vermunt, 2016). It also takes one outcome at a time,
and because the outcome helps define the classes, the classes can shift
from one outcome's analysis to the next.

`add_outcome()` answers the same question with the classes held at the
measurement model: `correction = "BCH"`, the default for a continuous
outcome, assumes nothing about the outcome's distribution within a class
and stayed unbiased in every condition Bakk and Vermunt (2016) studied,
unequal variances included; `correction = "ML"`, the default for a
categorical outcome, estimates the class-specific probabilities. An
analysis written for the covariate approach maps one to one: each
outcome is one `add_outcome()` call on the same fit,
[`summary()`](https://rdrr.io/r/base/summary.html) gives the overall
test that the class means or probabilities are equal, and
[`outcome_contrasts()`](https://pdvalencia.github.io/mixtureEM/reference/outcome_contrasts.md)
gives the class-by-class comparisons.

## On a multiple-group fit

When `fit` came from
[`fit_mixture()`](https://pdvalencia.github.io/mixtureEM/reference/fit_mixture.md)
with `group` and `group_effects = "both"` or `"prevalence"`, its classes
have different sizes in each group, and its step 1 already knows them.
Step 3 keeps them: the classes are regressed on the group (and on any
`predictors`) in the same model as the outcome, and the correction uses
one classification table per group, as the classification error differs
by group whenever the measurement model does (Vermunt & Magidson, 2021).
`correction` is `"BCH"` (weights built group by group) or `"ML"`; the
default is the one a lone outcome takes. A predictor missing for some
cases can be integrated out (`missing_predictors = "fiml"`), each case
through its own group's table. The two-step (`n_steps = 2`) holds step
1's items and estimates the group's effect on the classes together with
the outcome, by maximising the full likelihood (Bakk & Kuha, 2018); its
standard errors cover both blocks in one covariance, with step 1's
uncertainty under `se = "corrected"`. Further `predictors` join the
group in the same model. `mediators` work the same way: the class
regression on the group sits in one model with the mediator and the
outcomes, corrected with a table per group (three-step only), and
[`mediation_effects()`](https://pdvalencia.github.io/mixtureEM/reference/mediation_effects.md)
reads the paths as on any fit. `confounders` with `causal` (the class as
a cause of the outcome) take the group as one more confounder: it enters
the propensity model beside the named confounders, the BCH weights come
from one classification table per group, and the effect is averaged over
the whole sample. The group also appears in `$balance`. A multiple-group
fit whose classes have the same size in every group
(`group_effects = "measurement"`) is refused there.
[`add_covariates()`](https://pdvalencia.github.io/mixtureEM/reference/add_covariates.md)'s
`confounders` (a treatment's effect on the classes) work on these fits
too.

## Not supported

`confounders` cannot be combined with `covariates`, `predictors`,
`mediators`, `n_steps = 2` or sampling weights, and works only on a
model from
[`fit_mixture()`](https://pdvalencia.github.io/mixtureEM/reference/fit_mixture.md).
Mediators and outcomes with more than two categories are not available
with `mediators`.

## References

Bray, B. C., Dziak, J. J., Patrick, M. E., & Lanza, S. T. (2019).
Inverse propensity score weighting with a latent class exposure:
Estimating the causal effect of reported reasons for alcohol use on
problem alcohol use 16 years later. *Prevention Science*, *20*(3),
394–406.
[doi:10.1007/s11121-018-0883-8](https://doi.org/10.1007/s11121-018-0883-8)

Lê, T. T., Clouth, F. J., & Vermunt, J. K. (2025). Causal latent class
analysis with distal outcomes: A modified three-step method using
inverse propensity weighting. *Multivariate Behavioral Research*,
*60*(1), 30–60.
[doi:10.1080/00273171.2024.2367485](https://doi.org/10.1080/00273171.2024.2367485)

Asparouhov, T., & Muthen, B. (2021). Auxiliary variables in mixture
modeling: Using the BCH method in Mplus to estimate a distal outcome
model and an arbitrary secondary model. *Mplus Web Notes*, No. 21,
version 11.

Vermunt, J. K. (2010). Latent class modeling with covariates: Two
improved three-step approaches. *Political Analysis*, *18*(4), 450–469.
[doi:10.1093/pan/mpq025](https://doi.org/10.1093/pan/mpq025)

Bakk, Z., & Vermunt, J. K. (2016). Robustness of stepwise latent class
modeling with continuous distal outcomes. *Structural Equation
Modeling*, *23*(1), 20–31.
[doi:10.1080/10705511.2014.955104](https://doi.org/10.1080/10705511.2014.955104)

Bolck, A., Croon, M., & Hagenaars, J. (2004). Estimating latent
structure models with categorical variables: One-step versus three-step
estimators. *Political Analysis*, *12*(1), 3–27.
[doi:10.1093/pan/mph001](https://doi.org/10.1093/pan/mph001)

Bakk, Z., Tekle, F. B., & Vermunt, J. K. (2013). Estimating the
association between latent class membership and external variables using
bias-adjusted three-step approaches. *Sociological Methodology*,
*43*(1), 272–311.
[doi:10.1177/0081175012470644](https://doi.org/10.1177/0081175012470644)

Little, R. J. A. (1992). Regression with missing X's: A review. *Journal
of the American Statistical Association*, *87*(420), 1227–1237.
[doi:10.1080/01621459.1992.10476282](https://doi.org/10.1080/01621459.1992.10476282)

Lanza, S. T., Tan, X., & Bray, B. C. (2013). Latent class analysis with
distal outcomes: A flexible model-based approach. *Structural Equation
Modeling*, *20*(1), 1–26.
[doi:10.1080/10705511.2013.742377](https://doi.org/10.1080/10705511.2013.742377)

## See also

[`outcome_contrasts()`](https://pdvalencia.github.io/mixtureEM/reference/outcome_contrasts.md)
for class-vs-class differences on the outcome;
[`mediation_effects()`](https://pdvalencia.github.io/mixtureEM/reference/mediation_effects.md)
for direct and indirect effects through `mediators`;
[`add_covariates()`](https://pdvalencia.github.io/mixtureEM/reference/add_covariates.md)
for predictors of class membership;
[`fit_mixture()`](https://pdvalencia.github.io/mixtureEM/reference/fit_mixture.md)
to fit the unconditional model.

## Examples

``` r
set.seed(1)
items <- matrix(rbinom(300, 1, 0.5), nrow = 100)
bmi   <- rnorm(100, mean = 25)
fit   <- fit_mixture(items, n_classes = 2, measurement = "binary")
fit_out <- add_outcome(fit, bmi)
#> Outcome treated as continuous (set `outcome_type` to override).
#> Using 'BCH' bias correction (set `correction` to override).
summary(fit_out)
#> =========================================================
#>              STRUCTURAL MODEL SUMMARY                    
#> =========================================================
#>   Best solution  : found by 20 of 20 starts
#> Step 1 n           : 100 (complete)
#> Step 3 n           : 100 (complete)
#> (What these counts mean: ?missing_data)
#> 
#> CONTINUOUS DISTAL OUTCOME (MEANS)
#> Standard errors: Bakk-Oberski-Vermunt corrected (BCH case-clustered sandwich step 3, hessian step 1)
#> ---------------------------------------------------------
#> 
#> Omnibus test (class differences): Wald chi^2(1) = 0.04, p = 0.851
#> 
#>                  Mean       [95% CI]        SE
#>   Class 1       25.063  [24.601, 25.526]     0.236
#>   Class 2       24.967  [24.328, 25.606]     0.326
#> 
#> Pairwise class differences:
#>                     Difference       [95% CI]        P-Value
#>   Class 2 vs 1        -0.096  [-1.105,  0.912]     0.851
#> =========================================================

# The same outcome named in a formula against its data frame
df <- data.frame(bmi = bmi)
fit_out2 <- add_outcome(fit, ~ bmi, data = df)
#> Outcome treated as continuous (set `outcome_type` to override).
#> Using 'BCH' bias correction (set `correction` to override).

if (FALSE) { # \dontrun{
# Class moderates level-of-care while age and gender are only adjusted for:
# a mix of "class_specific" and "pooled" in one model.
fit_mod <- add_outcome(fit, cannabis_days,
                       covariates = data.frame(loc1, loc2, loc3, age, gender),
                       slopes = c("loc1", "loc2", "loc3"))
} # }
```
