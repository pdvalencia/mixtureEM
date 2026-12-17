# Fit a Latent Class or Latent Profile Mixture Model

Finds groups of cases (latent classes, or profiles for continuous items)
that answer a set of items in distinct ways, and estimates how large
each group is and how it answers. Optionally it also relates the classes
to other variables in the same model: `predictors` that explain who
belongs to which class, or a distal `outcome` that differs by class.

## Usage

``` r
fit_mixture(
  indicators = NULL,
  n_classes = 2,
  measurement,
  predictors = NULL,
  data = NULL,
  outcome = NULL,
  outcome_covariates = NULL,
  outcome_type = c("auto", "continuous", "categorical"),
  slopes = "pooled",
  outcome_variances = c("equal", "class_specific"),
  group = NULL,
  group_effects = c("both", "measurement", "prevalence", "none"),
  group_invariant_items = NULL,
  group_invariant_params = NULL,
  group_prevalence_equal = NULL,
  predictors_items = NULL,
  predictors_items_by_class = NULL,
  start_from = NULL,
  target_class = NULL,
  refine_from = NULL,
  variances_equal = NULL,
  constraints = NULL,
  n_steps = 1,
  correction = "none",
  assignment = c("proportional", "modal"),
  n_init = 20,
  max_iter = 1000,
  random_state = NULL,
  order_by_size = TRUE,
  weights = NULL,
  weight_type = c("sampling", "frequency"),
  strata = NULL,
  cluster = NULL,
  refine = TRUE,
  bayes_constants = NULL,
  se = c("corrected", "robust", "hessian"),
  n_cores = .default_n_cores(),
  missing_predictors = c("listwise", "mean", "fiml"),
  X = NULL,
  Y = NULL,
  n_components = NULL,
  structural = NULL,
  ...,
  residual_covariances = NULL,
  covariances_equal = NULL,
  residual_associations = NULL,
  associations_equal = TRUE,
  factors = NULL,
  intercepts_equal = TRUE,
  factor_variances_equal = TRUE,
  loadings_equal = TRUE,
  located = FALSE,
  class_scores = NULL
)
```

## Arguments

- indicators:

  Matrix or data frame of the items that define the classes: one row per
  case, one column per item.

- n_classes:

  Number of classes (or profiles) to estimate.

- measurement:

  What kind of variables the items are; required. One of `"binary"`,
  `"categorical"`, `"continuous"` (or `"gaussian"`) and `"count"` for
  every item, or a named list for a mix, e.g.
  `list(binary = c("q1", "q2"), continuous = "score")`. See "Choosing
  and coding the measurement type" and "Missing data" below.

- predictors:

  Optional covariates that predict class membership, fitted as a
  multinomial regression of the classes on them: a matrix, data frame,
  vector, or a one-sided formula such as `~ grade * factor(year)`
  evaluated in `data`. Prefer the formula: it keeps a factor's dummies
  together as one term. See "Predictors and an outcome" below.

- data:

  Data frame that a formula `predictors` is evaluated in. Ignored
  otherwise.

- outcome:

  Optional distal outcome that differs by class, estimated in the same
  model as the classes. To keep the classes the items alone define, fit
  without it and call
  [`add_outcome()`](https://pdvalencia.github.io/mixtureEM/reference/add_outcome.md)
  instead. See "Predictors and an outcome" below.

- outcome_covariates:

  Optional covariates that adjust the `outcome`.

- outcome_type:

  `"auto"` (default) infers the outcome's type from its values; set
  `"continuous"` or `"categorical"` to override.

- slopes:

  How `outcome_covariates` act: `"pooled"` (default) gives each one
  slope shared by the classes, `"class_specific"` a slope per class for
  every covariate. To let the class moderate some covariates only, name
  them (`c("loc1", "loc2")` or `~ loc1 + loc2`; continuous outcomes
  only).

- outcome_variances:

  For a continuous `outcome`: `"equal"` (default) shares one variance
  (residual variance, with `outcome_covariates`) across the classes;
  `"class_specific"` estimates one per class. As `variances` in
  [`add_outcome()`](https://pdvalencia.github.io/mixtureEM/reference/add_outcome.md).

- group:

  Optional observed grouping variable, such as grade or gender, for a
  multiple-group model (Collins & Lanza, 2010, sec. 5.7-5.12). Unlike
  `predictors`, a group can also change how the classes answer the
  items; `group_effects` says what it may change. See "Multiple-group
  models" below.

- group_effects:

  What the groups may differ in: `"both"` (default) lets class sizes and
  item responses differ (the configural model); `"prevalence"` only the
  class sizes, so the classes mean the same in every group; `"none"`
  ignores the group. Fit `"prevalence"` and `"both"` and compare them
  with
  [`lr_test()`](https://pdvalencia.github.io/mixtureEM/reference/lr_test.md)
  to test measurement invariance. See "Multiple-group models" below.

- group_invariant_items:

  Items (indices or names) held equal across groups even when
  `group_effects` frees the items (partial invariance). `NULL` (default)
  leaves every item free. See "Multiple-group models" below.

- group_invariant_params:

  For continuous items, which kind of parameter is held equal across
  groups for every item: `"means"`, `"covariances"`, or both. `NULL`
  (default) frees everything. Factor mixtures and residual associations
  have their own kinds; see "Multiple-group models" below.

- group_prevalence_equal:

  Classes (numbers, or `TRUE` for all) whose size is held to one value
  across groups. Needs `group_effects` `"prevalence"` or `"both"`;
  `NULL` (default) leaves every class's size free by group. Naming only
  some classes also needs `start_from`. See "Holding class sizes equal
  across groups" below.

- predictors_items:

  Optional direct effects of covariates on items, for testing
  differential item functioning (DIF): a named list mapping an item to a
  one-sided formula or column names in `data`, e.g.
  `list(item3 = ~ female)`. Unlike `predictors`, which changes who is in
  which class, this changes how an item is answered within a class. See
  "Item bias (DIF)" below.

- predictors_items_by_class:

  Names of items in `predictors_items` whose slopes differ by class
  (non-uniform DIF). Every other item gets one slope shared by the
  classes (uniform DIF), the default because a class-specific slope
  needs much more data.

- start_from:

  A fitted model to start from instead of random starts, accepted only
  with `group_prevalence_equal` (pass the unrestricted group fit) or
  `target_class` (pass the fit without predictors where you identified
  the class). No other start is run, so `n_init` is not accepted. See
  "Holding class sizes equal across groups" and "One class against the
  rest" below.

- target_class:

  One class number: the `predictors` then explain membership in that
  class against all the others together, and leave the other classes'
  sizes relative to each other alone (Collins & Lanza, 2010, sec. 6.12).
  Pair it with `start_from`. See "One class against the rest" below.

- refine_from:

  A fitted model of the same shape to continue from: one EM run starts
  at its solution and carries on under this call's `max_iter`. No random
  starts are run, because the search that produced it already ran, so
  `n_init` is not accepted. Not combinable with `start_from`, which
  replaces a search that has not happened; `refine_from` continues one
  that has.

- variances_equal:

  Logical, continuous items only. `TRUE`, the default, gives each item
  one variance shared by the classes, so the classes differ in their
  means only (the conventional latent profile model); `FALSE` lets each
  class have its own. Fit both and compare. See "Equal or class-varying
  variances" below.

- constraints:

  Optional data frame of fixed values and equalities on the item
  parameters, one row per parameter, named as
  [`measurement_estimates()`](https://pdvalencia.github.io/mixtureEM/reference/measurement_estimates.md)
  reports it: `parameter`, `item`, `class`, and either `value` (fix it
  there) or `label` (rows sharing a label are held equal). This is how a
  confirmatory latent class model is written. See "Fixing and equating
  parameters" below.

- n_steps:

  How the classes and the `predictors` or `outcome` are estimated: 1
  (together, in one model), 2 (two-step) or 3 (bias-adjusted
  three-step). Defaults to 3 when `predictors` or `outcome` is given,
  otherwise 1. Use 2 or 3 to keep the classes the items alone define.
  See "Stepwise estimation" below.

- correction:

  Bias correction for the three-step: `"none"`, `"ML"` or `"BCH"`. Left
  unset, ML is used for predictors and categorical outcomes and BCH for
  continuous outcomes.

- assignment:

  How step 1's posteriors become the assigned class whose classification
  error the correction undoes: `"proportional"` (default; each case
  counts in every class by its posterior probability) or `"modal"` (each
  case goes to its most likely class). See
  [`add_covariates()`](https://pdvalencia.github.io/mixtureEM/reference/add_covariates.md).

- n_init, max_iter, random_state, order_by_size, refine:

  The search: `n_init` random starts (default 20; use 50 or more for a
  one-step fit with `predictors` or `outcome`), at most `max_iter` EM
  iterations each (default 1000), `random_state` the seed that makes the
  search reproducible, `order_by_size` whether to number the classes by
  size, and `refine` whether to run a final quasi-Newton refinement. See
  "How many starts" below.

- weights, strata, cluster:

  Optional survey design: sampling `weights`, and `strata` and `cluster`
  identifiers for design-based (linearization) standard errors.

- weight_type:

  What the numbers in `weights` mean. `"sampling"` (default): survey or
  probability weights, saying how much of the population each case
  represents; only their relative sizes matter, so they are rescaled to
  sum to the number of cases. `"frequency"`: counts of identical cases,
  as in a response-pattern table, and the sample size behind AIC and BIC
  is the sum of the counts. The wrong choice changes BIC but not the
  estimates.

- bayes_constants:

  Optional list setting the strength of the weak priors on each block of
  parameters: `latent`, `categorical`, `poisson` and `variances`, each a
  number of pseudo-cases spread over the classes, all `1` by default.
  The defaults are the intended settings; set a constant to `0` for
  plain maximum likelihood on that block, or raise `variances` to rescue
  a collapsed fit. See "Priors" and "Collapsed variances and the spike
  check" below.

- se:

  How standard errors for `predictors` are computed in a two- or
  three-step model: `"corrected"` (default) adds the variance carried
  over from step 1 to the step-3 sandwich (Bakk et al., 2014);
  `"robust"` reports the sandwich alone; `"hessian"` inverts the step-3
  observed information only. See
  [covariate_se](https://pdvalencia.github.io/mixtureEM/reference/covariate_se.md)
  for when each applies and what replaces it.

- n_cores:

  Number of processes to spread the random starts over. `1` (default)
  runs them one after another. Raise it when `n_init` is large or a fit
  is slow; results are identical for every value.
  `options(mixtureEM.n_cores = )` sets it for the session. See "Running
  on several cores" below.

- missing_predictors:

  What to do with a case missing one of `predictors` or
  `outcome_covariates`: `"listwise"` (default) leaves it out of the
  regression, `"mean"` completes it, and `"fiml"` keeps it by
  full-information maximum likelihood (class predictors only). See
  "Missing predictors" below.

- X, Y, n_components, structural:

  Deprecated arguments kept so old scripts run; use `indicators`,
  `n_classes`, `predictors` and `outcome`.

- ...:

  Passed on to the measurement models.

- residual_covariances:

  Within-class covariances between continuous items ("correlated
  residuals"): `"all"` for every pair, one pair as `c("y1", "y2")` or
  `"y1 with y2"`, or a list of pairs. `NULL` (default) keeps each
  class's items independent. Free a pair when
  [`bivariate_residuals()`](https://pdvalencia.github.io/mixtureEM/reference/bivariate_residuals.md)
  flags it. See "Within-class covariances and associations" below.

- covariances_equal:

  Logical: hold the residual covariances equal across classes. Defaults
  to `variances_equal`, so variances and covariances are shared or
  class-varying together; set it apart for a mixed structure, such as
  class-varying variances with one shared covariance, or a covariance
  that differs in sign between classes.

- residual_associations:

  Pairs of categorical items that stay associated within a class (local
  dependence), in the same forms as `residual_covariances`. Needs
  binary, categorical or ordinal items. Choose the pairs with
  [`bivariate_residuals()`](https://pdvalencia.github.io/mixtureEM/reference/bivariate_residuals.md);
  the package never frees one for you. See "Within-class covariances and
  associations" below.

- associations_equal:

  Logical: hold each association equal across classes (the default, and
  the more stable model), or let it differ by class, for an association
  that is strong in one class and absent or reversed in another.

- factors:

  A factor mixture model (mixture confirmatory factor analysis): a named
  list with one element per factor naming the continuous items that load
  on it, e.g.
  `list(F1 = c("y1", "y2", "y3"), F2 = c("y4", "y5", "y6"))`. `NULL`
  (default) fits the latent profile model. Use it to ask whether the
  classes are real groups or slices of a continuum. See "Factor
  mixtures" below.

- intercepts_equal:

  Logical, for a factor mixture: `TRUE` (default) holds the item
  intercepts equal across classes, so the classes differ in their factor
  means (Class 1 the reference at zero); `FALSE` gives each class its
  own intercepts and fixes every factor mean at zero, so the classes
  differ in their item profiles.

- factor_variances_equal:

  Logical, for a factor mixture: hold the factor variances (and, with
  several factors, their covariances) equal across classes (the
  default), or let each class have its own.

- loadings_equal:

  Logical, for a factor mixture: `TRUE` (default) holds the loadings
  equal across classes, so the factors mean the same in every class;
  `FALSE` lets each class have its own, the first item of each factor
  still loading 1. See "Factor mixtures" below.

- located:

  Logical. `TRUE` fits a located (ordered) latent class model: the
  classes sit at fixed scores on one latent dimension, and each item has
  an intercept and a slope on that score instead of a free profile per
  class (McCutcheon 2002; Formann 1992; Heinen 1996). Use
  [`types_or_continuum()`](https://pdvalencia.github.io/mixtureEM/reference/types_or_continuum.md)
  to test it against the unrestricted model. See "Located classes"
  below.

- class_scores:

  With `located = TRUE`, the class scores: `NULL` (default) spaces them
  equally on \[-1, 1\], a number per class fixes them, and `"estimated"`
  (three or more classes) estimates the inner ones. See "Located
  classes" below.

## Value

A fitted `mixture_model` object.

## Choosing and coding the measurement type

`measurement` has no default because a column's storage mode does not
say what it measures: a 1-5 column can be a `"categorical"`,
`"continuous"` or `"count"` indicator, and the classes differ across the
three. Guessing from the data would make a script's meaning depend on
the data it is run on. Leaving the argument out is an error that lists
the types and suggests one from your columns, for you to confirm.

Binary items need not be coded 0/1. A two-level factor or character, a
logical, or any pair of numbers (1/2 is the commonest) is converted,
with a message saying which level became the 1: the reported
probabilities refer to that level.

`"categorical"` expects integer codes 1, 2, 3, ...; add 1 to a 0-based
item. `"count"` fits a Poisson model, one rate per item and class, and
needs non-negative integers.

Items in one `"categorical"` block may have different numbers of
categories; each item is charged for its own, \\K(C_j - 1)\\ parameters
for an item with \\C_j\\ categories. An item's categories are its
highest observed code or, for a factor, its number of levels, whichever
is larger, so an unused factor level stays part of the item. In a
multiple-group or longitudinal model the categories are counted over
every group and occasion together and shared by all of them, so a
category missing from one group is estimated at 0 there rather than
removed. A category with no response at all, or none in a group or
occasion where the item's probabilities are free to differ, gives a
warning naming it.

## Missing data

Nothing needs switching on. An indicator with `NA` is estimated by
full-information maximum likelihood, which assumes the values are
missing at random. Cases missing every indicator are dropped, with a
warning saying how many, except in a one-step fit with an `outcome`: a
case that observes the outcome is part of that model and is kept. The
older `"*_nan"` type spellings are still accepted and give the same fit;
you do not need them.

## Predictors and an outcome

A formula `predictors` lets
[`analytical_wald_test()`](https://pdvalencia.github.io/mixtureEM/reference/analytical_wald_test.md)
test a factor's dummies, or an interaction's columns, as one term; a
hand-built [`model.matrix()`](https://rdrr.io/r/stats/model.matrix.html)
cannot (see `group` for when a hand-built matrix is still needed).

With both `predictors` and an `outcome`, the fit needs `n_steps = 1`:
one model in which the predictors explain class membership and the
classes explain the outcome. Its standard errors come from that whole
model's observed information, or the sandwich under `se = "robust"` or a
survey design. `target_class` works there, and so does
`missing_predictors = "fiml"` for the class predictors (an outcome
covariate must be complete). Not available that way with `group` or
`predictors_items`. For a stepwise estimate, fit the items alone and
call `add_outcome(fit, outcome, predictors = )`.

For a continuous outcome, `slopes = "class_specific"` is the same model
as naming every covariate in `slopes`.

## Multiple-group models

**Choosing `group_effects`.** Pick by the question:

- `"prevalence"`:

  Do the groups differ in *how many* people fall in each class? The
  classes mean the same thing in every group; only their sizes move.
  This is the model most applied analyses want.

- `"both"` (default):

  Does each group need its *own* class solution? Both the class sizes
  and what the classes look like may differ: the configural model.

- `"none"`:

  Ignore the grouping variable when estimating.

- `"measurement"`:

  Frees the item parameters but keeps the class sizes pooled. It answers
  an unusual question; `"both"` is the configural model the invariance
  literature compares against.

**The usual workflow** is to fit `"prevalence"` and `"both"`, both with
`n_steps = 1`, and compare them with
[`lr_test()`](https://pdvalencia.github.io/mixtureEM/reference/lr_test.md).
That is the test of measurement invariance (Collins & Lanza, 2010, sec.
5.8): does letting the classes mean different things in different groups
fit significantly better? If not (the common outcome, and the one you
want), keep `"prevalence"` and report the group differences in class
sizes, which are comparable because the classes are. Comparing `"none"`
with `"prevalence"` tests whether the sizes differ at all (sec. 5.11).

**Partial invariance.** `group_invariant_items` holds whole items equal
across groups (sec. 5.9). For continuous items, `group_invariant_params`
instead holds one kind of parameter equal for every item. This is the
model the latent-profile invariance literature fits: Olivera-Aguilar and
Rikoon's (2018) "unconstrained" model frees the class means across
groups but holds the item variances invariant, that is
`group_invariant_params = "covariances"`, and their invariance test
compares against that model, not the fully heterogeneous one. The two
arguments are alternatives and cannot be combined. Categorical items
have one kind of parameter, so for them only `group_invariant_items` is
offered, except with `residual_associations`, where the kinds are
`"probabilities"` (every item's terms) and `"associations"`. For a
factor mixture (`factors`) the kinds are `"loadings"` (metric
invariance), `"intercepts"` (with `"loadings"`, scalar invariance) and
`"variances"` (the residual variances). With a mixed (`list`)
`measurement`, an item named by position must use its position after the
columns are regrouped by type, in the order the `measurement` list names
them, not the original column order; naming it by column name avoids
this.

**Reading the classes group by group.** Under `"both"` or
`"measurement"` each group's item parameters come from that group's own
cases, so the *class labels* need not line up: "Class 1" in one group
need not be the same kind of class as "Class 1" in another. Read each
group's profile by its item pattern, not by position. The
likelihood-ratio test is unaffected, since it compares total
log-likelihoods. A distal outcome's class means pool the classes as they
are paired across groups, so check the item profiles group by group
before reading them.

**The log-likelihood** is that of the items *given* the group: the
group's own distribution is not modelled and its proportions are not
counted as parameters. The known-class formulation, which treats the
group as a latent class variable observed without error, adds both; a
`group` fit also reports the log-likelihood and parameter count on that
scale, as `metrics$ll_knownclass` and `metrics$n_params_knownclass`. The
difference is a constant and cancels in
[`lr_test()`](https://pdvalencia.github.io/mixtureEM/reference/lr_test.md).

**A covariate whose effect differs by group** (moderation, not just
adjustment) does not need `group`: write the interaction into
`predictors`, e.g. `predictors = ~ grade * factor(year), data = df`, and
leave `group` unset (or use `group_effects = "measurement"` if the item
parameters should also be free by group). A `"prevalence"` or `"both"`
group effect adds the group's own columns to the class regression, so
they would appear twice. A hand-built
`model.matrix(~ grade * factor(year))[, -1]` gives the same model but
loses the link from columns to variables, so
[`analytical_wald_test()`](https://pdvalencia.github.io/mixtureEM/reference/analytical_wald_test.md)
would need each interaction column's name rather than one variable name.

**Do not test "is this class the same size in every group" with
[`analytical_wald_test()`](https://pdvalencia.github.io/mixtureEM/reference/analytical_wald_test.md)
on the group dummies.** That test asks whether a class's log-odds
against the reference class departs from the reference group's, which is
not the same as the class's probability being constant across groups,
and the two can disagree. `group_prevalence_equal` fits the actual
restriction, and
[`lr_test()`](https://pdvalencia.github.io/mixtureEM/reference/lr_test.md)
against the unrestricted fit is the exact test of it.

## Holding class sizes equal across groups

`group_prevalence_equal` gives the named classes one shared prevalence
in every group, while the other classes stay free within each group
(Collins & Lanza's restricted multiple-group models, sec. 5.11-5.12).
Left `NULL`, every class's size is free by group and is fitted as the
ordinary class-membership regression on `group`. The two give the same
fit, but only the regression has the usual Wald-testable coefficients. A
regression coefficient of zero on the group dummies pins a class to the
*reference group*'s prevalence, not to one shared by all groups, so no
coefficient value expresses this restriction. Standard errors are not
produced for the restricted prevalences; compare the fits with
[`lr_test()`](https://pdvalencia.github.io/mixtureEM/reference/lr_test.md).
An out-of-range class number is an error.

Naming only some of the classes needs `start_from`: pass the
unrestricted fit the restricted one will be tested against. The
restricted fit then starts from its item parameters and per-group class
sizes and runs no other start, so `n_init` is not accepted. The reason:
"class *k* has the same size in every group" restricts a *named* class,
and a mixture's classes are named only by their parameters. Relabelling
the classes moves the restriction to another class at the same
likelihood, so the restricted model's best solution is the same
whichever class is named (the cheapest one to freeze), and a random
search finds that every time. The question asks for the solution near
the unrestricted one, which is what a fit started from it returns.
Everywhere else an informed start competes with the random starts rather
than replacing them; this is the exception, and it has to be asked for
by name.

## Multiple groups in steps

Without `n_steps = 1`, a `"prevalence"` or `"both"` fit is a three-step
one. Step 1 is the measurement model with the classes regressed on the
group, so each group's posteriors use that group's class sizes. Step 3
regresses the classes on the group (and any `predictors`) and corrects
with one classification table per group, since classification error
differs by group whenever the measurement model does (Vermunt &
Magidson, 2021); the ML and BCH corrections both work that way. The
two-step (`n_steps = 2`) needs no table: it holds the measurement model
fixed and fits the class regression, group included, on the full
likelihood. `missing_predictors = "fiml"` is not available with such a
fit.

[`add_covariates()`](https://pdvalencia.github.io/mixtureEM/reference/add_covariates.md)
on a group fit adds predictors beside the group, the same model as
`fit_mixture(group = , predictors = )`.
[`add_outcome()`](https://pdvalencia.github.io/mixtureEM/reference/add_outcome.md)
on it relates a distal outcome to the classes with the group kept as a
class predictor, in one step-3 model, so the class sizes stay each
group's. The same model fits in one call with `outcome` and
`n_steps = 1`: the group's dummies join the class regression after any
`predictors`, and items, class regression and outcome are estimated
together. Without `n_steps = 1` a group fit with an `outcome` is refused
and pointed to
[`add_outcome()`](https://pdvalencia.github.io/mixtureEM/reference/add_outcome.md).

## Item bias (DIF)

Each covariate in `predictors_items` shifts the log-odds of endorsing
its item for people in the same class. For an ordinal item it shifts
every cumulative log-odds by the same amount (a proportional-odds
slope), so a positive slope moves answers towards the higher categories.
Binary and ordinal items and one-step fits only; `n_steps` defaults to 1
when `predictors_items` is given. The covariates must be complete and
take few distinct values (see `options(mixtureEM.dif_max_patterns = )`).
The item probabilities the fit reports are those of a case with these
covariates at zero.
[`dif_effects()`](https://pdvalencia.github.io/mixtureEM/reference/dif_effects.md)
reports the slopes; compare nested fits with
[`lr_test()`](https://pdvalencia.github.io/mixtureEM/reference/lr_test.md).

A fit whose `predictors` name only these covariates also serves as step
1 of a three-step analysis:
[`add_covariates()`](https://pdvalencia.github.io/mixtureEM/reference/add_covariates.md)
then corrects with one classification table per covariate value (its
section "When a predictor also acts on the items").

## One class against the rest

With `target_class = k` the class regression is a binomial logistic
regression of "class *k* vs the rest". It is the multinomial regression
with every other class's slopes fixed at zero against a reference class
that is not the target, so the target's slope is the binomial log odds
ratio, the intercepts stay free, and the model has \\(K - 2) \times P\\
fewer parameters than the multinomial one (\\P\\ predictors);
[`lr_test()`](https://pdvalencia.github.io/mixtureEM/reference/lr_test.md)
compares the two. With two classes it changes nothing, since "class *k*
vs the rest" is then the ordinary logit.

Name the class on a fit without predictors, by its item profile, and
pass that fit as `start_from`: the fit starts from its item parameters
and class sizes and keeps its class numbering, so class `k` is still the
class you named. Without `start_from` the random starts decide which
class gets the free slope, and
[`summary()`](https://rdrr.io/r/base/summary.html) says which one did.

This is a one-step fit (`n_steps = 1`, the default here); for the
three-step, pass `target_class` to
[`add_covariates()`](https://pdvalencia.github.io/mixtureEM/reference/add_covariates.md).
It works beside an `outcome` (one step) with the same class regression,
but not with `group`, `predictors_items` or `constraints`.

## Equal or class-varying variances

Holding the variances equal is the default because the unrestricted
normal-mixture likelihood is *unbounded*: put a class mean on any single
data point, shrink that class's variance to zero, and the likelihood
grows without limit. No maximum likelihood estimate then exists, and
what EM reports is a local optimum with no guaranteed properties. Equal
variances bound the likelihood, and that estimator is consistent (Day,
1969; Hathaway, 1985). Free variances also invite classes that describe
non-normality in one population rather than distinct subgroups (Bauer &
Curran, 2003).

The restriction is substantive and testable: fit both and compare rather
than accept either blindly. It is not offered as the *safe* choice but
as the well-posed one. When equal variances are wrong, the model fails
visibly: a class with a genuinely different spread splits in two, and
the comparison with the free model says so. When the free model is wrong
it fails silently, as a boundary solution that gets written up as a
finding.

In a mixed `measurement` (a named list) the setting applies to the
continuous block, with the same default. With `group`,
`group_invariant_params` combines with it to give a variance that is
free across groups but shared by the classes within each.

## Within-class covariances and associations

**Continuous items.** With `residual_covariances`, each class's
covariance matrix is its variances plus the named cells, kept positive
definite; missing values are handled by full-information maximum
likelihood. With `variances_equal` and `covariances_equal` this gives
the four within-class structures over which Masyn (2013) recommends
enumerating the classes: Type 1, variances equal and no covariances (the
default); Type 2, `variances_equal = FALSE`; Type 3,
`residual_covariances = "all"`; Type 4, the same with
`variances_equal = FALSE`. Freeing a pair is the remedy for the
within-class dependence
[`bivariate_residuals()`](https://pdvalencia.github.io/mixtureEM/reference/bivariate_residuals.md)
flags; the other remedy, another class, tends to overstate the number of
classes.

The variance prior (`bayes_constants$variances`) extends to the whole
matrix: alpha / K pseudo-cases per class at the items' observed
variances and zero covariance. It keeps a class with free variances and
covariances from collapsing onto a flat direction of the data;
`bayes_constants = list(variances = 0, latent = 0)` gives plain maximum
likelihood. With the prior off, a start whose class closes in on a
tilted plane of the data (spread along some direction under a tenth of
the sample's) is treated as collapsed and set aside, as a class sitting
on one value is.

[`bivariate_residuals()`](https://pdvalencia.github.io/mixtureEM/reference/bivariate_residuals.md)
then tests the pairs still held at zero.
[`measurement_estimates()`](https://pdvalencia.github.io/mixtureEM/reference/measurement_estimates.md)
reports the covariances (parameter `"covariance"`, item `"y1 with y2"`)
with standard errors, and
[`measurement_summary()`](https://pdvalencia.github.io/mixtureEM/reference/measurement_summary.md)
adds the implied within-class correlations. Class predictors and a
distal outcome work as for any profile model, in one step or three (and
through
[`add_covariates()`](https://pdvalencia.github.io/mixtureEM/reference/add_covariates.md)
and
[`add_outcome()`](https://pdvalencia.github.io/mixtureEM/reference/add_outcome.md)).
Fixed values and equalities go in `constraints`.

With `group` (and `group_effects = "both"` or `"measurement"`) each
group has its own class means and covariance matrices, the settings
above applying inside every group. `group_invariant_params = "means"`
holds the class means equal across groups, `"covariances"` each class's
whole covariance matrix; both together leave only the class sizes free
by group. `group_invariant_items` holds named items equal (an item's
mean and variance, and every freed pair both of whose items are named).
Each group's matrix carries 1 / G of the covariance prior, centred on
every group's data, so the configural model is the groups' own fits side
by side and a model held equal across groups carries the single-group
prior. `measurement_estimates` names the group in its `block` column and
`measurement_summary` prints each group's tables.

In a mixed `measurement`, the covariances are freed inside its one
continuous block, where `variances_equal` applies as usual. Not
available with `group` together with a mixed `measurement`,
`group_prevalence_equal`, `constraints` together with `group` or a mixed
`measurement`, `predictors_items`, `start_from` or `refine_from`, nor in
`compare_mixtures` or `blrt` with a mixed `measurement`.

**Categorical items.** `residual_associations` needs
`measurement = "binary"`, `"categorical"` or `"ordinal"`, or a mixed
`measurement` list whose pairs all lie inside one of its categorical
blocks. A binary pair adds one parameter, the within-class log odds
ratio. An ordinal pair adds one too, the log odds ratio per step up both
items' category codes (the uniform association; Goodman 1979; Asparouhov
& Muthen 2015). A nominal (`"categorical"`) pair adds the full \\(l_1 -
1)(l_2 - 1)\\ table of log odds ratios against the first categories
(Hagenaars 1988). Items joined through shared pairs form one joint
table, which may hold at most 4,096 cells. Missing items are handled by
full-information maximum likelihood, and the categorical prior spreads
its pseudo-cases over the joint table.
[`bivariate_residuals()`](https://pdvalencia.github.io/mixtureEM/reference/bivariate_residuals.md)
names the largest pair and the line that frees it.

With `group` and `group_effects = "both"` or `"measurement"`, each group
has its own copy of the items and their associations;
`group_invariant_params` holds `"probabilities"` (every item's terms)
and/or `"associations"` equal across groups, and `group_invariant_items`
holds whole items (with every pair both of whose items are held).
`constraints` takes rows on the associations (see "Fixing and equating
parameters"). Survey weights, strata and clusters work as for any other
model. [`print()`](https://rdrr.io/r/base/print.html) shows the
associations;
[`measurement_estimates()`](https://pdvalencia.github.io/mixtureEM/reference/measurement_estimates.md)
gives them with standard errors. Not available together with
`predictors_items`, `factors` or `residual_covariances`, nor with
`group` or `constraints` on a mixed `measurement`.

## Factor mixtures

Within each class the items follow a confirmatory factor model, so the
classes need not account for the items' covariation on their own: an
item's response is its intercept plus its loading times the case's
factor score plus a residual, and the factors of a model with several
are correlated. Each item loads on one factor at most (an item left out
of every factor keeps only its intercept and residual variance), and the
first item of each factor loads 1, which sets the factor's scale. Needs
`measurement = "continuous"`; missing values are handled by
full-information maximum likelihood.

The model is the latent profile model's natural rival when the question
is whether the classes are real groups or slices of a continuum (Lubke &
Muthen, 2005); fitting it beside the profile model shows whether a class
count was inflated by forcing the items to be independent within a
class. Its likelihood has many local maxima: check how often the
reported solution was replicated, and raise `n_init` when that is low.

With class-varying loadings (`loadings_equal = FALSE`) and equal
intercepts, which class holds its factor means at zero is part of the
model rather than a labelling (each class's means differ from the
reference's along its own loadings), so the reference stays the class
the search found it in and
[`print()`](https://rdrr.io/r/base/print.html) names it.

The covariance prior of `residual_covariances` applies to each class's
implied covariance matrix;
`bayes_constants = list(variances = 0, latent = 0)` gives plain maximum
likelihood.
[`measurement_estimates()`](https://pdvalencia.github.io/mixtureEM/reference/measurement_estimates.md)
reports the loadings, intercepts, factor means, factor variances and
covariances and residual variances with standard errors, and
[`measurement_summary()`](https://pdvalencia.github.io/mixtureEM/reference/measurement_summary.md)
prints them, always stating what was held equal and fixed.
[`compare_mixtures()`](https://pdvalencia.github.io/mixtureEM/reference/compare_mixtures.md)
enumerates factor mixtures beside the profile models, and
[`blrt()`](https://pdvalencia.github.io/mixtureEM/reference/blrt.md)
bootstraps them. Class predictors, a distal `outcome` (in one, two or
three steps, or added later with
[`add_covariates()`](https://pdvalencia.github.io/mixtureEM/reference/add_covariates.md)
and
[`add_outcome()`](https://pdvalencia.github.io/mixtureEM/reference/add_outcome.md))
and survey designs work as for any other model. Loadings, intercepts and
residual variances can be fixed or held equal with rows of
`constraints`, for instance the same item's loading and intercept tied
across the factors of several waves.

With `group` (and `n_steps = 1`) each group gets its own copy of the
factor model, and class sizes depend on the group. Nothing shared across
groups is the configural model; `group_invariant_params = "loadings"`
the metric one; `c("loadings", "intercepts")` the scalar one, in which
the groups' factor means are compared in every class (the first group's
reference class at zero). Partial invariance is written as rows of
`constraints` with a `group` column. Each group's own fit serves as a
starting point, as for the other multiple-group models.

Not available together with `residual_covariances`,
`group_invariant_items`, `predictors_items`, `start_from` or
`refine_from`, nor with `group` in
[`compare_mixtures()`](https://pdvalencia.github.io/mixtureEM/reference/compare_mixtures.md)
and
[`blrt()`](https://pdvalencia.github.io/mixtureEM/reference/blrt.md).

## Located classes

A binary item's log-odds of a 1 is `a + b * score`; an ordinal item's
log-odds of each category against the one below is `a_c + b * score`
(one slope per item); a categorical item's log-odds of each category
against the first is `a_c + b_c * score`; a continuous item's class mean
is `a + b * score`, with one residual variance per item. Classes are
numbered by their score, lowest first. With the same number of classes
the unrestricted model contains the located one, so the two are compared
by a likelihood-ratio test, which
[`types_or_continuum()`](https://pdvalencia.github.io/mixtureEM/reference/types_or_continuum.md)
runs. With two classes and one slope per item the two are the same
model.

Equally spaced scores (the default -1, 0, 1 for three classes) leave the
fit statistics unchanged whatever the spacing; the intercepts and slopes
depend on it. With `class_scores = "estimated"` the lowest and highest
classes stay at -1 and 1, which only fixes where the dimension starts
and how long it is, and the others are free between them (a
semi-parametric latent trait model; Lindsay, Clogg & Grego 1991; Heinen
1996). Each estimated score adds one parameter. A class that answers
every item the same way can drift towards an end, its slopes growing;
such a fit approaches its maximum without reaching it.

The model's `constraints` table names `parameter = "intercept"` or
`"slope"` and `item` (and `category` for a polytomous item's
intercepts), with a `value` to fix or a `label` to hold equal. Rows
sharing a slope label give a one-parameter (Rasch-type) model, and in a
two-class model with scores -1 and 1 a binary item's intercept fixed at
0 makes its two error rates equal.

## Fixing and equating parameters

**The table.** Each row of `constraints` names one parameter:
`parameter` (for a binary item `"probability"`, the probability of a 1),
`item` (an item name) and `class` (a class number), plus either a
`value` it is fixed at or a `label` shared by every row held equal to
it. Goodman's (1975) all-nothing model fixes one class at 0 on every
item and another at 1; a class with a known profile is fixed at it;
parallel items share one probability within a class; an item that does
not separate two classes is held equal across them.

**What a constraint changes.** A fixed parameter is not estimated, so it
has no standard error, carries no prior, and is not counted in the
number of parameters (nor in BIC or the degrees of freedom); a tie is
one parameter and its members share one standard error.
[`measurement_estimates()`](https://pdvalencia.github.io/mixtureEM/reference/measurement_estimates.md)
marks the rows in its `constrained` column. Because the table names
classes, a constrained fit keeps the class numbering the table gives
them, and `order_by_size` has no effect.
[`blrt()`](https://pdvalencia.github.io/mixtureEM/reference/blrt.md)
refuses a constrained fit, since nothing says which class keeps the
constraints with one class fewer.

**Continuous items.** The parameters are `"mean"` and `"variance"`. A
tied mean is the precision-weighted pooled mean; a constraint on a
variance needs `variances_equal = FALSE`, since the default already
holds every variance equal across the classes. With
`residual_covariances` a freed pair is a parameter too:
`parameter = "covariance"`, the pair in `item` as `"y1 with y2"` (either
order). As for the variances, a covariance is constrained class by class
only with `covariances_equal = FALSE`. Tied means are then pooled with
each class's full covariance matrix as its weight. A fixed variance or
covariance leaves its class's covariance prior in place, since the prior
is a term on the class's whole matrix, not on one cell.

**Nominal items.** A fixed value names its `category`, and the item's
other categories in that class share what is left; a `label` with
`category = NA` holds the item's whole vector of category probabilities
equal across classes.

**Ordered categories.** A categorical item with ordered codes can
instead be constrained through its cumulative logits,
`parameter = "threshold"`: the threshold with `category = m` is
\\\log\[P(y \le m) / P(y \> m)\]\\ in that class, from 1 to the number
of categories less one. With every threshold free this is the same
model; a row fixes one threshold at a `value`, and a `label` holds
thresholds equal across classes, cuts or items, which no row on the
probabilities can say. Fixed thresholds of one item and class must
increase with the cut, and an item is constrained by probability rows or
by threshold rows, not both.
[`measurement_estimates()`](https://pdvalencia.github.io/mixtureEM/reference/measurement_estimates.md)
still reports its probabilities, marked `"threshold"`.

**Count items** (`"count"` or `"negbin"`). The parameter is `"rate"`, a
class's mean count. A tied rate pools its classes' counts; a negative
binomial item keeps its one overdispersion, shared by the classes. A
zero-inflated item (`"zip"`) takes `"rate"`, the mean count of its
at-risk part, and `"inflation"`, the probability that a case in the
class is a structural zero, at least 0 and below 1.

**Mirrored error rates.** A binary item's row may carry `mirror = TRUE`
with a `label`: that cell is then 1 minus the label's value, which is
how an error rate is held equal in both directions (a false 1 where the
class's pattern says 0 as likely as a false 0 where it says 1). A
mirrored label needs at least one plain row.

**Mixed measurement.** Each row applies to the block that holds its
item, exactly as in a model of that type alone; a `label` can join items
of one type only, since different types' parameters are on different
scales.

**Groups.** With `group` on a binary, nominal, continuous or count
model, a `group` column names the group a row is about (a level of the
grouping variable or its number); `NA`, or no `group` column, means
every group. A `label` on such a row, or shared by rows of different
groups, holds the parameter equal across those groups, so partial
invariance and the multiple-group scaling models of Dayton and Macready
(2002) are a few rows. Items in `group_invariant_items` are held equal
across groups in every class; a row naming one group on such an item is
refused. A row `parameter = "prevalence"` with a `class`, a `group` and
a `value` fixes that class's size in that group (needs
`group_effects = "both"` or `"prevalence"`); its other classes share
what is left. A size fixed at 0 is how a class that cannot occur in one
group is written. A row naming one group binds the class with that
number in that group, so which of a group's classes carries which number
is part of the model: the search tries the classes of each group in
other orders, and when the best solution numbers a group's classes
differently from the first group's,
[`print()`](https://rdrr.io/r/base/print.html) says so and pairs them by
their item profiles.

**Factor mixtures.** The parameters are `"loading"` (an item's loading
on its factor; the first item of each factor loads 1 and cannot be
named), `"mean"` (the item's intercept) and `"variance"` (its residual
variance). A row whose `class` is `NA` stands for every class, and so
does any row on a kind of parameter the classes already share (the
loadings unless `loadings_equal = FALSE`, the intercepts unless
`intercepts_equal = FALSE`, the residual variances under
`variances_equal`); a `label` may tie different items, which is how a
loading or intercept is held equal across waves. With `group`, a `group`
column names the group (a level of the grouping variable or its number;
`NA` for every group), so a label shared across groups is a cross-group
equality and partial invariance is a few rows.

**Residual associations.** A freed pair is a parameter too:
`parameter = "association"` with the pair in `item` as `"u1 with u2"`
(either order; one cell of a nominal pair as `"u1 with u2 [2:3]"`, the
whole pair without the brackets). Its `class` matters only with
`associations_equal = FALSE`; otherwise the row fixes or ties the one
association the classes share, and a label shared by two pairs holds
them equal. A `label` on an item's `"probability"` holds the item's
terms equal across the classes (or items) sharing it: for an item in no
pair that is its whole distribution, for a linked item its distribution
given its partners, since a linked item's marginal probabilities mix in
its partners and the association. A `value` fixes only a binary item in
no pair. This is how Hagenaars's (1988) local dependence models with two
latent variables are written, as one variable whose classes are their
combinations, with each item's terms tied across the other variable.

**Where it is available.** Binary, nominal, ordinal, continuous and
count items, factor mixtures and models with residual associations; with
`group`, binary, nominal, continuous and count items and factor
mixtures. Not together with `predictors_items`, `start_from` or
`refine_from`.

## Stepwise estimation

`n_steps = 2` is the two-step estimator of Bakk and Kuha (2018). The
measurement model is fitted alone and held fixed at that estimate; the
structural model is then estimated by maximising the full likelihood
with the measurement parameters as constants, so each case's class
probabilities are recomputed under the joint model at every iteration.
There is no classification step and no classification table: the
covariates or outcome cannot redefine the classes, and several
structural models can be compared on one fixed measurement model. Like
every stepwise estimator it is biased toward zero when the classes are
poorly separated and the sample is small (Bakk and Kuha, 2018, Tables 1
and 3).

With class predictors, the two-step's standard errors are the
pseudo-maximum-likelihood ones of Bakk and Kuha (2018, eq. 5), which add
the sampling variance of the step-1 estimate to the step-2 information;
`se` chooses among them (see
[covariate_se](https://pdvalencia.github.io/mixtureEM/reference/covariate_se.md)).
With a distal outcome they carry step 1's uncertainty too; see `n_steps`
in
[`add_outcome()`](https://pdvalencia.github.io/mixtureEM/reference/add_outcome.md).
An uncorrected three-step is `n_steps = 3, correction = "none"`.

## When a start stops

Each random start stops once the log-likelihood improves by less than
`1e-6`, or a relative `1e-8`, whichever is looser. No argument changes
this. A looser rule ranks the starts on values too coarse to tell a good
solution from a mediocre one, so the multi-start search (`n_init`) stops
doing its job. If a fit is slow, lower `n_init` or `max_iter`; if it
seems to miss the best solution, raise `n_init`.

## How many starts

A mixture likelihood usually has several local maxima, so a single start
is a coin toss rather than an estimate. The fit reports how many of the
starts reached the solution it kept. If that count is 1, refit with
`n_init = 100`: a maximum found once may just be the best of a small
sample, and if it does not replicate at 100 starts the problem is more
likely the specification than the search (Hipp & Bauer, 2006).

The default of 20 is a floor for small, well-separated models, not a
guarantee. Under a correct specification the maximum is typically found
by 39% to 77% of the starts, so 20 is enough to see a stable maximum
when there is one, but local optima multiply with more classes and
poorer separation. A one-step fit with a structural model (`predictors`
or `outcome` with `n_steps = 1`) is harder still: on simulated data the
best maximum was reached by about one start in ten, so 20 starts miss it
about one time in eight. The replication count cannot warn about this,
since it only describes the best maximum the starts found; use
`n_init = 50` or more for these fits. `max_iter` defaults to 1000,
following the iteration budget in Biernacki et al. (2003); when a fit
stops at the cap, double it.
[`vignette("estimation")`](https://pdvalencia.github.io/mixtureEM/articles/estimation.md)
gives the figures behind both numbers.

The cost is roughly linear in `n_init`: `n_init = 20` took about 8
seconds on a 4-class, 7-item binary model with 2,587 cases, so
`n_init = 200` on the same model is about a minute and a half and
`n_init = 1000` about seven minutes. `n_cores` divides these by roughly
the number of cores given.

More starts are not *always* better on a large model. Where each EM
iteration is expensive the search runs in two stages: a short pass ranks
the starts and only the best fraction is run to convergence. That
ranking is taken before the starts have converged, so it can discard a
slow climber that would have won, and raising `n_init` changes which
starts survive rather than simply adding to them. A larger `n_init` can
therefore land on a slightly worse solution than a smaller one; on a big
model, compare two or three values rather than assuming the largest is
best.

**`refine`** runs only for binary items and for continuous items with
class-varying variances, in flat and repeated-measures models; it is
skipped, not refused, everywhere else (polytomous and count items, mixed
measurement,
[`fit_lcga()`](https://pdvalencia.github.io/mixtureEM/reference/fit_lcga.md)
and
[`fit_gmm()`](https://pdvalencia.github.io/mixtureEM/reference/fit_gmm.md),
continuous items at the default `variances_equal = TRUE`, models with
covariates or `group_effects`, and block models holding parameters equal
across blocks). In a `group_effects` model it still reaches the pooled
and per-group pre-fits that seed the search, but not the group model
itself. None of those fits is left part-way up the likelihood: EM gets a
tighter stopping rule instead and is the whole estimator. Where the
refinement does run it changes little, because EM has already converged,
so `refine = FALSE` is a safe way to save time when the estimates are
what you need. It is not safe for a likelihood-ratio statistic near
zero, where EM stopped at its tolerance can land on either side of it,
so [`blrt()`](https://pdvalencia.github.io/mixtureEM/reference/blrt.md)
keeps the refinement on for its bootstrap replicates.

## Priors

**What each constant covers.** `latent`: the class sizes and, in the
transition models, the initial and transition probabilities.
`categorical`: the item-response probabilities. `poisson`: the count
rates. `variances`: the class-specific variances of continuous items and
of a continuous `outcome`, and the random-effect variances of a binary
growth mixture (`fit_gmm(family = "binomial")`). Each is a number of
pseudo-observations spread over the classes, so its influence shrinks as
the sample grows. A plain maximum-likelihood fit with a continuous
outcome, or a plain maximum-likelihood binary growth mixture, therefore
needs `variances = 0` beside `categorical = 0` and `latent = 0`. The
same constants apply when an outcome is added later
([`add_outcome()`](https://pdvalencia.github.io/mixtureEM/reference/add_outcome.md),
[`add_covariates()`](https://pdvalencia.github.io/mixtureEM/reference/add_covariates.md)):
its variance, and under `correction = "ML"` the class sizes step 3
estimates, carry them too.

**Why these priors.** The default of one observation, and spreading it
in line with each item's own observed marginal rather than uniformly
over the cells, both come from Galindo Garre and Vermunt (2006). Their
simulation compares Jeffreys, normal and two Dirichlet priors against
maximum likelihood and the parametric bootstrap, at a prior strength of
one added case, and the marginal-preserving Dirichlet has the lowest
root median squared error and the best coverage in every condition they
study, most clearly where a true parameter is near the boundary and
small samples send the maximum likelihood estimate to infinity. The
constant Dirichlet, which spreads the same one observation uniformly,
degrades as the table grows: with nine binary items it is spread over
512 cells rather than 32, and its estimates shrink too far toward zero.
That is why `categorical` is not simply an add-one adjustment.

The `variances` prior is centred on each item's own observed variance
rather than a fixed number, so it means the same thing on a five-point
scale and on income: rescaling an item rescales the prior with it. That
invariance is why the penalised-likelihood literature recommends a
data-scaled penalty over a constant one (Chen, Tan, & Zhang, 2008, sec.
4). On a binary growth mixture's random effects, which live on the logit
scale, it is centred instead on a variance that moves the log-odds by
one unit at the occasion where the random effect weighs most, and it is
placed on each variance and not on the covariance, so a correlation of
one stays allowed. A class that answers almost constantly says little
about how widely its log-odds vary, and without the prior such a class's
variance can grow without bound while the likelihood creeps up; on
simulated data with class-specific variances it ran to 35-319 on five of
seven sets where the generating values were 0.05-4, and with the prior
the largest error in any class's variance fell from a median of 6.9 to
2.1 over the seven.

The theory settles the prior's form, not its size: within the conditions
Chen, Tan, & Zhang (2008) impose, which any fixed positive constant
meets, a penalty that diverges as a variance approaches zero and grows
more slowly than the sample yields a consistent estimator whatever its
constant. That result is proved for *univariate* normal mixtures; the
multivariate case, which is what this package fits, they leave open
(sec. 5). The constant is therefore a finite-sample judgement, which is
why the default is deliberately weak and the guidance below is a rule
with a check rather than a magic value.

**Turning a prior off.** Setting a constant to `0` removes that prior
and gives plain maximum likelihood for its block. This is an escape
hatch, not a recommended setting: the unpenalised likelihood of a
mixture of normals is unbounded, so a *global* maximum likelihood
estimate does not exist (Day, 1969; Kiefer & Wolfowitz, 1956), and an
unregularized fit reports a local maximum.

**What `$loglik` means under a prior.** The estimation, the refinement
and the choice among starts all maximise the penalised objective, so the
returned model sits at the posterior mode, not at the likelihood
maximum. `$loglik`, and every information criterion built on it, is the
plain log-likelihood evaluated *at that point*, not at the point that
maximises the plain log-likelihood. The gap grows with the constants: at
`variances = n_classes` for a collapsed fit it is on the order of ten
log-likelihood units. That is a property of penalised estimation, not a
defect to fix by lowering the constants; keep it in mind when comparing
`$loglik` across fits with different `bayes_constants`.

## Collapsed variances and the spike check

A class whose variance collapses onto one value of an item arises only
with class-varying variances (`variances_equal = FALSE`), since equal
variances bound the likelihood. Even then the search sets aside any
start that ends with a class sitting on one value of an item (more than
90% of the class on a single score of an item whose variance is the
class's own) and reports the best of the others;
[`print()`](https://rdrr.io/r/base/print.html) says how many were set
aside. The rule is the same in every model the package fits, growth and
transition models included. A fit warns that a class variance has
collapsed only when every start ended that way.

Then the prior is one of three remedies, and not the first to reach for.
Holding the variances equal across classes (`variances_equal = TRUE`)
bounds the likelihood, so the problem cannot arise; fitting fewer
classes often removes the class that was describing a spike. Where
neither is acceptable substantively, raise `variances`. A useful start
is **one artificial observation per class**, `variances = n_classes`,
increased a little at a time if the warning persists. State it that way
rather than as a bare number: the constant is divided among the classes,
so `variances = n_classes` keeps one pseudo-observation per class at
*every* number of classes (the way the penalised-mixture literature
applies it, the same amount to every component), while a fixed value
drifts as classes are added. Then check the result, not just that the
warning stopped: the flagged variance should no longer be far below the
others, and its class mean should have come off the floor or ceiling of
the response scale. Look at the named item's distribution too, for the
floor, ceiling or spike the class latched onto.

Raising `n_init` helps only where no start escaped the spike, and is not
the remedy to reach for. A collapsed variance is not a convergence
failure but a property of the likelihood, which really is unbounded in
that direction, and a model whose every start collapses is usually
asking for one of the remedies above. A flagged fit's BIC is not
comparable with a clean fit's.

**The spike check** in [`print()`](https://rdrr.io/r/base/print.html)
looks at the starts rather than at the variances. Each converged start
is scored again with its single best-fitted case removed (the 1-deleted
log-likelihood of Seo & Lindsay, 2010, sec. 4, on the same penalised
scale the search ranks on). When another start comes out ahead of the
reported one on that score, the reported maximum owes its lead to one
observation, and [`print()`](https://rdrr.io/r/base/print.html) says so.
Nothing is re-selected: the values are in `$metrics` (`kdel_ll`,
`kdel_best`, `kdel_disagrees`) for information only. A class sitting on
one isolated outlier usually does *not* trigger it, because the rest of
that solution still fits the other cases best; a class on a single case
is a class on one value, which the search sets aside as above.

## Standard errors

Where the step-1 term cannot be computed for a measurement model,
`se = "corrected"` reports the uncorrected estimator with a warning.
Under a survey design (sampling `weights`, `strata` or `cluster`),
`"hessian"`, which assumes simple random sampling, is replaced by
`"robust"` with a message.

## Running on several cores

The starts are independent, so `n_cores` divides the waiting time by
roughly the number of cores given. The starting values are drawn in this
session, in the order a one-core search would draw them, and the workers
only fit what they are handed, so a value here changes how long a fit
takes and nothing it reports. Each worker is a fresh R session that
loads the package and receives a copy of the data, which costs a second
or two and some memory; for a fit that takes under a few seconds, leave
it at `1`.

`options(mixtureEM.n_cores = 4)` sets it for a whole session, which is
usually what a long analysis wants: a value passed to one call is
forgotten by the next, and the slowest functions
([`blrt()`](https://pdvalencia.github.io/mixtureEM/reference/blrt.md),
[`compare_mixtures()`](https://pdvalencia.github.io/mixtureEM/reference/compare_mixtures.md),
[`bivariate_residuals()`](https://pdvalencia.github.io/mixtureEM/reference/bivariate_residuals.md))
are the easiest to forget it on. A value given in the call overrides the
option.

## Missing predictors

Under `"listwise"`, a one-step model (`n_steps = 1`) is fitted without
the case at all, and a stepwise one keeps it in step 1 and leaves it out
of the class-membership or outcome regression only; a message says how
many cases that was, and [`print()`](https://rdrr.io/r/base/print.html)
repeats it (see
[missing_data](https://pdvalencia.github.io/mixtureEM/reference/missing_data.md)).
`"mean"` keeps every case and completes the missing values under the
class-invariant Gaussian marginal of the covariates (Sterba, 2014).
`"fiml"` keeps every case and averages its likelihood over the values a
missing predictor could take, under a model for the predictors estimated
with the rest (class predictors only, with any `n_steps`). It is
unbiased when missingness depends on the items, the class or the other
predictors, but not when it depends on the missing value itself, where
listwise is. A missing `outcome` is not a reason to delete a case. Why
listwise is the default, and how FIML models the predictors, is in
[`add_covariates()`](https://pdvalencia.github.io/mixtureEM/reference/add_covariates.md),
"Missing predictors", and
[`add_outcome()`](https://pdvalencia.github.io/mixtureEM/reference/add_outcome.md),
"Missing covariates".

## References

Biernacki, C., Celeux, G., & Govaert, G. (2003). Choosing starting
values for the EM algorithm for getting the highest likelihood in
multivariate Gaussian mixture models. *Computational Statistics & Data
Analysis*, *41*(3-4), 561-575.
[doi:10.1016/S0167-9473(02)00163-9](https://doi.org/10.1016/S0167-9473%2802%2900163-9)
(the iteration budget behind `max_iter`).

Bakk, Z., & Kuha, J. (2018). Two-step estimation of models between
latent classes and external variables. *Psychometrika*, *83*(4),
871-892.
[doi:10.1007/s11336-017-9592-7](https://doi.org/10.1007/s11336-017-9592-7)
(the estimator behind `n_steps = 2`).

Hipp, J. R., & Bauer, D. J. (2006). Local solutions in the estimation of
growth mixture models. *Psychological Methods*, *11*(1), 36-53.
[doi:10.1037/1082-989X.11.1.36](https://doi.org/10.1037/1082-989X.11.1.36)
(the replication rates behind `n_init`).

Shireman, E., Steinley, D., & Brusco, M. J. (2017). Examining the effect
of initialization strategies on the performance of Gaussian mixture
modeling. *Behavior Research Methods*, *49*(1), 282-293.
[doi:10.3758/s13428-015-0697-6](https://doi.org/10.3758/s13428-015-0697-6)

Collins, L. M., & Lanza, S. T. (2010). *Latent Class and Latent
Transition Analysis: With Applications in the Social, Behavioral, and
Health Sciences*. Wiley.

Masyn, K. E. (2013). Latent class analysis and finite mixture modeling.
In T. D. Little (Ed.), *The Oxford Handbook of Quantitative Methods*
(Vol. 2, pp. 551-611). Oxford University Press.

Lubke, G. H., & Muthen, B. (2005). Investigating population
heterogeneity with factor mixture models. *Psychological Methods*,
*10*(1), 21-39.
[doi:10.1037/1082-989X.10.1.21](https://doi.org/10.1037/1082-989X.10.1.21)
(the model behind `factors`).

Dayton, C. M., & Macready, G. B. (2002). Use of categorical and
continuous covariates in latent class analysis. In J. A. Hagenaars & A.
L. McCutcheon (Eds.), *Applied Latent Class Analysis* (pp. 213-233).
Cambridge University Press (multiple-group scaling models through
`constraints` with `group`).

Vermunt, J. K., & Magidson, J. (2002). Latent class cluster analysis. In
J. A. Hagenaars & A. L. McCutcheon (Eds.), *Applied Latent Class
Analysis* (pp. 89-106). Cambridge University Press.

Vermunt, J. K., & Magidson, J. (2021). How to perform three-step latent
class analysis in the presence of measurement non-invariance or
differential item functioning. *Structural Equation Modeling*, *28*(3),
356–364.
[doi:10.1080/10705511.2020.1818084](https://doi.org/10.1080/10705511.2020.1818084)
(the three-step on a multiple-group fit).

Galindo Garre, F., & Vermunt, J. K. (2006). Avoiding boundary estimates
in latent class analysis by Bayesian posterior mode estimation.
*Behaviormetrika*, *33*(1), 43-59.
[doi:10.2333/bhmk.33.43](https://doi.org/10.2333/bhmk.33.43) (the priors
behind `bayes_constants`).

Chen, J., Tan, X., & Zhang, R. (2008). Inference for normal mixtures in
mean and variance. *Statistica Sinica*, *18*(2), 443-465 (the penalty
behind `bayes_constants$variances`).

Day, N. E. (1969). Estimating the components of a mixture of normal
distributions. *Biometrika*, *56*(3), 463-474 (the unbounded likelihood
behind the `variances_equal` default).

Hathaway, R. J. (1985). A constrained formulation of maximum-likelihood
estimation for normal mixture distributions. *The Annals of Statistics*,
*13*(2), 795-800 (consistency of the constrained estimator).

Bauer, D. J., & Curran, P. J. (2003). Distributional assumptions of
growth mixture models: Implications for overextraction of latent
trajectory classes. *Psychological Methods*, *8*(3), 338-363.
[doi:10.1037/1082-989X.8.3.338](https://doi.org/10.1037/1082-989X.8.3.338)

Kiefer, J., & Wolfowitz, J. (1956). Consistency of the maximum
likelihood estimator in the presence of infinitely many incidental
parameters. *The Annals of Mathematical Statistics*, *27*(4), 887-906.

McLachlan, G. J., & Peel, D. (2000). *Finite Mixture Models*. Wiley (on
the unbounded likelihood and spurious solutions).

Olivera-Aguilar, M., & Rikoon, S. H. (2018). Assessing measurement
invariance in multiple-group latent profile analysis. *Structural
Equation Modeling*, *25*(3), 439-452.
[doi:10.1080/10705511.2017.1408015](https://doi.org/10.1080/10705511.2017.1408015)

## Examples

``` r
set.seed(1)
X <- matrix(rbinom(500, 1, 0.5), nrow = 100)
fit <- fit_mixture(X, n_classes = 2, measurement = "binary")
fit                       # fit statistics and class sizes
#> =========================================================
#>                   LATENT MIXTURE MODEL                   
#> =========================================================
#> Classes Estimated  : 2
#> Estimation Method  : 1-step
#> Converged          : TRUE (in 137 iterations)
#> Observations       : 100 (complete)
#> ---------------------------------------------------------
#>   Log-Likelihood : -340.08
#>   Parameters     : 11
#>   AIC            : 702.17
#>   BIC            : 730.83
#>   SABIC          : 696.09
#>   Rel. Entropy   : 0.3032
#>   Best solution  : found by 20 of 20 starts
#> ---------------------------------------------------------
#> Class Weights (Sizes):
#>   Class 1: 58.41%
#>   Class 2: 41.59%
#> =========================================================
#> Type summary(model) for structural parameters or measurement_summary(model) for item parameters.
measurement_summary(fit)  # how each class answers the items
#> =========================================================
#>              MEASUREMENT MODEL PARAMETERS                
#> =========================================================
#> 
#> CATEGORICAL PROBABILITIES
#> Indicator            | Overall | Class 1 | Class 2
#> -------------------------------------------------- 
#> Item_1               |   0.480 |   0.253 |   0.799
#> Item_2               |   0.540 |   0.574 |   0.492
#> Item_3               |   0.380 |   0.270 |   0.534
#> Item_4               |   0.430 |   0.495 |   0.339
#> Item_5               |   0.470 |   0.516 |   0.405
#> =========================================================

if (FALSE) { # \dontrun{
# Class membership predicted by a covariate (3-step, ML by default)
fit_mixture(X, n_classes = 2, measurement = "binary", predictors = age)

# Distal outcome with a class-specific covariate slope
fit_mixture(X, n_classes = 2, measurement = "binary", outcome = bmi,
            outcome_covariates = age, slopes = "class_specific")

# Class moderates level-of-care while age and gender are only adjusted
# for: a mix of "class_specific" and "pooled" in one model.
fit_mixture(X, n_classes = 4, measurement = "binary", outcome = cannabis_days,
            outcome_covariates = data.frame(loc1, loc2, loc3, age, gender),
            slopes = c("loc1", "loc2", "loc3"))

# Mixed-type indicators
fit_mixture(items, n_classes = 3,
            measurement = list(binary = 1:5, continuous = 6:8))
} # }
```
